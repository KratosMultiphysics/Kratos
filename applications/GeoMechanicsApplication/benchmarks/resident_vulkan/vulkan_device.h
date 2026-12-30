// One compute queue. Numerical buffers live on the selected physical GPU.
// Only the upload, explicit status polls and requested results use host memory.
#pragma once

#include "device.h"
#include <vulkan/vulkan.h>

namespace Resident
{
inline void check(VkResult value, const char* operation)
{
    if (value != VK_SUCCESS)
        throw std::runtime_error(std::string(operation) + " failed, VkResult " + std::to_string(value));
}

#define GPU_CALL(operation) check((operation), #operation)

struct Buffer {
    VkBuffer       handle    = VK_NULL_HANDLE;
    VkDeviceMemory memory    = VK_NULL_HANDLE;
    VkDeviceSize   bytes     = 0;
    VkDeviceSize   allocated = 0;
    void*          mapped    = nullptr;
    uint32_t       heap      = 0;
};

class Device : public BatchedDispatch
{
    VkInstance                                mInstance{};
    VkPhysicalDevice                          mPhysical{};
    VkDevice                                  mDevice{};
    VkQueue                                   mQueue{};
    VkPhysicalDeviceProperties                mProps{};
    VkPhysicalDeviceMemoryProperties          mMemory{};
    uint32_t                                  mFamily = UINT32_MAX;
    VkDescriptorPool                          mDescriptors{};
    VkDescriptorSetLayout                     mBindings{};
    VkDescriptorSet                           mSet{};
    VkPipelineLayout                          mLayout{};
    VkCommandPool                             mPool{};
    VkCommandBuffer                           mTransfer{}, mCompute{};
    VkFence                                   mFence{};
    VkQueryPool                               mQuery{};
    std::vector<std::string>                  mLabels;
    std::map<std::string, double>             mIntervals;
    uint32_t                                  mTimeBits     = 0;
    uint64_t                                  mProfileBytes = 0;
    std::array<Buffer, 3>                     mBuffers{};
    Buffer                                    mStaging{}, mStatus{};
    std::filesystem::path                     mShaders;
    std::map<std::string, VkPipeline>         mPipelines;
    uint64_t                                  mAllocated = 0, mPeak = 0, mHeapPeak = 0;
    std::array<uint64_t, VK_MAX_MEMORY_HEAPS> mByHeap{};
    bool                                      mCanQueryBudget = false;
    bool                                      mUnified = false, mShuffle = false;

    void Release(Buffer& rBuffer)
    {
        if (rBuffer.mapped) vkUnmapMemory(mDevice, rBuffer.memory);
        if (rBuffer.handle) vkDestroyBuffer(mDevice, rBuffer.handle, nullptr);
        if (rBuffer.memory) vkFreeMemory(mDevice, rBuffer.memory, nullptr);
        mAllocated -= rBuffer.allocated;
        mByHeap[rBuffer.heap] -= rBuffer.allocated;
        rBuffer = {};
    }

    void Allocate(Buffer& rBuffer, VkDeviceSize size, bool gpu, bool mapped)
    {
        VkBufferCreateInfo info{VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO};
        info.size  = std::max<VkDeviceSize>(size, 4);
        info.usage = VK_BUFFER_USAGE_TRANSFER_SRC_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT;
        if (gpu) {
            require(info.size <= mProps.limits.maxStorageBufferRange,
                    "Storage buffer exceeds device range");
            info.usage |= VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_INDIRECT_BUFFER_BIT;
        }
        info.sharingMode = VK_SHARING_MODE_EXCLUSIVE;
        GPU_CALL(vkCreateBuffer(mDevice, &info, nullptr, &rBuffer.handle));
        VkMemoryRequirements need{};
        vkGetBufferMemoryRequirements(mDevice, rBuffer.handle, &need);
        VkMemoryAllocateInfo alloc{VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO};
        alloc.allocationSize = need.size;
        const VkMemoryPropertyFlags flags =
            (gpu ? VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT : 0) |
            (mapped ? VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT : 0);
        uint32_t i = 0;
        for (; i < mMemory.memoryTypeCount; ++i)
            if ((need.memoryTypeBits & (1u << i)) && (mMemory.memoryTypes[i].propertyFlags & flags) == flags)
                break;
        require(i < mMemory.memoryTypeCount, "Required Vulkan memory type unavailable");
        rBuffer.heap = mMemory.memoryTypes[i].heapIndex;
        Guard(rBuffer.heap, need.size);
        alloc.memoryTypeIndex = i;
        GPU_CALL(vkAllocateMemory(mDevice, &alloc, nullptr, &rBuffer.memory));
        rBuffer.bytes     = info.size;
        rBuffer.allocated = need.size;
        mAllocated += need.size;
        mByHeap[rBuffer.heap] += need.size;
        mPeak = std::max(mPeak, mAllocated);
        GPU_CALL(vkBindBufferMemory(mDevice, rBuffer.handle, rBuffer.memory, 0));
        if (mapped) GPU_CALL(vkMapMemory(mDevice, rBuffer.memory, 0, size, 0, &rBuffer.mapped));
    }

    void Submit(VkCommandBuffer command)
    {
        VkSubmitInfo info{VK_STRUCTURE_TYPE_SUBMIT_INFO};
        info.commandBufferCount = 1;
        info.pCommandBuffers    = &command;
        GPU_CALL(vkQueueSubmit(mQueue, 1, &info, mFence));
        GPU_CALL(vkWaitForFences(mDevice, 1, &mFence, VK_TRUE, UINT64_MAX));
        GPU_CALL(vkResetFences(mDevice, 1, &mFence));
    }

    static void Barrier(VkCommandBuffer      command,
                        VkPipelineStageFlags src,
                        VkAccessFlags        writes,
                        VkPipelineStageFlags dst,
                        VkAccessFlags        reads)
    {
        VkMemoryBarrier b{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
        b.srcAccessMask = writes;
        b.dstAccessMask = reads;
        vkCmdPipelineBarrier(command, src, dst, 0, 1, &b, 0, nullptr, 0, nullptr);
    }

    void BeginTransfer()
    {
        VkCommandBufferBeginInfo begin{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
        begin.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
        GPU_CALL(vkBeginCommandBuffer(mTransfer, &begin));
        Barrier(mTransfer, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_MEMORY_WRITE_BIT,
                VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_READ_BIT | VK_ACCESS_TRANSFER_WRITE_BIT);
    }

    void EndTransfer()
    {
        Barrier(mTransfer, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT,
                VK_PIPELINE_STAGE_ALL_COMMANDS_BIT | VK_PIPELINE_STAGE_HOST_BIT,
                VK_ACCESS_MEMORY_READ_BIT | VK_ACCESS_MEMORY_WRITE_BIT | VK_ACCESS_HOST_READ_BIT);
        GPU_CALL(vkEndCommandBuffer(mTransfer));
        Submit(mTransfer);
        ++transfer_submits;
    }

    void Stage(size_t size)
    {
        if (size <= mStaging.bytes) return;
        Release(mStaging);
        Allocate(mStaging, size, false, true);
    }

    VkPipeline Pipeline(const std::string& name)
    {
        auto& handle = mPipelines[name];
        if (handle) return handle;
        const auto    path = mShaders / (name + ".spv");
        std::ifstream file(path, std::ios::binary | std::ios::ate);
        require(file && file.tellg() > 0 && size_t(file.tellg()) % 4 == 0, "Missing shader " + path.string());
        std::vector<uint32_t> code(size_t(file.tellg()) / 4);
        file.seekg(0);
        file.read(reinterpret_cast<char*>(code.data()), code.size() * 4);
        require(bool(file), "Cannot read shader " + path.string());
        VkShaderModuleCreateInfo module_info{VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO};
        module_info.codeSize = 4 * code.size();
        module_info.pCode    = code.data();
        VkShaderModule module{};
        GPU_CALL(vkCreateShaderModule(mDevice, &module_info, nullptr, &module));
        VkComputePipelineCreateInfo info{VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO};
        info.stage.sType  = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
        info.stage.stage  = VK_SHADER_STAGE_COMPUTE_BIT;
        info.stage.module = module;
        info.stage.pName  = "main";
        info.layout       = mLayout;
        const auto result = vkCreateComputePipelines(mDevice, VK_NULL_HANDLE, 1, &info, nullptr, &handle);
        vkDestroyShaderModule(mDevice, module, nullptr);
        check(result, name.c_str());
        return handle;
    }

public:
    static constexpr auto backend = "vulkan";
    size_t   uploads = 0, reads = 0;
    uint64_t dispatches = 0, transfer_submits = 0;

    Device()                         = default;
    Device(const Device&)            = delete;
    Device& operator=(const Device&) = delete;

    ~Device()
    {
        if (mDevice) {
            vkDeviceWaitIdle(mDevice);
            vkDestroyCommandPool(mDevice, mPool, nullptr);
            for (const auto& p : mPipelines)
                vkDestroyPipeline(mDevice, p.second, nullptr);
            vkDestroyQueryPool(mDevice, mQuery, nullptr);
            vkDestroyFence(mDevice, mFence, nullptr);
            vkDestroyDescriptorPool(mDevice, mDescriptors, nullptr);
            vkDestroyPipelineLayout(mDevice, mLayout, nullptr);
            vkDestroyDescriptorSetLayout(mDevice, mBindings, nullptr);
            for (auto& b : mBuffers)
                Release(b);
            Release(mStaging);
            Release(mStatus);
            vkDestroyDevice(mDevice, nullptr);
        }
        if (mInstance) vkDestroyInstance(mInstance, nullptr);
    }

    void Open(const std::filesystem::path& shaders, bool fp64, const std::string& selector)
    {
        mShaders = shaders / (fp64 ? "spv64" : "spv32");
        VkApplicationInfo app{VK_STRUCTURE_TYPE_APPLICATION_INFO};
        app.pApplicationName = "Kratos resident FEM";
        app.apiVersion       = VK_API_VERSION_1_1;
        VkInstanceCreateInfo instance{VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO};
        instance.pApplicationInfo = &app;
        uint32_t n                = 0;
        GPU_CALL(vkEnumerateInstanceExtensionProperties(nullptr, &n, nullptr));
        std::vector<VkExtensionProperties> extensions(n);
        GPU_CALL(vkEnumerateInstanceExtensionProperties(nullptr, &n, extensions.data()));
        const char* portability = "VK_KHR_portability_enumeration";
        for (const auto& e : extensions)
            if (std::strcmp(e.extensionName, portability) == 0) {
                instance.enabledExtensionCount   = 1;
                instance.ppEnabledExtensionNames = &portability;
                instance.flags |= VK_INSTANCE_CREATE_ENUMERATE_PORTABILITY_BIT_KHR;
            }
        GPU_CALL(vkCreateInstance(&instance, nullptr, &mInstance));
        GPU_CALL(vkEnumeratePhysicalDevices(mInstance, &n, nullptr));
        std::vector<VkPhysicalDevice> hardware(n);
        GPU_CALL(vkEnumeratePhysicalDevices(mInstance, &n, hardware.data()));
        for (const auto gpu : hardware) {
            VkPhysicalDeviceProperties props{};
            vkGetPhysicalDeviceProperties(gpu, &props);
            if (props.deviceType != VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU &&
                props.deviceType != VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU)
                continue;
            if (std::string(props.deviceName).find(selector) == std::string::npos) continue;
            if (!mPhysical || props.deviceType == VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU) {
                mPhysical = gpu;
                mProps    = props;
            }
        }
        require(mPhysical, "No matching physical Vulkan GPU");
        require(mProps.apiVersion >= VK_API_VERSION_1_1, "Requires Vulkan 1.1");
        VkPhysicalDeviceSubgroupProperties subgroup{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_SUBGROUP_PROPERTIES};
        VkPhysicalDeviceProperties2 details{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_PROPERTIES_2};
        details.pNext = &subgroup;
        vkGetPhysicalDeviceProperties2(mPhysical, &details);
        constexpr auto operations = VK_SUBGROUP_FEATURE_ARITHMETIC_BIT | VK_SUBGROUP_FEATURE_SHUFFLE_BIT;
        mShuffle = !fp64 && subgroup.subgroupSize >= 16 &&
                   (subgroup.supportedStages & VK_SHADER_STAGE_COMPUTE_BIT) &&
                   (subgroup.supportedOperations & operations) == operations;
        require(mProps.limits.maxComputeSharedMemorySize >= (3072 + 128) * (fp64 ? 8u : 4u) &&
                    mProps.limits.maxComputeWorkGroupInvocations >= 256 &&
                    mProps.limits.maxComputeWorkGroupSize[0] >= 256 &&
                    mProps.limits.maxComputeWorkGroupSize[1] >= 16,
                "Insufficient workgroup resources");
        VkPhysicalDeviceFeatures features{};
        vkGetPhysicalDeviceFeatures(mPhysical, &features);
        vkGetPhysicalDeviceMemoryProperties(mPhysical, &mMemory);
        for (uint32_t t = 0; t < mMemory.memoryTypeCount; ++t) {
            const auto flags = mMemory.memoryTypes[t].propertyFlags;
            constexpr auto shared = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT |
                                    VK_MEMORY_PROPERTY_HOST_COHERENT_BIT | VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT;
            if ((flags & shared) == shared && mProps.deviceType == VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU)
                mUnified = true;
        }
        if (std::getenv("FEM_VK_FORCE_STAGING")) mUnified = false;
        if (std::getenv("FEM_VK_PORTABLE_PIVOT")) mShuffle = false;
        std::cout << "VULKAN device=\"" << mProps.deviceName << "\" fp64=" << features.shaderFloat64
                  << " memory=" << (mUnified ? "unified" : "staged") << std::endl;
        require(!fp64 || features.shaderFloat64, "Requested FP64 but GPU lacks shaderFloat64");
        vkGetPhysicalDeviceQueueFamilyProperties(mPhysical, &n, nullptr);
        std::vector<VkQueueFamilyProperties> families(n);
        vkGetPhysicalDeviceQueueFamilyProperties(mPhysical, &n, families.data());
        for (uint32_t i = 0; i < n; ++i)
            if (families[i].queueFlags & VK_QUEUE_COMPUTE_BIT) {
                mFamily = i;
                break;
            }
        require(mFamily != UINT32_MAX, "Compute queue unavailable");
        mTimeBits                        = families[mFamily].timestampValidBits;
        const float             priority = 1;
        VkDeviceQueueCreateInfo queue{VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO};
        queue.queueFamilyIndex = mFamily;
        queue.queueCount       = 1;
        queue.pQueuePriorities = &priority;
        GPU_CALL(vkEnumerateDeviceExtensionProperties(mPhysical, nullptr, &n, nullptr));
        extensions.resize(n);
        GPU_CALL(vkEnumerateDeviceExtensionProperties(mPhysical, nullptr, &n, extensions.data()));
        for (const auto& e : extensions)
            if (std::strcmp(e.extensionName, VK_EXT_MEMORY_BUDGET_EXTENSION_NAME) == 0)
                mCanQueryBudget = true;
        const char*              subset = "VK_KHR_portability_subset";
        VkPhysicalDeviceFeatures enabled{};
        enabled.shaderFloat64 = fp64;
        VkDeviceCreateInfo device{VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO};
        device.queueCreateInfoCount = 1;
        device.pQueueCreateInfos    = &queue;
        device.pEnabledFeatures     = &enabled;
        for (const auto& e : extensions)
            if (std::strcmp(e.extensionName, subset) == 0) {
                device.enabledExtensionCount   = 1;
                device.ppEnabledExtensionNames = &subset;
            }
        GPU_CALL(vkCreateDevice(mPhysical, &device, nullptr, &mDevice));
        vkGetDeviceQueue(mDevice, mFamily, 0, &mQueue);
        VkCommandPoolCreateInfo pool{VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO};
        pool.queueFamilyIndex = mFamily;
        pool.flags            = VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT;
        GPU_CALL(vkCreateCommandPool(mDevice, &pool, nullptr, &mPool));
        VkCommandBufferAllocateInfo commands{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
        commands.commandPool        = mPool;
        commands.level              = VK_COMMAND_BUFFER_LEVEL_PRIMARY;
        commands.commandBufferCount = 1;
        GPU_CALL(vkAllocateCommandBuffers(mDevice, &commands, &mTransfer));
        GPU_CALL(vkAllocateCommandBuffers(mDevice, &commands, &mCompute));
        VkFenceCreateInfo fence{VK_STRUCTURE_TYPE_FENCE_CREATE_INFO};
        GPU_CALL(vkCreateFence(mDevice, &fence, nullptr, &mFence));
        VkDescriptorPoolSize size{VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, uint32_t(mBuffers.size())};
        VkDescriptorPoolCreateInfo descriptors{VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO};
        descriptors.maxSets       = 1;
        descriptors.poolSizeCount = 1;
        descriptors.pPoolSizes    = &size;
        GPU_CALL(vkCreateDescriptorPool(mDevice, &descriptors, nullptr, &mDescriptors));
        std::array<VkDescriptorSetLayoutBinding, 3> bindings{};
        for (uint32_t i = 0; i < bindings.size(); ++i)
            bindings[i] = {i, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 1, VK_SHADER_STAGE_COMPUTE_BIT, nullptr};
        VkDescriptorSetLayoutCreateInfo layout{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO};
        layout.bindingCount = uint32_t(bindings.size());
        layout.pBindings    = bindings.data();
        GPU_CALL(vkCreateDescriptorSetLayout(mDevice, &layout, nullptr, &mBindings));
        VkDescriptorSetAllocateInfo set{VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO};
        set.descriptorPool     = mDescriptors;
        set.descriptorSetCount = 1;
        set.pSetLayouts        = &mBindings;
        GPU_CALL(vkAllocateDescriptorSets(mDevice, &set, &mSet));
        const VkPushConstantRange  range{VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(Push)};
        VkPipelineLayoutCreateInfo pipeline{VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO};
        pipeline.setLayoutCount         = 1;
        pipeline.pSetLayouts            = &mBindings;
        pipeline.pushConstantRangeCount = 1;
        pipeline.pPushConstantRanges    = &range;
        GPU_CALL(vkCreatePipelineLayout(mDevice, &pipeline, nullptr, &mLayout));
    }

    // The application cap includes staging buffers and keeps free headroom.
    // Driver usage is a separate estimate and is available only on some devices.
    void Guard(uint32_t heap = UINT32_MAX, uint64_t requested = 0)
    {
        require(mAllocated + requested + reserve <= budget,
                "Allocation exceeds 24 GB budget with reserve");
        VkPhysicalDeviceMemoryBudgetPropertiesEXT stats{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_MEMORY_BUDGET_PROPERTIES_EXT};
        if (mCanQueryBudget) {
            VkPhysicalDeviceMemoryProperties2 memory{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_MEMORY_PROPERTIES_2};
            memory.pNext = &stats;
            vkGetPhysicalDeviceMemoryProperties2(mPhysical, &memory);
        }
        for (uint32_t i = 0; i < mMemory.memoryHeapCount; ++i) {
            if (i != heap && mByHeap[i] == 0) continue;
            const auto&    h     = mMemory.memoryHeaps[i];
            const bool     local = (h.flags & VK_MEMORY_HEAP_DEVICE_LOCAL_BIT) != 0;
            const uint64_t limit = stats.heapBudget[i] ? stats.heapBudget[i] : h.size;
            const uint64_t used  = std::max<uint64_t>(mByHeap[i], stats.heapUsage[i]);
            const uint64_t total = used + (i == heap ? requested : 0);
            if (local) mHeapPeak = std::max<uint64_t>(mHeapPeak, stats.heapUsage[i]);
            require(total <= limit && (!local || total + reserve <= std::min(budget, limit)),
                    "Insufficient available memory for Vulkan workspace and reserve");
        }
    }

    void Prepare(size_t graph, size_t data, size_t factors)
    {
        if (!mUnified) Allocate(mStatus, sizeof(int), false, true);
        std::array<size_t, 3> sizes{graph, data, factors};
        for (uint32_t i = 0; i < sizes.size(); ++i) {
            Allocate(mBuffers[i], sizes[i], true, mUnified && i != 2);
            const VkDescriptorBufferInfo buffer{mBuffers[i].handle, 0, VK_WHOLE_SIZE};
            VkWriteDescriptorSet         write{VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET};
            write.dstSet          = mSet;
            write.dstBinding      = i;
            write.descriptorCount = 1;
            write.descriptorType  = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER;
            write.pBufferInfo     = &buffer;
            vkUpdateDescriptorSets(mDevice, 1, &write, 0, nullptr);
        }
    }

    template <class T>
    void Upload(const void* header, size_t header_bytes, const void* graph, size_t graph_bytes, const std::vector<double>& input)
    {
        const size_t input_bytes = input.size() * sizeof(T);
        const size_t indices     = header_bytes + graph_bytes;
        require(indices == mBuffers[0].bytes && input_bytes <= mBuffers[1].bytes,
                "Upload exceeds buffer");
        if (!mUnified) Stage(indices + input_bytes);
        auto* ptr = static_cast<char*>(mUnified ? mBuffers[0].mapped : mStaging.mapped);
        std::memcpy(ptr, header, header_bytes);
        std::memcpy(ptr + header_bytes, graph, graph_bytes);
        // Pack FP32 directly into the device mapping or the upload staging region.
        // The graph ends at a four-byte boundary, which can be unaligned for doubles.
        void* destination = mUnified ? mBuffers[1].mapped : ptr + indices;
        if constexpr (std::is_same_v<T, double>) {
            std::memcpy(destination, input.data(), input_bytes);
        } else {
            static_assert(std::is_same_v<T, float>);
            std::transform(input.begin(), input.end(), static_cast<float*>(destination),
                           [](double x) { return static_cast<float>(x); });
        }
        if (!mUnified) {
            BeginTransfer();
            const VkBufferCopy graph_copy{0, 0, indices}, input_copy{indices, 0, input_bytes};
            vkCmdCopyBuffer(mTransfer, mStaging.handle, mBuffers[0].handle, 1, &graph_copy);
            vkCmdCopyBuffer(mTransfer, mStaging.handle, mBuffers[1].handle, 1, &input_copy);
            EndTransfer();
        }
        uploads += indices + input_bytes;
    }

    void Read(std::initializer_list<Download> regions)
    {
        size_t total = 0;
        for (const auto& r : regions) {
            if (!r.bytes) continue;
            const auto& b = mBuffers.at(r.buffer);
            require(r.offset <= b.bytes && r.bytes <= b.bytes - r.offset, "Read exceeds buffer");
            total += r.bytes;
        }
        if (!total) return;
        if (!mUnified) {
            Stage(total);
            BeginTransfer();
            size_t cursor = 0;
            for (const auto& r : regions) {
                if (!r.bytes) continue;
                VkBufferCopy region{r.offset, cursor, r.bytes};
                vkCmdCopyBuffer(mTransfer, mBuffers[r.buffer].handle, mStaging.handle, 1, &region);
                cursor += r.bytes;
            }
            EndTransfer();
        }
        size_t cursor = 0;
        for (const auto& r : regions) {
            if (!r.bytes) continue;
            const auto* ptr =
                static_cast<const char*>(mUnified ? mBuffers[r.buffer].mapped : mStaging.mapped);
            std::memcpy(r.destination, ptr + (mUnified ? r.offset : cursor), r.bytes);
            cursor += r.bytes;
        }
        reads += total;
    }

    void Begin()
    {
        VkCommandBufferBeginInfo begin{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
        GPU_CALL(vkBeginCommandBuffer(mCompute, &begin));
        if (mQuery) {
            mLabels.clear();
            vkCmdResetQueryPool(mCompute, mQuery, 0, 1024);
            vkCmdWriteTimestamp(mCompute, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, mQuery, 0);
        }
        vkCmdBindDescriptorSets(mCompute, VK_PIPELINE_BIND_POINT_COMPUTE, mLayout, 0, 1, &mSet, 0, nullptr);
        Sync();
    }

    void Clear(size_t byte_offset)
    {
        if (byte_offset == mBuffers[1].bytes) return;
        vkCmdFillBuffer(mCompute, mBuffers[1].handle, byte_offset, VK_WHOLE_SIZE, 0);
        Barrier(mCompute, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT,
                VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT);
    }

    void Sync()
    {
        Barrier(mCompute, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT,
                VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_DRAW_INDIRECT_BIT,
                VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT | VK_ACCESS_INDIRECT_COMMAND_READ_BIT);
    }

    void Run(const std::string& name, uint32_t x, uint32_t y = 1, uint32_t z = 1, Push p = {})
    {
        if (!x || !y || !z) return;
        const auto& limits = mProps.limits.maxComputeWorkGroupCount;
        require(x <= limits[0] && y <= limits[1] && z <= limits[2],
                "Dispatch exceeds device range");
        vkCmdBindPipeline(mCompute, VK_PIPELINE_BIND_POINT_COMPUTE, Pipeline(name));
        vkCmdPushConstants(mCompute, mLayout, VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(p), &p);
        vkCmdDispatch(mCompute, x, y, z);
        ++dispatches;
        Sync();
    }

    void End(size_t status_offset)
    {
        // A discrete GPU appends the 4-byte status to the existing submission.
        // No transfer-only queue submission or extra fence wait per batch.
        if (!mUnified) {
            Barrier(mCompute, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT,
                    VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_TRANSFER_READ_BIT);
            const VkBufferCopy region{status_offset, 0, sizeof(int)};
            vkCmdCopyBuffer(mCompute, mBuffers[0].handle, mStatus.handle, 1, &region);
        }
        Barrier(mCompute, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_TRANSFER_BIT,
                VK_ACCESS_SHADER_WRITE_BIT | VK_ACCESS_TRANSFER_WRITE_BIT,
                VK_PIPELINE_STAGE_HOST_BIT, VK_ACCESS_HOST_READ_BIT);
        GPU_CALL(vkEndCommandBuffer(mCompute));
    }

    int Status(size_t offset)
    {
        int         value;
        const auto* ptr = static_cast<const char*>(mUnified ? mBuffers[0].mapped : mStatus.mapped);
        std::memcpy(&value, ptr + (mUnified ? offset : 0), sizeof(value));
        reads += sizeof(value);
        return value;
    }

    // Profiling is opt-in. Query retrieval is never part of a normal timing.
    void EnableProfiling()
    {
        require(mTimeBits > 0, "Selected queue does not expose GPU timestamps");
        VkQueryPoolCreateInfo info{VK_STRUCTURE_TYPE_QUERY_POOL_CREATE_INFO};
        info.queryType  = VK_QUERY_TYPE_TIMESTAMP;
        info.queryCount = 1024;
        GPU_CALL(vkCreateQueryPool(mDevice, &info, nullptr, &mQuery));
    }

    void Mark(const char* label)
    {
        if (!mQuery) return;
        mLabels.emplace_back(label);
        require(mLabels.size() < 1024, "Timestamp pool exhausted");
        vkCmdWriteTimestamp(mCompute, VK_PIPELINE_STAGE_BOTTOM_OF_PIPE_BIT, mQuery, uint32_t(mLabels.size()));
    }

    void Execute()
    {
        Submit(mCompute);
        if (!mQuery) return;
        std::vector<uint64_t> timestamps(1 + mLabels.size());
        const auto            bytes = timestamps.size() * sizeof(uint64_t);
        GPU_CALL(vkGetQueryPoolResults(mDevice, mQuery, 0, uint32_t(timestamps.size()), bytes,
                                       timestamps.data(), sizeof(uint64_t),
                                       VK_QUERY_RESULT_64_BIT | VK_QUERY_RESULT_WAIT_BIT));
        mProfileBytes += bytes;
        const uint64_t mask = UINT64_MAX >> (64 - mTimeBits);
        for (size_t i = 0; i < mLabels.size(); ++i)
            mIntervals[mLabels[i]] += double((timestamps[i + 1] - timestamps[i]) & mask) *
                                      mProps.limits.timestampPeriod * 1.e-9;
    }

    const auto& Intervals() const { return mIntervals; }

    uint64_t ProfileBytes() const { return mProfileBytes; }

    bool ShuffleSupported() const { return mShuffle; }

    const char* Name() const { return mProps.deviceName; }

    bool Shared() const { return mUnified; }

    uint64_t Peak() const { return mPeak; }

    uint64_t HeapPeak() const { return mHeapPeak; }
};
} // namespace Resident
