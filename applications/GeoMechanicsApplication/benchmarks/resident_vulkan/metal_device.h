// Native Metal execution. Replay the same indirect command buffer for the
// whole nonlinear loop. Only the status word is inspected between batches.
// Before each group of commands, a small kernel reads the controller phase and
// writes the range to execute, so phases that are not needed launch nothing.
#pragma once

#include "device.h"
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

namespace Resident
{
class Device : public BatchedDispatch
{
    struct Pipeline {
        id<MTLComputePipelineState> state = nil;
        MTLSize                    threads{};
    };
    struct Dispatch {
        Pipeline pipeline;
        MTLSize  grid;
        Push     parameters;
        bool     wait;
    };

    // The phase guards of the kernels in a group, evaluated once on the GPU.
    enum Condition : uint32_t { ACTIVE, SOLVING, ITERATING };
    struct Group {
        uint32_t condition, first, count;
    };

    id<MTLDevice>                mGpu = nil;
    id<MTLCommandQueue>          mQueue = nil;
    id<MTLBuffer>                mBuffers[3]{};
    id<MTLBuffer>                mParameters = nil;
    id<MTLIndirectCommandBuffer> mCommands = nil;
    std::map<std::string, Pipeline> mPipelines;
    std::vector<Dispatch>        mDispatches;
    std::vector<Group>           mGroups;
    std::string                  mPrevious;
    id<MTLComputePipelineState>  mGate = nil;
    id<MTLBuffer>                mRanges = nil;
    std::filesystem::path        mSource;
    size_t                      mClearFrom = 0, mAllocated = 0, mPeak = 0, mHeapPeak = 0;

    Pipeline Compile(const std::string& name)
    {
        auto& pipeline = mPipelines.at(name);
        if (pipeline.state) return pipeline;
        @autoreleasepool {
            NSError* error = nil;
            const auto file = mSource / (name + ".metal");
            NSString* text = [NSString stringWithContentsOfFile:@(file.c_str())
                                                       encoding:NSUTF8StringEncoding error:&error];
            if (!text) throw std::runtime_error(error.localizedDescription.UTF8String);
            MTLCompileOptions* options          = [MTLCompileOptions new];
            options.mathMode                    = MTLMathModeSafe;
            options.mathFloatingPointFunctions  = MTLMathFloatingPointFunctionsPrecise;
            auto library = [mGpu newLibraryWithSource:text options:options error:&error];
            if (!library) throw std::runtime_error(name + ": " + error.localizedDescription.UTF8String);
            auto desc = [MTLComputePipelineDescriptor new];
            desc.computeFunction = [library newFunctionWithName:@(("fem_" + name).c_str())];
            require(desc.computeFunction != nil, "Missing Metal function " + name);
            desc.supportIndirectCommandBuffers = YES;
            pipeline.state = [mGpu newComputePipelineStateWithDescriptor:desc
                                                                options:MTLPipelineOptionNone
                                                             reflection:nil error:&error];
            if (!pipeline.state) throw std::runtime_error(name + ": " + error.localizedDescription.UTF8String);
            const auto t = pipeline.threads;
            require(t.width * t.height * t.depth <= pipeline.state.maxTotalThreadsPerThreadgroup,
                    "Metal workgroup exceeds pipeline limit for " + name);
            if (name == "shuffle")
                require(pipeline.state.threadExecutionWidth >= 16, "Metal SIMD group too narrow");
        }
        return pipeline;
    }

    // Clearing a level touches neither the scaling nor another level, and each
    // soil law writes only its own points, so these may run side by side.
    static bool Independent(const std::string& previous, const std::string& next)
    {
        if (next == "zero") return previous == "scale" || previous == "zero";
        const bool law = previous == "hardening" || previous == "cam" || previous == "soft";
        return law && (next == "cam" || next == "soft" || next == "elastic");
    }

    void Start(Condition condition)
    {
        const auto first = uint32_t(mDispatches.size());
        if (!mGroups.empty() && mGroups.back().first == first) mGroups.pop_back();
        mGroups.push_back({condition, first, 0});
    }

    void CompileGate()
    {
        const std::string text = "#include <metal_stdlib>\nusing namespace metal;\n"
            "struct Group { uint condition, first, count; };\n"
            "kernel void gate(device const int* ids [[buffer(0)]], device uint* range [[buffer(1)]],\n"
            "                 constant Group& group [[buffer(2)]])\n{\n"
            "    const int phase = ids[" + std::to_string(PHASE) + "];\n"
            "    const bool run = group.condition == " + std::to_string(SOLVING) + " ? phase == " + std::to_string(SOLVE) +
            " : group.condition == " + std::to_string(ITERATING) + " ? phase == " + std::to_string(KRYLOV) +
            " : ids[" + std::to_string(STATUS) + "] == 0 && phase != " + std::to_string(KRYLOV) + ";\n"
            "    range[0] = group.first;\n    range[1] = run ? group.count : 0;\n}\n";
        NSError* error   = nil;
        auto     library = [mGpu newLibraryWithSource:@(text.c_str()) options:nil error:&error];
        if (library) mGate = [mGpu newComputePipelineStateWithFunction:[library newFunctionWithName:@"gate"] error:&error];
        if (!mGate) throw std::runtime_error(std::string("gate: ") + error.localizedDescription.UTF8String);
    }

public:
    static constexpr auto backend = "metal";
    size_t uploads = 0, reads = 0;
    uint64_t dispatches = 0, transfer_submits = 0;

    void Open(const std::filesystem::path& folder, bool fp64, const std::string& selector)
    {
        require(!fp64, "Metal on Apple Silicon requires FP32");
        mGpu = MTLCreateSystemDefaultDevice();
        require(mGpu && mGpu.hasUnifiedMemory, "An Apple unified memory GPU is required");
        require(std::string(Name()).find(selector) != std::string::npos, "No matching Metal GPU");
        mQueue = [mGpu newCommandQueue];
        require(mQueue != nil, "Cannot create Metal queue");
        CompileGate();
        mSource = folder / "metal";
        std::ifstream sizes(mSource / "threads.txt");
        std::string name;
        MTLSize t{};
        while (sizes >> name >> t.width >> t.height >> t.depth) mPipelines[name].threads = t;
        require(sizes.eof() && !mPipelines.empty(), "Missing or invalid Metal workgroup table");
        std::cout << "METAL device=\"" << Name() << "\" memory=unified" << std::endl;
    }

    void Guard(size_t extra = 0)
    {
        const size_t used = mGpu.currentAllocatedSize;
        mHeapPeak = std::max(mHeapPeak, used);
        require(std::max(used, mAllocated) + extra + reserve <=
                    std::min<uint64_t>(budget, mGpu.recommendedMaxWorkingSetSize),
                "Metal allocation would exceed working set or 24 GB guard");
    }

    void Prepare(size_t graph, size_t data, size_t factors)
    {
        const size_t sizes[] = {graph, data, std::max<size_t>(4, factors)};
        Guard(graph + data + sizes[2]);
        for (int i = 0; i < 3; ++i) {
            require(sizes[i] <= mGpu.maxBufferLength, "Metal buffer size limit");
            mBuffers[i] = [mGpu newBufferWithLength:sizes[i] options:i == 2 ? MTLResourceStorageModePrivate
                                                                          : MTLResourceStorageModeShared];
            require(mBuffers[i] != nil, "Metal allocation failed");
            mAllocated += mBuffers[i].allocatedSize;
        }
        mPeak = mAllocated;
        Guard();
    }

    template <class T>
    void Upload(const void* layout, size_t width, const void* graph, size_t indices,
                const std::vector<double>& values)
    {
        static_assert(std::is_same_v<T, float>);
        auto* base = static_cast<char*>(mBuffers[0].contents);
        std::memcpy(base, layout, width);
        std::memcpy(base + width, graph, indices);
        std::copy(values.begin(), values.end(), static_cast<T*>(mBuffers[1].contents));
        uploads = width + indices + values.size() * sizeof(T);
    }

    void Begin()
    {
        mDispatches.clear();
        mGroups.clear();
        Start(ACTIVE);
        mCommands = nil;
        mParameters = nil;
        mClearFrom = mBuffers[1].length;
    }

    void Clear(size_t first) { mClearFrom = first; }

    void Run(const std::string& name, uint32_t x, uint32_t y = 1, uint32_t z = 1, Push pc = {})
    {
        if (!x || !y || !z) return;
        mDispatches.push_back({Compile(name), MTLSizeMake(x, y, z), pc, !Independent(mPrevious, name)});
        mPrevious = name;
        ++dispatches;
    }

    // A solve that reaches convergence inside a group leaves the rest of that
    // group to the guards in its kernels.
    void BeginSolve() { Start(SOLVING); }
    void EndSolve() { Start(ACTIVE); }
    void BeginKrylov() { Start(ITERATING); }
    void EndKrylov() {}

    void End(size_t)
    {
        @autoreleasepool {
            auto desc = [MTLIndirectCommandBufferDescriptor new];
            desc.commandTypes = MTLIndirectCommandTypeConcurrentDispatch;
            desc.inheritPipelineState = NO;
            desc.inheritBuffers = NO;
            desc.maxKernelBufferBindCount = 4;
            const auto count = mDispatches.size();
            mParameters = [mGpu newBufferWithLength:count * sizeof(Push) options:MTLResourceStorageModeShared];
            mCommands = [mGpu newIndirectCommandBufferWithDescriptor:desc maxCommandCount:count
                                                              options:MTLResourceStorageModeShared];
            require(mCommands && mParameters, "Cannot allocate Metal command batch");
            for (size_t i = 0; i < mGroups.size(); ++i)
                mGroups[i].count = uint32_t(i + 1 < mGroups.size() ? mGroups[i + 1].first : count) - mGroups[i].first;
            mRanges = [mGpu newBufferWithLength:mGroups.size() * sizeof(MTLIndirectCommandBufferExecutionRange)
                                        options:MTLResourceStorageModePrivate];
            require(mRanges != nil, "Cannot allocate Metal command ranges");
            mPeak = std::max(mPeak, mAllocated + mParameters.allocatedSize + mCommands.allocatedSize +
                                        mRanges.allocatedSize);
            Guard();
            auto* constants = static_cast<Push*>(mParameters.contents);
            for (size_t i = 0; i < count; ++i) {
                const auto& dispatch = mDispatches[i];
                constants[i] = dispatch.parameters;
                auto cmd = [mCommands indirectComputeCommandAtIndex:i];
                [cmd setComputePipelineState:dispatch.pipeline.state];
                for (int j = 0; j < 3; ++j) [cmd setKernelBuffer:mBuffers[j] offset:0 atIndex:j];
                [cmd setKernelBuffer:mParameters offset:i * sizeof(Push) atIndex:3];
                [cmd concurrentDispatchThreadgroups:dispatch.grid threadsPerThreadgroup:dispatch.pipeline.threads];
                if (dispatch.wait) [cmd setBarrier];
            }
        }
    }

    void Execute()
    {
        @autoreleasepool {
            auto batch = [mQueue commandBuffer];
            if (mClearFrom < mBuffers[1].length) {
                auto blit = [batch blitCommandEncoder];
                [blit fillBuffer:mBuffers[1] range:NSMakeRange(mClearFrom, mBuffers[1].length - mClearFrom) value:0];
                [blit endEncoding];
            }
            auto encoder = [batch computeCommandEncoderWithDispatchType:MTLDispatchTypeConcurrent];
            for (auto buffer : mBuffers) [encoder useResource:buffer usage:MTLResourceUsageRead | MTLResourceUsageWrite];
            [encoder useResource:mParameters usage:MTLResourceUsageRead];
            [encoder setComputePipelineState:mGate];
            [encoder setBuffer:mBuffers[0] offset:sizeof(Layout) atIndex:0];
            for (size_t i = 0; i < mGroups.size(); ++i) {
                if (!mGroups[i].count) continue;
                const size_t offset = i * sizeof(MTLIndirectCommandBufferExecutionRange);
                [encoder setBuffer:mRanges offset:offset atIndex:1];
                [encoder setBytes:&mGroups[i] length:sizeof(Group) atIndex:2];
                [encoder dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(1, 1, 1)];
                [encoder memoryBarrierWithScope:MTLBarrierScopeBuffers];
                [encoder executeCommandsInBuffer:mCommands indirectBuffer:mRanges indirectBufferOffset:offset];
                [encoder memoryBarrierWithScope:MTLBarrierScopeBuffers];
            }
            [encoder endEncoding];
            [batch commit];
            [batch waitUntilCompleted];
            if (batch.status != MTLCommandBufferStatusCompleted)
                throw std::runtime_error(batch.error ? batch.error.localizedDescription.UTF8String
                                                     : "Metal submission failed");
        }
    }

    void Read(std::initializer_list<Download> regions)
    {
        for (const auto& part : regions) {
            if (!part.bytes) continue;
            require(part.buffer < 2, "Invalid Metal result buffer");
            auto buffer = mBuffers[part.buffer];
            require(part.offset <= buffer.length && part.bytes <= buffer.length - part.offset,
                    "Metal read exceeds buffer");
            std::memcpy(part.destination, static_cast<const char*>(buffer.contents) + part.offset, part.bytes);
            reads += part.bytes;
        }
    }

    int Status(size_t offset)
    {
        int status = 0;
        Read({{0, offset, &status, sizeof(status)}});
        return status;
    }

    void Mark(const char*) const {}
    bool ShuffleSupported() const { return true; }
    const char* Name() const { return mGpu.name.UTF8String; }
    bool Shared() const { return true; }
    size_t Peak() const { return mPeak; }
    size_t HeapPeak() const { return mHeapPeak; }
};
} // namespace Resident
