// Native CUDA execution. A conditional graph owns the entire nonlinear
// solve. No CPU callback, status download or library fallback inside it.
#pragma once
#include "cuda_dispatch.h"

#if CUDART_VERSION < 12040
#error "Resident FEM needs CUDA 12.4 or newer for conditional graphs"
#endif

namespace Resident
{
inline void check_cuda(cudaError_t status, const char* operation)
{
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + " failed: " + cudaGetErrorString(status));
}

#define FEM_CUDA_CALL(operation) check_cuda((operation), #operation)

class Device
{
    struct Sequence {
        cudaGraph_t     graph = nullptr;
        cudaGraphNode_t last  = nullptr;

        void Append(CudaKernel kernel, dim3 grid, void** args)
        {
            cudaKernelNodeParams parameters{};
            parameters.func         = kernel.function;
            parameters.gridDim      = grid;
            parameters.blockDim     = kernel.threads;
            parameters.kernelParams = args;
            cudaGraphNode_t next = nullptr;
            FEM_CUDA_CALL(cudaGraphAddKernelNode(&next, graph, last ? &last : nullptr, last ? 1 : 0, &parameters));
            last = next;
        }

        Sequence Branch(cudaGraphConditionalHandle handle, bool loop)
        {
            cudaGraphNodeParams params{};
            params.type               = cudaGraphNodeTypeConditional;
            params.conditional.handle = handle;
            params.conditional.type   = loop ? cudaGraphCondTypeWhile : cudaGraphCondTypeIf;
            params.conditional.size   = 1;
            cudaGraphNode_t next      = nullptr;
#if CUDART_VERSION >= 13000
            FEM_CUDA_CALL(cudaGraphAddNode(&next, graph, last ? &last : nullptr, nullptr, last ? 1 : 0, &params));
#else
            FEM_CUDA_CALL(cudaGraphAddNode(&next, graph, last ? &last : nullptr, last ? 1 : 0, &params));
#endif
            last = next;
            return {params.conditional.phGraph_out[0]};
        }
    };

    cudaStream_t    mStream = nullptr;
    cudaGraph_t     mGraph = nullptr;
    cudaGraphExec_t mPlan = nullptr;
    cudaGraphConditionalHandle mOuter{}, mInner{};
    Sequence mIteration, mSolve, mKrylov;
    Sequence* mpRecording = nullptr;
    std::array<char*, 3> mBuffer{};
    std::array<size_t, 3> mBytes{};
    std::string mName;
    size_t mAllocated = 0, mHeapPeak = 0;
    bool mFp64 = false, mInitial = true;
    int* mpStatus = nullptr;
    size_t mStatusOffset = 0;

    void Select(Sequence& rSequence, cudaGraphConditionalHandle handle, int phase)
    {
        void* args[] = {&mBuffer[0], &handle, &phase};
        rSequence.Append({condition_kernel(), dim3(1)}, dim3(1), args);
        ++dispatches;
    }

    void ReleaseGraph()
    {
        if (mPlan) cudaGraphExecDestroy(mPlan);
        if (mGraph) cudaGraphDestroy(mGraph);
        mPlan = nullptr;
        mGraph = nullptr;
    }

public:
    static constexpr auto backend = "cuda";
    size_t uploads = 0, reads = 0;
    uint64_t dispatches = 0, transfer_submits = 0;

    Device() = default;
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;

    ~Device()
    {
        if (mStream) cudaStreamSynchronize(mStream);
        ReleaseGraph();
        for (auto* p : mBuffer)
            if (p) cudaFree(p);
        if (mpStatus) cudaFreeHost(mpStatus);
        if (mStream) cudaStreamDestroy(mStream);
    }

    void Open(const std::filesystem::path&, bool fp64, const std::string& selector)
    {
        mFp64 = fp64;
        int count = 0;
        FEM_CUDA_CALL(cudaGetDeviceCount(&count));
        for (int id = 0; id < count; ++id) {
            cudaDeviceProp properties{};
            FEM_CUDA_CALL(cudaGetDeviceProperties(&properties, id));
            if (std::string(properties.name).find(selector) == std::string::npos) continue;
            require(properties.warpSize == 32 && properties.maxThreadsPerBlock >= 256 &&
                        properties.sharedMemPerBlock >= (FRONT_LIMIT + 128) * (fp64 ? 8u : 4u),
                    "Insufficient resources for the CUDA kernels");
            FEM_CUDA_CALL(cudaSetDevice(id));
            mName = properties.name;
            break;
        }
        require(!mName.empty(), "No matching CUDA GPU");
        FEM_CUDA_CALL(cudaStreamCreateWithFlags(&mStream, cudaStreamNonBlocking));
        FEM_CUDA_CALL(cudaMallocHost(reinterpret_cast<void**>(&mpStatus), sizeof(int)));
        Guard();
        std::cout << "CUDA device=\"" << mName << "\" memory=staged conditional_graph=1" << std::endl;
    }

    void Guard(size_t extra = 0)
    {
        size_t free = 0, total = 0;
        FEM_CUDA_CALL(cudaMemGetInfo(&free, &total));
        mHeapPeak = std::max(mHeapPeak, total - free);
        require(extra + reserve <= free && std::max(total - free, mAllocated) + extra + reserve <= budget,
                "CUDA allocation would exceed available memory or 24 GB guard");
    }

    void Prepare(size_t graph, size_t data, size_t factors)
    {
        mBytes = {graph, data, std::max<size_t>(4, factors)};
        Guard(graph + data + mBytes[2]);
        for (size_t i = 0; i < mBytes.size(); ++i) {
            FEM_CUDA_CALL(cudaMalloc(reinterpret_cast<void**>(&mBuffer[i]), mBytes[i]));
            mAllocated += mBytes[i];
        }
        Guard();
    }

    template <class T>
    void Upload(const void* layout, size_t width, const void* graph, size_t indices,
                const std::vector<double>& values)
    {
        require(width + indices == mBytes[0] && values.size() * sizeof(T) <= mBytes[1] &&
                    mFp64 == (sizeof(T) == 8), "Invalid CUDA input layout");
        FEM_CUDA_CALL(cudaMemcpyAsync(mBuffer[0], layout, width, cudaMemcpyHostToDevice, mStream));
        FEM_CUDA_CALL(cudaMemcpyAsync(mBuffer[0] + width, graph, indices, cudaMemcpyHostToDevice, mStream));
        std::vector<float> packed;
        const void* data = values.data();
        if constexpr (sizeof(T) == 4) {
            packed.assign(values.begin(), values.end());
            data = packed.data();
        }
        FEM_CUDA_CALL(cudaMemcpyAsync(mBuffer[1], data, values.size() * sizeof(T), cudaMemcpyHostToDevice, mStream));
        FEM_CUDA_CALL(cudaStreamSynchronize(mStream));
        uploads = width + indices + values.size() * sizeof(T);
        ++transfer_submits;
    }

    void Clear(size_t offset)
    {
        require(offset <= mBytes[1], "Invalid CUDA clear range");
        FEM_CUDA_CALL(cudaMemsetAsync(mBuffer[1] + offset, 0, mBytes[1] - offset, mStream));
    }

    void Begin()
    {
        ReleaseGraph();
        FEM_CUDA_CALL(cudaGraphCreate(&mGraph, 0));
        mIteration = {mGraph};
        if (!mInitial) {
            FEM_CUDA_CALL(cudaGraphConditionalHandleCreate(&mOuter, mGraph, 1, cudaGraphCondAssignDefault));
            mIteration = mIteration.Branch(mOuter, true);
        }
        mpRecording = &mIteration;
    }

    void BeginSolve()
    {
        cudaGraphConditionalHandle needed{};
        FEM_CUDA_CALL(cudaGraphConditionalHandleCreate(&needed, mGraph, 0, 0));
        Select(mIteration, needed, SOLVE);
        mSolve = mIteration.Branch(needed, false);
        mpRecording = &mSolve;
    }

    void BeginKrylov()
    {
        FEM_CUDA_CALL(cudaGraphConditionalHandleCreate(&mInner, mGraph, 0, 0));
        Select(mSolve, mInner, KRYLOV);
        mKrylov = mSolve.Branch(mInner, true);
        mpRecording = &mKrylov;
    }

    void EndKrylov()
    {
        Select(mKrylov, mInner, KRYLOV);
        mpRecording = &mSolve;
    }

    void EndSolve() { mpRecording = &mIteration; }

    void Run(const std::string& name, uint32_t x, uint32_t y = 1, uint32_t z = 1, Push pc = {})
    {
        if (!x || !y || !z) return;
        require(x <= INT32_MAX && y <= 65535 && z <= 65535, "CUDA grid outside device range");
        const auto kernel = mFp64 ? Cuda64::find(name) : Cuda32::find(name);
        void* args[] = {&mBuffer[0], &mBuffer[1], &mBuffer[2], &pc};
        mpRecording->Append(kernel, dim3(x, y, z), args);
        ++dispatches;
    }

    void End(size_t offset)
    {
        require(offset + sizeof(int) <= mBytes[0], "Invalid CUDA status offset");
        mStatusOffset = offset;
        if (!mInitial) Select(mIteration, mOuter, -1);
        FEM_CUDA_CALL(cudaGraphInstantiateWithFlags(&mPlan, mGraph, 0));
        Guard();
    }

    void Execute()
    {
        FEM_CUDA_CALL(cudaGraphLaunch(mPlan, mStream));
        FEM_CUDA_CALL(cudaMemcpyAsync(mpStatus, mBuffer[0] + mStatusOffset, sizeof(int),
                                     cudaMemcpyDeviceToHost, mStream));
        FEM_CUDA_CALL(cudaStreamSynchronize(mStream));
        mInitial = false;
    }

    int Status(size_t offset)
    {
        require(offset == mStatusOffset, "Unexpected CUDA status offset");
        reads += sizeof(int);
        return *mpStatus;
    }

    void Read(std::initializer_list<Download> regions)
    {
        size_t total = 0;
        for (const auto& r : regions) {
            if (!r.bytes) continue;
            const size_t capacity = mBytes.at(r.buffer);
            require(r.offset <= capacity && r.bytes <= capacity - r.offset, "CUDA read exceeds allocation");
            FEM_CUDA_CALL(cudaMemcpyAsync(r.destination, mBuffer[r.buffer] + r.offset, r.bytes,
                                         cudaMemcpyDeviceToHost, mStream));
            total += r.bytes;
        }
        if (total) {
            FEM_CUDA_CALL(cudaStreamSynchronize(mStream));
            reads += total;
            ++transfer_submits;
        }
    }

    void Mark(const char*) const {}
    bool ShuffleSupported() const { return true; }
    const char* Name() const { return mName.c_str(); }
    bool Shared() const { return false; }
    size_t Peak() const { return mAllocated; }
    size_t HeapPeak() const { return mHeapPeak; }
};
#undef FEM_CUDA_CALL
} // namespace Resident
