// Dispatch the same numerical kernels on the CPU, Metal or CUDA.
#pragma once

#include "schema.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(METAL_HOST)
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#elif defined(__CUDACC__)
#include <cuda_runtime.h>
#else
#include <omp.h>
#endif

namespace North
{
#if !defined(METAL_HOST)
using std::isfinite;
#include "hardening.h"
#include "kernels.h"
#endif

#define PASSES(X)                                                                           \
    X(initialize_cells)                                                                     \
    X(initialize_nodes)                                                                     \
    X(begin_case)                                                                           \
    X(predict) X(material) X(forces) X(assemble) X(prepare_solve) X(product_p) X(product_s) \
        X(make_s) X(update_x) X(update_p) X(equilibrium) X(initial_norm) X(projection)      \
            X(minimal_residual) X(direction)
#define ENUM_PASS(name) name,
enum class Task { PASSES(ENUM_PASS) Count };
#undef ENUM_PASS

constexpr std::size_t budget = 24000000000ULL;
using Clock                  = std::chrono::steady_clock;

inline double seconds(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

#ifdef __CUDACC__
inline void check(cudaError_t error)
{
    if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}
#endif

#if defined(__CUDACC__) && defined(RESIDENT_GRAPH)
// One graph owns the entire path from the first Newton trial to completion.
// Stop on the device at the same work limit as the portable batched path.
__global__ void continue_case(Real* data, cudaGraphConditionalHandle loop, int max_tickets)
{
    data[TicketCount] += 1;
    cudaGraphSetConditional(loop, data[Action] < Finished && data[TicketCount] < max_tickets);
}
#endif

class Engine
{
public:
    Engine(const Layout& layout, std::size_t bytes, const std::vector<Real>& grid, const std::string& source)
        : allocated(bytes), uploaded(grid.size() * sizeof(Real)), c(layout)
    {
        if (bytes > budget) throw std::runtime_error("24 GB workspace limit exceeded");
#if defined(METAL_HOST)
        device = MTLCreateSystemDefaultDevice();
        if (!device) throw std::runtime_error("Metal device unavailable");
        name = device.name.UTF8String;
        if (!device.hasUnifiedMemory || bytes > device.maxBufferLength || bytes > device.recommendedMaxWorkingSetSize)
            throw std::runtime_error(
                "Requires unified memory and a workspace within the device budget");
        std::string code = "#include <metal_stdlib>\nusing namespace metal;\n";
        for (const auto* file : {"schema.h", "hardening.h", "kernels.h"}) {
            std::ifstream input(source + "/" + file);
            if (!input) throw std::runtime_error("Cannot open shader source " + std::string(file));
            for (std::string line; std::getline(input, line);) {
                if (line == "#include \"controller.h\"") {
                    std::ifstream controller(source + "/controller.h");
                    if (!controller) throw std::runtime_error("Missing controller.h");
                    code.append(std::istreambuf_iterator<char>(controller), {});
                } else code += line + "\n";
            }
        }
        MTLCompileOptions* opts         = [MTLCompileOptions new];
        opts.mathMode                   = MTLMathModeSafe;
        opts.mathFloatingPointFunctions = MTLMathFloatingPointFunctionsPrecise;
        NSError* error                  = nil;
        id<MTLLibrary> lib = [device newLibraryWithSource:[NSString stringWithUTF8String:code.c_str()]
                                                  options:opts
                                                    error:&error];
        if (!lib) throw std::runtime_error(error.localizedDescription.UTF8String);
#define BUILD_PASS(fn)                                                                      \
    {                                                                                       \
        auto function = [lib newFunctionWithName:@ #fn];                                    \
        auto pipeline = [device newComputePipelineStateWithFunction:function error:&error]; \
        if (!pipeline) throw std::runtime_error(error.localizedDescription.UTF8String);     \
        pipelines[int(Task::fn)] = pipeline;                                                \
    }
        PASSES(BUILD_PASS)
#undef BUILD_PASS
        const auto simd_width = pipelines[int(Task::projection)].threadExecutionWidth;
        for (auto pipeline : pipelines) {
            if (simd_width < 16 || simd_width > 128 || 128 % simd_width || pipeline.threadExecutionWidth != simd_width)
                throw std::runtime_error("Incompatible SIMD group widths for the Metal reductions");
        }
        queue      = [device newCommandQueue];
        buffer     = [device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        parameters = [device newBufferWithBytes:&c
                                         length:sizeof(Layout)
                                        options:MTLResourceStorageModeShared];
        if (!buffer || !parameters || !queue)
            throw std::runtime_error("Metal queue or allocation failed");
        data = static_cast<Real*>(buffer.contents);
        std::copy(grid.begin(), grid.end(), data + c.xy);
        device_bytes = device.currentAllocatedSize;
#elif defined(__CUDACC__)
        cudaDeviceProp prop{};
        check(cudaGetDeviceProperties(&prop, 0));
        name = prop.name;
        std::size_t free_bytes, total;
        check(cudaMemGetInfo(&free_bytes, &total));
        // Count the CUDA context and existing device allocations conservatively.
        if (bytes + 512000000ULL > free_bytes || bytes + 512000000ULL + total - free_bytes > budget)
            throw std::runtime_error("CUDA workspace would exceed 24 GB including reserve");
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaMalloc(&data, bytes));
        check(cudaMemsetAsync(data, 0, bytes, stream));
        check(cudaMemcpyAsync(data + c.xy, grid.data(), uploaded, cudaMemcpyHostToDevice, stream));
        check(cudaMemcpyToSymbolAsync(configuration, &c, sizeof(Layout), 0, cudaMemcpyHostToDevice, stream));
        check(cudaStreamSynchronize(stream));
        track_memory();
#else
        name = "OpenMP CPU (" + std::to_string(omp_get_max_threads()) + " threads)";
        memory.resize(bytes / sizeof(Real));
        data = memory.data();
        std::copy(grid.begin(), grid.end(), data + c.xy);
#endif
    }

    ~Engine()
    {
#ifdef __CUDACC__
        if (plan) cudaGraphExecDestroy(plan);
        if (graph) cudaGraphDestroy(graph);
        cudaFree(data);
        cudaStreamDestroy(stream);
#endif
    }

    Engine(const Engine&)            = delete;
    Engine& operator=(const Engine&) = delete;

    void run(int batch, int tickets)
    {
        launch(Task::initialize_cells, c.cells);
        launch(Task::initialize_nodes, c.nodes);
        launch(Task::begin_case, 1);
#ifdef __CUDACC__
#ifdef RESIDENT_GRAPH
        check(cudaGraphCreate(&graph, 0));
        cudaGraphConditionalHandle loop;
        check(cudaGraphConditionalHandleCreate(&loop, graph, 1, cudaGraphCondAssignDefault));
        cudaGraphNodeParams p{};
        p.type               = cudaGraphNodeTypeConditional;
        p.conditional.handle = loop;
        p.conditional.type   = cudaGraphCondTypeWhile;
        p.conditional.size   = 1;
        cudaGraphNode_t node;
        check(cudaGraphAddNode(&node, graph, nullptr, nullptr, 0, &p));
        auto body = p.conditional.phGraph_out[0];
        check(cudaStreamBeginCaptureToGraph(stream, body, nullptr, nullptr, 0, cudaStreamCaptureModeThreadLocal));
        ticket(batch);
        continue_case<<<1, 1, 0, stream>>>(data, loop, 10001 * tickets);
        check(cudaPeekAtLastError());
        check(cudaStreamEndCapture(stream, &body));
#else
        check(cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal));
        ticket(batch);
        check(cudaStreamEndCapture(stream, &graph));
#endif
        check(cudaGraphInstantiate(&plan, graph, nullptr, nullptr, 0));
        track_memory();
        cudaEvent_t start, stop;
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
        check(cudaEventRecord(start, stream));
#endif
        Real action = Predict;
#if defined(__CUDACC__) && defined(RESIDENT_GRAPH)
        check(cudaGraphLaunch(plan, stream));
#else
        int submitted = 0;
        while (action < Finished) {
            if (submitted * batch >= 10001 * 32 * 32)
                throw std::runtime_error("Schedule limit exceeded");
            int count = tickets;
#if defined(METAL_HOST)
            // Group the first submission using the mesh and the nominal step
            // count. This estimate only affects polling. Shorter follow-up
            // submissions limit idle dispatches after convergence.
            if (polls == 0) {
                const int construction = (c.grading > 0 ? 4 : 0) + 8 + 16;
                // Estimate groups per loading step from the measured work at
                // 0.125 and 0.25 mm. The first station is the zero-load datum.
                // Cap batches by node count to bound work on larger grids.
                const double load_weight = std::clamp(0.75 + 3.0 * c.step, 1.0, 1.5);
                const auto groups = c.bed * (2.0 * construction + load_weight * (c.station_count - 1));
                const auto limit = std::clamp(100000 / c.nodes, 1, 16);
                count *= std::min(limit, int(std::ceil(groups / tickets)));
            }
            @autoreleasepool {
                for (int t = 0; t < count; ++t)
                    ticket(batch);
                [encoder endEncoding];
                [commands commit];
                [commands waitUntilCompleted];
                if (commands.status != MTLCommandBufferStatusCompleted)
                    throw std::runtime_error(commands.error.localizedDescription.UTF8String);
                gpu_time += commands.GPUEndTime - commands.GPUStartTime;
                device_bytes = std::max<std::size_t>(device_bytes, device.currentAllocatedSize);
                encoder      = nil;
                commands     = nil;
                action       = data[Action];
            }
#elif defined(__CUDACC__)
            for (int t = 0; t < tickets; ++t)
                check(cudaGraphLaunch(plan, stream));
            check(cudaMemcpyAsync(&action, data + Action, sizeof(Real), cudaMemcpyDeviceToHost, stream));
            check(cudaStreamSynchronize(stream));
            track_memory();
#else
            for (int t = 0; t < tickets && data[Action] < Finished; ++t)
                ticket(batch);
            action = data[Action];
            if (std::getenv("FOOTING_PROGRESS") && polls % 8 == 0)
                std::cerr << "progress=" << data[StepCount] << " phase=" << data[Stage]
                          << " position=" << data[Position] << " residual=" << std::sqrt(data[Residual2])
                          << " retries=" << data[Retries] << " krylov=" << data[KrylovCount] << std::endl;
#endif
            submitted += count;
            ++polls;
        }
#endif
#ifdef __CUDACC__
        check(cudaEventRecord(stop, stream));
        check(cudaEventSynchronize(stop));
        float ms;
        check(cudaEventElapsedTime(&ms, start, stop));
        gpu_time = ms / 1000.;
        cudaEventDestroy(start);
        cudaEventDestroy(stop);
        check(cudaMemcpy(status.data(), data, ControlSize * sizeof(Real), cudaMemcpyDeviceToHost));
#ifdef RESIDENT_GRAPH
        track_memory();
        action = status[Action];
        if (action < Finished) throw std::runtime_error("Schedule limit exceeded");
        dispatches = 3 + (dispatches - 2) * static_cast<long long>(status[TicketCount]);
#else
        dispatches = 3 + (dispatches - 3) * tickets * polls;
#endif
#else
        std::copy_n(data, ControlSize, status.begin());
#endif
        if (action != Finished) {
            std::ostringstream error;
            error << "GPU/CPU schedule failed code=" << status[ErrorCode] << " phase=" << status[Stage]
                  << " position=" << status[Position] << " invalid_gp_plus_one=" << status[Invalid]
                  << " norm=" << std::sqrt(status[Residual2]) << " cuts=" << status[Retries];
            throw std::runtime_error(error.str());
        }
        records.resize((std::size_t(status[StepCount]) + 1) * RecordSize);
#ifdef __CUDACC__
        check(cudaMemcpy(records.data(), data + c.records, records.size() * sizeof(Real), cudaMemcpyDeviceToHost));
#else
        std::copy_n(data + c.records, records.size(), records.begin());
#endif
    }

    std::array<Real, ControlSize> status{};
    std::vector<Real>             records;
    std::string                   name;
    std::size_t                   allocated, uploaded, device_bytes = 0;
    long long                     dispatches = 0, polls = 0;
    double                        gpu_time = 0;

private:
    const Layout& c;
    Real*         data = nullptr;
#if defined(METAL_HOST)
    id<MTLDevice>                device = nil;
    id<MTLCommandQueue>          queue  = nil;
    id<MTLBuffer>                buffer = nil, parameters = nil;
    id<MTLCommandBuffer>         commands                    = nil;
    id<MTLComputeCommandEncoder> encoder                     = nil;
    id<MTLComputePipelineState>  pipelines[int(Task::Count)] = {};
#elif defined(__CUDACC__)
    cudaStream_t    stream = nullptr;
    cudaGraph_t     graph  = nullptr;
    cudaGraphExec_t plan   = nullptr;

    void track_memory()
    {
        std::size_t free_bytes, total;
        check(cudaMemGetInfo(&free_bytes, &total));
        device_bytes = std::max(device_bytes, total - free_bytes);
        if (device_bytes > budget) throw std::runtime_error("CUDA memory budget exceeded");
    }
#else
    std::vector<Real> memory;
#endif

#if !defined(METAL_HOST) && !defined(__CUDACC__)
    // Walk contiguous tiles of each stencil diagonal so CPU workers can
    // vectorize across nodes instead of reloading 243 distant entries per row.
    void product(int input, int output)
    {
        constexpr int width = 64;
        const int     n = c.nx, N = c.nodes;
        const Real*   scale = data + c.scale;
        const Real*   src   = data + input;
        Real*         dst   = data + output;
#pragma omp parallel for schedule(static)
        for (int first = 0; first < N; first += width) {
            Real      y[3][width] = {};
            const int length      = std::min(width, N - first);
            for (int slot = 0; slot < 27; ++slot) {
                const int j = first + slot % 3 - 1 + n * ((slot / 3) % 3 - 1) + n * n * (slot / 9 - 1);
                const int begin = std::max(0, -j), end = std::min(length, N - j);
                for (int k = 0; k < 3; ++k) {
                    const Real* block = data + c.stiffness + (9 * slot + 3 * k) * N + first;
#pragma omp simd
                    for (int lane = begin; lane < end; ++lane) {
                        const int  col = j + k * N + lane;
                        const Real val = src[col] * scale[col];
                        y[0][lane] += val * block[lane];
                        y[1][lane] += val * block[lane + N];
                        y[2][lane] += val * block[lane + 2 * N];
                    }
                }
            }
            for (int k = 0; k < 3; ++k) {
#pragma omp simd
                for (int lane = 0; lane < length; ++lane) {
                    const int row = first + k * N + lane;
                    dst[row]      = scale[row] * y[k][lane];
                }
            }
        }
    }
#endif

    void ticket(int batch)
    {
        const int n = c.nodes;
#if !defined(__CUDACC__) && !defined(METAL_HOST)
        if (data[Action] <= Correct)
#endif
        {
            launch(Task::predict, 3 * n);
            launch(Task::material, c.points);
            launch(Task::forces, n);
            launch(Task::equilibrium, 1);
        }
#if !defined(__CUDACC__) && !defined(METAL_HOST)
        if (data[Action] == Assemble)
#endif
        {
            launch(Task::assemble, 27 * n);
            launch(Task::prepare_solve, 3 * n);
            launch(Task::initial_norm, 1);
        }
        for (int j = 0; j < batch; ++j) {
#if !defined(__CUDACC__) && !defined(METAL_HOST)
            if (data[LinearStatus] != 0) break;
#endif
            launch(Task::product_p, n);
            launch(Task::projection, 1);
            launch(Task::make_s, 3 * n);
            launch(Task::product_s, n);
            launch(Task::minimal_residual, 1);
            launch(Task::update_x, 3 * n);
            launch(Task::direction, 1);
            launch(Task::update_p, 3 * n);
        }
    }

    void launch(Task task, int count)
    {
        ++dispatches;
        const bool reduction = task >= Task::equilibrium;
#if defined(METAL_HOST)
        if (!encoder) {
            commands = [queue commandBuffer];
            if (task == Task::initialize_cells) {
                // Clear the control block and working arrays on the GPU in the
                // first command buffer. Leave the compact input slice intact.
                const auto start = std::size_t(c.xy) * sizeof(Real);
                const auto end   = start + uploaded;
                auto       blit  = [commands blitCommandEncoder];
                if (!blit) throw std::runtime_error("Metal initialization failed");
                [blit fillBuffer:buffer range:NSMakeRange(0, start) value:0];
                [blit fillBuffer:buffer range:NSMakeRange(end, allocated - end) value:0];
                [blit endEncoding];
            }
            encoder = [commands computeCommandEncoder];
            [encoder setBuffer:buffer offset:0 atIndex:0];
            [encoder setBuffer:parameters offset:0 atIndex:1];
        }
        auto p = pipelines[int(task)];
        [encoder setComputePipelineState:p];
        const auto width = reduction ? 256ul : std::min<NSUInteger>(128, p.maxTotalThreadsPerThreadgroup);
        if (width > p.maxTotalThreadsPerThreadgroup)
            throw std::runtime_error("Unsupported reduction width");
        [encoder dispatchThreads:MTLSizeMake(reduction ? 256 : count, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(width, 1, 1)];
#elif defined(__CUDACC__)
        const int threads = reduction ? 256 : 128;
        if (reduction) count = threads;
#define DISPATCH(fn)                                                              \
    case Task::fn:                                                                \
        fn<<<(count + threads - 1) / threads, threads, 0, stream>>>(data, count); \
        break;
        switch (task) {
            PASSES(DISPATCH) default : throw std::runtime_error("Invalid kernel");
        }
#undef DISPATCH
        check(cudaPeekAtLastError());
#else
        if (task == Task::product_p) return product(c.p, c.v);
        if (task == Task::product_s) return product(c.s, c.t);
#define DISPATCH(fn)                                                                                     \
    case Task::fn:                                                                                       \
        if (reduction || count == 1) fn(data, c, 0);                                                     \
        else {                                                                                           \
            _Pragma("omp parallel for schedule(static)") for (int i = 0; i < count; ++i) fn(data, c, i); \
        }                                                                                                \
        break;
        switch (task) {
            PASSES(DISPATCH) default : throw std::runtime_error("Invalid kernel");
        }
#undef DISPATCH
#endif
    }
};

#undef PASSES
} // namespace North
