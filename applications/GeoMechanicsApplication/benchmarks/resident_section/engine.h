// Host dispatch and direct linear solvers. The CUDA build allocates the
// numerical state on the device, including the CSR matrix, RHS and solution.
#pragma once
#include "stages.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#include <cudss.h>
#else
#include <Eigen/SparseLU>
#include <omp.h>
#endif

namespace Section
{
using Clock = std::chrono::steady_clock;

inline double seconds(Clock::time_point t)
{
    return std::chrono::duration<double>(Clock::now() - t).count();
}

constexpr size_t budget = 24000000000ULL;

#ifdef __CUDACC__
inline void check(cudaError_t code)
{
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}

inline void check(cudssStatus_t code)
{
    if (code != CUDSS_STATUS_SUCCESS)
        throw std::runtime_error("cuDSS status " + std::to_string(int(code)));
}

__constant__ Grid device_grid;

template <void (*Operation)(const Grid&, int)>
__global__ void execute(int count)
{
    const int i = int(blockDim.x * blockIdx.x + threadIdx.x);
    if (i < count) Operation(device_grid, i);
}

__global__ void reduction()
{
    __shared__ Vec sums[256];
    __shared__ int invalid[256];
    const int      i       = int(threadIdx.x);
    int            failure = 0;
    sums[i]                = accumulate(device_grid, i, 256, failure);
    invalid[i]             = failure;
    __syncthreads();
    for (int n = 128; n > 0; n /= 2) {
        if (i < n) {
            sums[i] = sums[i] + sums[i + n];
            if (invalid[i + n]) invalid[i] = invalid[i + n];
        }
        __syncthreads();
    }
    if (i == 0) decide(device_grid, sums[0], invalid[0]);
}
#endif

struct Storage {
    std::vector<void*> allocated;
    size_t             bytes = 0, uploaded = 0, downloaded = 0, device_peak = 0;
    Storage()                          = default;
    Storage(const Storage&)            = delete;
    Storage& operator=(const Storage&) = delete;

    ~Storage()
    {
        for (auto p : allocated) {
#ifdef __CUDACC__
            cudaFree(p);
#else
            std::free(p);
#endif
        }
    }

    void guard(size_t requested = 0)
    {
#ifdef __CUDACC__
        size_t available, total;
        check(cudaMemGetInfo(&available, &total));
        device_peak = std::max(device_peak, total - available);
        if (requested + 512000000ULL > available || device_peak + requested + 512000000ULL > budget)
            throw std::runtime_error("GPU memory budget exceeded");
#else
        if (bytes + requested > budget) throw std::runtime_error("Workspace exceeds 24 GB");
#endif
    }

    template <class T>
    T* make(size_t n, const T* source = nullptr)
    {
        const size_t size = n * sizeof(T);
        guard(size);
        T* ptr = nullptr;
#ifdef __CUDACC__
        check(cudaMalloc(&ptr, size));
        if (source) {
            check(cudaMemcpy(ptr, source, size, cudaMemcpyHostToDevice));
            uploaded += size;
        } else check(cudaMemset(ptr, 0, size));
#else
        ptr = static_cast<T*>(std::calloc(n, sizeof(T)));
        if (!ptr) throw std::bad_alloc();
        if (source) std::copy_n(source, n, ptr);
#endif
        bytes += size;
        allocated.push_back(ptr);
        return ptr;
    }

    template <class T>
    T* put(const std::vector<T>& a)
    {
        return make(a.size(), a.data());
    }

    template <class T>
    void read(T* target, const T* source, size_t n = 1)
    {
#ifdef __CUDACC__
        check(cudaMemcpy(target, source, n * sizeof(T), cudaMemcpyDeviceToHost));
        downloaded += n * sizeof(T);
#else
        std::copy_n(source, n, target);
#endif
    }
};

inline std::vector<Real> subdivide(const std::vector<Real>& knots, int n)
{
    std::vector<Real> x{knots.front()};
    for (size_t i = 1; i < knots.size(); ++i) {
        for (int k = 1; k < n; ++k)
            x.push_back(knots[i - 1] + (knots[i] - knots[i - 1]) * k / n);
        x.push_back(knots[i]);
    }
    return x;
}

inline Grid build(Storage& mem, std::vector<Real>& depth, int n, int steps, const std::string& path, bool small)
{
    std::ifstream     in(path);
    std::vector<Card> materials;
    for (int i = 0; i < 8; ++i) {
        int  layer = -1, variant = -1;
        Card m{};
        in >> layer >> variant >> m.e50 >> m.eur >> m.k0 >> m.sin_phi >> m.shift >> m.strength >>
            m.alpha >> m.aspect >> m.href >> m.ratio >> m.g0;
        if (!in || layer != i % 4 || variant != i / 4 ||
            !(m.eur > 0 && m.e50 > 0 && m.href > 0 && m.aspect > 0 && m.shift >= 0 && m.k0 > 0 &&
              m.k0 < 1 && m.alpha > 1 && m.strength > 0 && (m.g0 > 0) == (variant == 1)))
            throw std::runtime_error("Invalid Section A-A calibration");
        if (variant == int(small)) materials.push_back(m);
    }
    const auto x =
        subdivide({-65.5, -50, -36, -26, -18, -13, -9, -6, -4, -2, -1, 0,  1,  2,  4,  6,   9.5,
                   13,    15,  17,  18,  19,  20,  21, 23, 25, 28, 32, 37, 45, 55, 69, 84.5},
                  n);
    depth = subdivide({0,  1,  1.5, 3,  4,  4.5, 6,  7,  7.5, 9,  10, 10.5, 12, 13, 15,
                       17, 19, 21,  23, 25, 28,  30, 33, 36,  40, 46, 55,   66, 83},
                      n);
    Grid g{};
    g.div     = n;
    g.nx      = int(x.size());
    g.nz      = int(depth.size());
    g.wall_a  = 11 * n;
    g.wall_b  = 21 * n;
    g.toe     = 22 * n;
    g.cells   = (g.nx - 1) * (g.nz - 1);
    g.ndof    = 2 * g.nx * g.nz + 2 * (g.toe + 1);
    g.nominal = Real(1) / steps;
    // One pattern covers all seven stages. Inactive and constrained rows
    // are identities. Symbolic analysis is reused between factorizations.
    std::vector<std::vector<int>> adjacency(g.ndof);
    for (int i = 0; i < g.ndof; ++i)
        adjacency[i].push_back(i);
    auto connect = [&](const auto& indices) {
        for (int a : indices)
            for (int b : indices)
                adjacency[a].push_back(b);
    };
    for (int j = 0; j < g.nz - 1; ++j)
        for (int i = 0; i < g.nx - 1; ++i) {
            int ids[8];
            for (int k = 0; k < 8; ++k)
                ids[k] = g.node(i, j) + g.offset(k / 2) + k % 2;
            connect(ids);
        }
    for (int side = 0; side < 2; ++side)
        for (int j = 0; j < g.toe; ++j) {
            const int col = side ? g.wall_b : g.wall_a;
            const int a = g.node(col, j), b = g.node(col, j + 1);
            const int ids[6] = {a, g.rot(side, j), b, g.rot(side, j + 1), a + 1, b + 1};
            connect(ids);
        }
    for (int r = 0; r < 4; ++r) {
        const int ids[2] = {g.node(g.wall_a, g.strut(r)), g.node(g.wall_b, g.strut(r))};
        connect(ids);
    }
    std::vector<int> rows{0}, cols;
    for (auto& a : adjacency) {
        std::sort(a.begin(), a.end());
        cols.insert(cols.end(), a.begin(), std::unique(a.begin(), a.end()));
        rows.push_back(int(cols.size()));
    }
    g.nnz            = int(cols.size());
    g.rows           = mem.put(rows);
    g.cols           = mem.put(cols);
    g.x              = mem.put(x);
    g.z              = mem.put(depth);
    g.layers         = mem.put(materials);
    g.states         = mem.make<State<Real>>(8 * g.cells);
    g.tangent        = mem.make<Tangent>(4 * g.cells);
    g.invalid        = mem.make<int>(4 * g.cells);
    g.excess         = mem.make<Real>(2 * g.cells);
    g.change         = mem.make<Tensor<Real>>(4 * g.cells);
    g.accepted_force = mem.make<Real>(g.ndof);
    g.trial_force    = mem.make<Real>(g.ndof);
    if constexpr (sizeof(Real) == 4) {
        g.wall_delta   = mem.make<Real>(6 * (g.toe + 1));
        g.volume_delta = mem.make<Real>(g.cells);
    }
    g.elements       = mem.make<Element>(g.cells);
    g.locals         = mem.make<Local>(g.cells);
    g.u              = mem.make<Real>(g.ndof);
    g.du             = mem.make<Real>(g.ndof);
    g.test           = mem.make<Real>(g.ndof);
    g.direction      = mem.make<Real>(g.ndof);
    g.boundary       = mem.make<Real>(g.ndof);
    g.release        = mem.make<Real>(g.ndof);
    g.rhs            = mem.make<Real>(g.ndof);
    g.values         = mem.make<Real>(g.nnz);
    g.profile        = mem.make<Real>(28 * (g.toe + 1));
    g.control        = mem.make<Controller>(1);
    g.stages         = mem.make<Record>(7);
#ifdef __CUDACC__
    check(cudaMemcpyToSymbol(device_grid, &g, sizeof(Grid)));
    mem.uploaded += sizeof(Grid);
#endif
    return g;
}

#ifdef __CUDACC__
using Stream = cudaStream_t;
#else
using Stream = void*;
#endif

template <void (*Operation)(const Grid&, int)>
inline void launch(const Grid& g, int n, Stream stream = nullptr)
{
#ifdef __CUDACC__
    execute<Operation><<<(n + 127) / 128, 128, 0, stream>>>(n);
    check(cudaPeekAtLastError());
#else
    if (n == 1) {
        Operation(g, 0);
        return;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        Operation(g, i);
#endif
}

template <bool WithTangent>
inline void assemble_system(const Grid& g, bool initial, Stream stream = nullptr)
{
    launch<prepare>(g, g.ndof, stream);
    if (!initial) launch<point<WithTangent>>(g, 4 * g.cells, stream);
    launch<element<WithTangent>>(g, g.cells, stream);
    launch<assemble<WithTangent>>(g, g.ndof, stream);
#ifdef __CUDACC__
    reduction<<<1, 256, 0, stream>>>();
    check(cudaPeekAtLastError());
#else
    int        failure = 0;
    const auto sum     = accumulate(g, 0, 1, failure);
    decide(g, sum, failure);
#endif
}

class Factorization
{
#ifdef __CUDACC__
    cudssHandle_t handle = nullptr;
    cudssConfig_t config = nullptr;
    cudssData_t   data   = nullptr;
    cudssMatrix_t A = nullptr, B = nullptr, X = nullptr;

    void phase(int which) { check(cudssExecute(handle, which, config, data, A, X, B)); }
#else
    using Sparse = Eigen::SparseMatrix<Real>;
    Eigen::SparseLU<Sparse> solver;
#endif
    bool symbolic = false;

public:
#if defined(RESIDENT_GRAPH) && defined(__CUDACC__)
    void set_stream(cudaStream_t stream) { check(cudssSetStream(handle, stream)); }
#endif
    explicit Factorization(const Grid& g)
    {
#ifdef __CUDACC__
        const auto type = sizeof(Real) == 8 ? CUDSS_R_64F : CUDSS_R_32F;
        check(cudssCreate(&handle));
        check(cudssConfigCreate(&config));
        if constexpr (sizeof(Real) == 4) {
            int steps = 2;
            check(cudssConfigSet(config, CUDSS_CONFIG_IR_N_STEPS, &steps, sizeof(steps)));
        }
        check(cudssDataCreate(handle, &data));
        check(cudssMatrixCreateCsr(&A, g.ndof, g.ndof, g.nnz, g.rows, nullptr, g.cols, g.values, CUDSS_R_32I,
                                   CUDSS_R_32I, type, CUDSS_MTYPE_GENERAL, CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO));
        check(cudssMatrixCreateDn(&B, g.ndof, 1, g.ndof, g.rhs, type, CUDSS_LAYOUT_COL_MAJOR));
        check(cudssMatrixCreateDn(&X, g.ndof, 1, g.ndof, g.direction, type, CUDSS_LAYOUT_COL_MAJOR));
#else
        (void)g;
#endif
    }

    ~Factorization()
    {
#ifdef __CUDACC__
        cudssMatrixDestroy(A);
        cudssMatrixDestroy(B);
        cudssMatrixDestroy(X);
        cudssDataDestroy(handle, data);
        cudssConfigDestroy(config);
        cudssDestroy(handle);
#endif
    }

    Factorization(const Factorization&)            = delete;
    Factorization& operator=(const Factorization&) = delete;

    void solve(const Grid& g)
    {
#ifdef __CUDACC__
        if (!symbolic) phase(CUDSS_PHASE_ANALYSIS);
        phase(CUDSS_PHASE_FACTORIZATION);
        phase(CUDSS_PHASE_SOLVE);
#else
        using Vector   = Eigen::Matrix<Real, Eigen::Dynamic, 1>;
        const Sparse K = Eigen::Map<const Eigen::SparseMatrix<Real, Eigen::RowMajor>>(
            g.ndof, g.ndof, g.nnz, g.rows, g.cols, g.values);
        if (!symbolic) solver.analyzePattern(K);
        solver.factorize(K);
        if (solver.info() != Eigen::Success) throw std::runtime_error("Singular section matrix");
        Eigen::Map<Vector> x(g.direction, g.ndof);
        x = solver.solve(Eigen::Map<const Vector>(g.rhs, g.ndof));
#endif
        symbolic = true;
    }
};
} // namespace Section
