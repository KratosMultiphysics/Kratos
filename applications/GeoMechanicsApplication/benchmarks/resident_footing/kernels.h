// Grid order: x fastest, z positive down. Each lane owns a Gauss point,
// a node, or a 3x3 stencil block. The assembly is a gather (no atomics).
#ifndef __METAL_VERSION__
#pragma once
#endif

#if defined(__METAL_VERSION__)
#define KERNEL(name)                                                                              \
    kernel void name(device Real* a [[buffer(0)]], constant Layout& c [[buffer(1)]],              \
                     uint i [[thread_position_in_grid]], uint lane [[thread_index_in_simdgroup]], \
                     uint lanes [[threads_per_simdgroup]])
#define GROUP threadgroup
#define SYNC threadgroup_barrier(mem_flags::mem_threadgroup)
#elif defined(__CUDACC__)
__constant__ Layout configuration;
#define KERNEL(name) __global__ void name(Real* a, int count)
#define GROUP __shared__
#define SYNC __syncthreads()
#else
#define KERNEL(name) inline void name(Real* a, const Layout& c, int i)
#endif
#ifdef __CUDACC__
#define INDEX                                                     \
    const Layout& c = configuration;                              \
    const int     i = int(blockIdx.x * blockDim.x + threadIdx.x); \
    if (i >= count) return
#else
#define INDEX
#endif

enum Reduction { Equilibrium, InitialNorm, Projection, MinimalResidual, Direction };

#include "controller.h"

FUNC Vec fetch3(BUFFER const Real* a, int base, int n, int i)
{
    return {a[base + i], a[base + i + n], a[base + i + 2 * n]};
}

FUNC void store3(BUFFER Real* a, int base, int n, int i, Vec v)
{
    a[base + i]         = v.x;
    a[base + i + n]     = v.y;
    a[base + i + 2 * n] = v.z;
}

FUNC Tensor fetch6(BUFFER const Real* a, int base, int n, int i)
{
    return {fetch3(a, base, n, i), fetch3(a, base + 3 * n, n, i)};
}

FUNC void store6(BUFFER Real* a, int base, int n, int i, Tensor t)
{
    store3(a, base, n, i, t.d);
    store3(a, base + 3 * n, n, i, t.o);
}

FUNC Real coord(Vec v, int j) { return j == 0 ? v.x : (j == 1 ? v.y : v.z); }

FUNC int vertex_offset(int corner, int n)
{
    return (corner & 1) + n * ((corner >> 1) & 1) + n * n * (corner >> 2);
}

FUNC Vec gradient(int v, int q, Vec inv)
{
    const Real plus = Real(0.5) + Real(0.5) / sqrt(Real(3)), minus = 1 - plus;
    const int  different = v ^ q;
    const Real x = (different & 1) ? minus : plus, y = (different & 2) ? minus : plus,
               z = (different & 4) ? minus : plus;
    return {((v & 1) ? inv.x : -inv.x) * y * z, ((v & 2) ? inv.y : -inv.y) * x * z,
            ((v & 4) ? inv.z : -inv.z) * x * y};
}

FUNC bool fixed_dof(int node, int k, PARAM Layout& c, bool loading)
{
    const int n = c.nx;
    const int x = node % n, y = (node / n) % n, z = node / (n * n);
    if (z == c.nz - 1) return true;
    if (k == 0) return x == 0 || x == n - 1;
    if (k == 1) return y == 0 || y == n - 1;
    return loading && z == 0 && x <= c.bed && y <= c.bed;
}

FUNC int incident_cell(int x, int y, int z, int v, PARAM Layout& c)
{
    const int n = c.nx - 1;
    x -= v & 1;
    y -= (v >> 1) & 1;
    z -= v >> 2;
    if (x < 0 || x >= n || y < 0 || y >= n || z < 0 || z >= c.nz - 1) return -1;
    return x + n * (y + n * z);
}

FUNC Tensor basis_elastic(int j, Real nu)
{
    const Tensor e = {{Real(j == 0), Real(j == 1), Real(j == 2)}, {Real(j == 3), Real(j == 4), Real(j == 5)}};
    return elastic(e, nu);
}

KERNEL(initialize_cells)
{
    INDEX;
    const int          n = c.nx - 1, x = i % n, y = (i / n) % n, z = i / (n * n);
    BUFFER const Real* xy    = a + c.xy;
    BUFFER const Real* depth = a + c.depth;
    const Real         dx = xy[x + 1] - xy[x], dy = xy[y + 1] - xy[y], dz = depth[z + 1] - depth[z];
    store3(a, c.geometry, c.cells, i, {1 / dx, 1 / dy, 1 / dz});
    a[c.geometry + 3 * c.cells + i] = dx * dy * dz / 8;
    // The horizontal layers and fixed pore pressure give a 1D K0 column.
    // For linear bricks the effective stress is constant at the layer mean.
    const Real d     = Real(0.5) * (depth[z] + depth[z + 1]);
    const Real v     = c.cover + c.grading + c.natural * (low(d, depth[c.water]) - depth[0]) +
                       c.submerged * high(0, low(d, depth[c.clay]) - depth[c.water]) +
                       c.deep * high(0, d - depth[c.clay]);
    const Real b     = v * (z < c.clay ? c.sand.k0 : c.clay_k0);
    const Vec  s     = {b, b, v};
    const Real gamma = shear_history(v - b, b, c.sand);
    const Real cap   = cap_radius({v, b, b}, c.sand);
    for (int q = 0; q < 8; ++q) {
        const int g = 8 * i + q;
        store6(a, c.accepted, c.points, g, {s, {0, 0, 0}});
        store3(a, c.accepted + 6 * c.points, c.points, g, {gamma, cap, b});
    }
}

KERNEL(initialize_nodes)
{
    INDEX;
    const int          n = c.nx, x = i % n, y = (i / n) % n, z = i / (n * n);
    BUFFER const Real* xy    = a + c.xy;
    BUFFER const Real* depth = a + c.depth;
    Real               bed = 0, outside = 0;
    if (z == 0) {
        for (int v = 0; v < 4; ++v) {
            const int u = x - (v & 1), w = y - (v >> 1);
            if (u < 0 || w < 0 || u >= n - 1 || w >= n - 1) continue;
            const Real area = (xy[u + 1] - xy[u]) * (xy[w + 1] - xy[w]) * Real(0.25);
            if (u < c.bed && w < c.bed) bed += area;
            else outside += area;
        }
    }
    a[c.area + i]           = bed;
    a[c.area + c.nodes + i] = outside;
    const Real h            = depth[z] - depth[0];
    const Real d2 = square(high(0, xy[x] - xy[c.bed])) + square(high(0, xy[y] - xy[c.bed]));
    a[c.predictor + i] = (1 - h / (depth[c.nz - 1] - depth[0])) / (1 + (d2 + h * h) / square(xy[c.bed]));
}

KERNEL(predict)
{
    INDEX;
    const int dest = slot_for(a, c.increment, c.previous);
    if (a[Action] == Correct) {
        a[dest + i] += a[c.x + i] * a[c.scale + i];
        return;
    }
    if (a[Action] != Predict) return;
    const int  k = i / c.nodes, node = i % c.nodes;
    const bool loading    = a[Stage] == Load;
    const Real settlement = loading ? a[Dt] / 1000 : 0;
    Real       u          = 0;
    if (loading && a[Position] > 0)
        u = (a[Dt] / a[LastDt]) * a[slot_for(a, c.previous, c.increment) + i];
    else if (loading && k == 2) u = settlement * a[c.predictor + node];
    if (fixed_dof(node, k, c, loading)) u = k == 2 && node < c.nx * c.nx ? settlement : 0;
    a[dest + i] = u;
}

// During stiffness assembly adjacent GPU lanes access the same quadrature
// point in adjacent cells. Produce this order directly, with no transpose pass.
// The CPU traverses all eight points of one cell in its inner loop.
FUNC int tangent_index(PARAM Layout& c, int e, int q)
{
#if defined(__METAL_VERSION__) || defined(COALESCED_TANGENT)
    return q * c.cells + e;
#else
    return 8 * e + q;
#endif
}

KERNEL(material)
{
    INDEX;
    if (a[Action] > Correct) return;
    const int accepted = slot_for(a, c.accepted, c.trial), trial = slot_for(a, c.trial, c.accepted);
    const int increment = slot_for(a, c.increment, c.previous);
    const int n = c.nx, e = i / 8, q = i % 8, ex = n - 1;
    const int x = e % ex, y = (e / ex) % ex, z = e / (ex * ex);
    const int first  = x + n * (y + n * z);
    const Vec inv    = fetch3(a, c.geometry, c.cells, e);
    Tensor    strain = {{0, 0, 0}, {0, 0, 0}};
    for (int j = 0; j < 8; ++j) {
        const Vec b = gradient(j, q, inv);
        const Vec u = fetch3(a, increment, c.nodes, first + vertex_offset(j, n));
        strain.d    = strain.d - Vec{u.x * b.x, u.y * b.y, u.z * b.z};
        strain.o = strain.o - Vec{u.y * b.z + u.z * b.y, u.x * b.z + u.z * b.x, u.x * b.y + u.y * b.x};
    }
    const int     t_index = tangent_index(c, e, q);
    const int     ng      = c.points;
    const Vec     history = fetch3(a, accepted + 6 * ng, ng, i);
    const History old     = {fetch6(a, accepted, ng, i), history.x, history.y, history.z};
    Tensor        ds;
    Vec           next = history;
    a[c.invalid + i]   = 0;
    if (z >= c.clay || (largest(strain.d) == 0 && largest(strain.o) == 0)) {
        const Real young = z >= c.clay ? c.clay_e : c.sand.eur * pressure_factor(old.minor, c.sand);
        const Real nu    = z >= c.clay ? c.clay_nu : c.sand.nu;
        const Tensor unit = elastic(strain, nu);
        ds                = {young * unit.d, young * unit.o};
        for (int j = 0; j < 6; ++j) {
            const Tensor t = basis_elastic(j, nu);
            store6(a, c.tangent + 6 * j * ng, ng, t_index, {young * t.d, young * t.o});
        }
    } else {
        const Tensor load = elastic(strain, c.sand.nu);
        ReturnPoint  r;
        if (!solve_point(old, load, c.sand, r)) {
            a[c.invalid + i] = 1;
            store6(a, c.stress_change, ng, i, {{0, 0, 0}, {0, 0, 0}});
            return;
        }
        // Compute the stress change directly. Subtracting large total
        // stresses loses the far-field residual in single precision.
        const Vec correction =
            projected(r.trial, r.edge) - r.trial - r.modulus * projected(r.plastic, r.edge);
        const Tensor delta      = rotate({correction, {0, 0, 0}}, transpose3(r.axes));
        ds                      = add_scaled(delta, r.modulus, load);
        next                    = {r.gamma, r.cap, r.stress.z};
        const Frame  inverse    = inverse3(r.jac);
        const Tensor local_load = rotate(load, r.axes);
        for (int j = 0; j < 6; ++j) {
            const Tensor t = tangent_column(r, inverse, local_load, basis_elastic(j, c.sand.nu));
            store6(a, c.tangent + 6 * j * ng, ng, t_index, t);
        }
    }
    store6(a, trial, ng, i, add_scaled(old.stress, 1, ds));
    store3(a, trial + 6 * ng, ng, i, next);
    store6(a, c.stress_change, ng, i, ds);
}

KERNEL(forces)
{
    INDEX;
    if (a[Action] > Correct) return;
    const int n = c.nx, x = i % n, y = (i / n) % n, z = i / (n * n);
    // Difference from the last accepted equilibrium. Fixed gravity and
    // hydrostatic tractions cancel, and the small residual is carried over.
    Vec        f       = fetch3(a, slot_for(a, c.balance, c.residual), c.nodes, i);
    const int  stage   = int(a[Stage]);
    const Real outside = stage == Grade ? -c.grading * a[Dt] / 4 : 0;
    const Real contact = stage == Excavate ? -c.cover * a[Dt] / 8
                                           : (stage == Place ? c.concrete * a[Dt] / 16 : outside);
    f.z += contact * a[c.area + i] + outside * a[c.area + i + c.nodes];
    for (int v = 0; v < 8; ++v) {
        const int e = incident_cell(x, y, z, v, c);
        if (e < 0) continue;
        const Vec inv         = fetch3(a, c.geometry, c.cells, e);
        Vec       local_force = {0, 0, 0};
        for (int q = 0; q < 8; ++q) {
            const Tensor ds = fetch6(a, c.stress_change, c.points, 8 * e + q);
            local_force     = local_force + mul_sym(ds, gradient(v, q, inv));
        }
        f = f + a[c.geometry + 3 * c.cells + e] * local_force;
    }
    store3(a, slot_for(a, c.residual, c.balance), c.nodes, i, f);
}

FUNC int voigt(int i, int j) { return i == j ? i : 6 - i - j; }

// Assemble the 27-neighbour block stencil directly. One thread owns
// an entire node pair, so shared nodes need no floating point atomics.
KERNEL(assemble)
{
    INDEX;
    if (a[Action] != Assemble) return;
    const int n = c.nx, node = i % c.nodes, slot = i / c.nodes;
    const int x = node % n, y = (node / n) % n, z = node / (n * n);
    const int dx = slot % 3 - 1, dy = (slot / 3) % 3 - 1, dz = slot / 9 - 1;
    Real      k[9] = {};
    for (int v = 0; v < 8; ++v) {
        const int vx = (v & 1) + dx, vy = ((v >> 1) & 1) + dy, vz = (v >> 2) + dz;
        if (vx < 0 || vx > 1 || vy < 0 || vy > 1 || vz < 0 || vz > 1) continue;
        const int e = incident_cell(x, y, z, v, c);
        if (e < 0) continue;
        const Vec  inv = fetch3(a, c.geometry, c.cells, e);
        const Real w   = a[c.geometry + 3 * c.cells + e];
        for (int q = 0; q < 8; ++q) {
            const Vec left  = w * gradient(v, q, inv);
            const Vec right = gradient(vx + 2 * vy + 4 * vz, q, inv);
            const int g     = tangent_index(c, e, q);
            for (int col = 0; col < 3; ++col) {
                const Tensor m0  = fetch6(a, c.tangent + 6 * voigt(0, col) * c.points, c.points, g);
                const Tensor m1  = fetch6(a, c.tangent + 6 * voigt(1, col) * c.points, c.points, g);
                const Tensor m2  = fetch6(a, c.tangent + 6 * voigt(2, col) * c.points, c.points, g);
                const Tensor t   = {right.x * m0.d + right.y * m1.d + right.z * m2.d,
                                    right.x * m0.o + right.y * m1.o + right.z * m2.o};
                const Vec    val = mul_sym(t, left);
                k[col * 3] += val.x;
                k[col * 3 + 1] += val.y;
                k[col * 3 + 2] += val.z;
            }
        }
    }
    for (int j = 0; j < 9; ++j)
        a[c.stiffness + (9 * slot + j) * c.nodes + node] = k[j];
}

KERNEL(prepare_solve)
{
    INDEX;
    if (a[Action] != Assemble) return;
    const int  n = c.nodes, k = i / n, node = i % n;
    const Real diag  = a[c.stiffness + (9 * 13 + 4 * k) * n + node];
    const Real scale = fixed_dof(node, k, c, a[Stage] == Load) ? 0 : 1 / sqrt(fabs(diag));
    a[c.scale + i]   = scale;
    const Real b     = a[slot_for(a, c.residual, c.balance) + i] * scale;
    a[c.x + i]       = 0;
    a[c.r + i]       = b;
    a[c.shadow + i]  = b;
    a[c.p + i]       = b;
}

FUNC Vec matvec(BUFFER const Real* a, PARAM Layout& c, int i, int input)
{
    const int n = c.nx, N = c.nodes;
    Vec       y = {0, 0, 0};
    for (int slot = 0; slot < 27; ++slot) {
        const int j = i + slot % 3 - 1 + n * ((slot / 3) % 3 - 1) + n * n * (slot / 9 - 1);
        if (j < 0 || j >= N) continue;
        for (int k = 0; k < 3; ++k) {
            const Real val = a[input + j + k * N] * a[c.scale + j + k * N];
            y              = y + val * fetch3(a, c.stiffness + (9 * slot + 3 * k) * N, N, i);
        }
    }
    const Vec scale = fetch3(a, c.scale, N, i);
    return {scale.x * y.x, scale.y * y.y, scale.z * y.z};
}

// BiCGStab with symmetric diagonal scaling. Dot products and scalar
// recurrences stay in the same device buffer as the Krylov vectors.
#if defined(__METAL_VERSION__) || (defined(__CUDACC__) && defined(WARP_DOTS))
#define GPU_DOTS
#ifdef __METAL_VERSION__
#define SIMDGROUP lane, lanes
#define SHARED_PTR threadgroup

FUNC Vec group_sum(Vec v, uint lane_index, uint active)
{
    const float3 result = simd_sum(float3(v.x, v.y, v.z));
    return {result.x, result.y, result.z};
}
#else
#define SIMDGROUP (threadIdx.x % 32), 32u
#define SHARED_PTR

FUNC Vec group_sum(Vec v, uint lane_index, uint active)
{
    // Only the low active lanes exist in the last, potentially partial warp.
    const unsigned mask = 0xffffffffu >> (32 - active);
#pragma unroll
    for (int offset = 16; offset > 0; offset /= 2) {
        Vec other = {__shfl_down_sync(mask, v.x, offset), __shfl_down_sync(mask, v.y, offset),
                     __shfl_down_sync(mask, v.z, offset)};
        if (lane_index + offset < active) v = v + other;
    }
    return v;
}
#endif

// Form partial dot products while a matrix product or residual is still
// in registers. The invalid-point flags are read at equilibrium and are
// overwritten at the next material update. Reuse them between those steps.
FUNC void store_partial(BUFFER Real* a, PARAM Layout& c, uint i, uint lane_index, uint width, uint rows, Vec terms)
{
    const uint remaining = rows - (i - lane_index);
    const Vec  sums      = group_sum(terms, lane_index, remaining < width ? remaining : width);
    if (lane_index == 0) {
        const int offset = c.invalid + 3 * (i / width);
        a[offset]        = sums.x;
        a[offset + 1]    = sums.y;
        a[offset + 2]    = sums.z;
    }
}
#endif

KERNEL(product_p)
{
    INDEX;
    if (a[LinearStatus] != 0) return;
    const Vec v = matvec(a, c, i, c.p);
    store3(a, c.v, c.nodes, i, v);
#ifdef GPU_DOTS
    const Vec shadow = fetch3(a, c.shadow, c.nodes, i);
    store_partial(a, c, i, SIMDGROUP, c.nodes, {inner(shadow, v), 0, 0});
#endif
}

KERNEL(product_s)
{
    INDEX;
    if (a[LinearStatus] != 0) return;
    const Vec t = matvec(a, c, i, c.s);
    store3(a, c.t, c.nodes, i, t);
#ifdef GPU_DOTS
    const Vec s = fetch3(a, c.s, c.nodes, i);
    store_partial(a, c, i, SIMDGROUP, c.nodes, {inner(s, t), inner(t, t), inner(s, s)});
#endif
}

KERNEL(make_s)
{
    INDEX;
    if (a[LinearStatus] == 0) a[c.s + i] = a[c.r + i] - a[Alpha] * a[c.v + i];
}

KERNEL(update_x)
{
    INDEX;
    if (a[LinearStatus] != 0) return;
    a[c.x + i] += a[Alpha] * a[c.p + i] + a[Omega] * a[c.s + i];
    const Real r = a[c.s + i] - a[Omega] * a[c.t + i];
    a[c.r + i]   = r;
#ifdef GPU_DOTS
    store_partial(a, c, i, SIMDGROUP, 3 * c.nodes, {a[c.shadow + i] * r, r * r, 0});
#endif
}

KERNEL(update_p)
{
    INDEX;
    if (a[LinearStatus] == 0)
        a[c.p + i] = a[c.r + i] + a[Beta] * (a[c.p + i] - a[Omega] * a[c.v + i]);
}

FUNC Vec contribution(BUFFER const Real* a, PARAM Layout& c, int mode, int j)
{
    if (mode == Equilibrium) {
        const Real value = a[slot_for(a, c.residual, c.balance) + j];
        const int  k = j / c.nodes, node = j % c.nodes;
        if (!fixed_dof(node, k, c, a[Stage] == Load)) return {value * value, 0, 0};
        if (k != 2) return {0, 0, 0};
        return node < c.nx * c.nx ? Vec{0, -value, 0} : Vec{0, 0, value};
    }
    const Real r = a[c.r + j];
    if (mode == InitialNorm) return {r * r, 0, 0};
    if (mode == Projection) return {a[c.shadow + j] * a[c.v + j], 0, 0};
    if (mode == MinimalResidual) {
        const Real s = a[c.s + j], t = a[c.t + j];
        return {s * t, t * t, s * s};
    }
    return {a[c.shadow + j] * r, r * r, 0};
}

FUNC void finish_reduction(BUFFER Real* a, PARAM Layout& c, int mode, Vec totals, int failure)
{
    if (mode == Equilibrium) equilibrium_decision(a, c, totals, failure);
    else linear_decision(a, c, mode, totals);
}

FUNC bool disabled(BUFFER const Real* a, int mode)
{
    if (mode == Equilibrium) return a[Action] > Correct;
    if (mode == InitialNorm) return a[Action] != Assemble;
    return a[LinearStatus] != 0;
}

// Exactly one group performs each global reduction. The CPU implementation
// uses a single serial reduction and parallelizes element and vector work.
#define WIDTH 256
#if defined(__METAL_VERSION__) || defined(__CUDACC__)
#define REDUCE_BODY(mode)                                       \
    if (disabled(a, mode)) return;                              \
    GROUP Vec scratch[WIDTH];                                   \
    GROUP int errors[WIDTH];                                    \
    Vec       sum    = {0, 0, 0};                               \
    int       failed = 0;                                       \
    for (int j = i; j < 3 * c.nodes; j += WIDTH)                \
        sum = sum + contribution(a, c, mode, j);                \
    if (mode == Equilibrium)                                    \
        for (int g = i; g < c.points; g += WIDTH)               \
            if (a[c.invalid + g] != 0) failed = g + 1;          \
    scratch[i] = sum;                                           \
    errors[i]  = failed;                                        \
    SYNC;                                                       \
    for (int span = WIDTH / 2; span > 0; span /= 2) {           \
        if (int(i) < span) {                                    \
            scratch[i] = scratch[i] + scratch[i + span];        \
            if (errors[i + span]) errors[i] = errors[i + span]; \
        }                                                       \
        SYNC;                                                   \
    }                                                           \
    if (i == 0) finish_reduction(a, c, mode, scratch[0], errors[0])
#else
#define REDUCE_BODY(mode)                              \
    if (disabled(a, mode)) return;                     \
    Vec sum    = {0, 0, 0};                            \
    int failed = 0;                                    \
    for (int j = 0; j < 3 * c.nodes; ++j)              \
        sum = sum + contribution(a, c, mode, j);       \
    if (mode == Equilibrium)                           \
        for (int g = 0; g < c.points; ++g)             \
            if (a[c.invalid + g] != 0) failed = g + 1; \
    finish_reduction(a, c, mode, sum, failed)
#endif
KERNEL(equilibrium)
{
    INDEX;
    REDUCE_BODY(Equilibrium);
}

KERNEL(initial_norm)
{
    INDEX;
    REDUCE_BODY(InitialNorm);
}

#ifdef GPU_DOTS
// One threadgroup reduces the small array left by the preceding dispatch.
FUNC void reduce_partial(BUFFER Real* a, PARAM Layout& c, uint i, uint lane_index, uint width, int mode, SHARED_PTR Vec* scratch)
{
    if (a[LinearStatus] != 0) return;
    const uint rows   = mode == Direction ? 3 * c.nodes : c.nodes;
    const uint groups = (rows + width - 1) / width;
    Vec        sum    = {0, 0, 0};
    for (uint j = i; j < groups; j += WIDTH) {
        const int offset = c.invalid + 3 * j;
        sum              = sum + Vec{a[offset], a[offset + 1], a[offset + 2]};
    }
    const Vec partial = group_sum(sum, lane_index, width);
    if (lane_index == 0) scratch[i / width] = partial;
    SYNC;
    if (i < width) {
        Vec value = {0, 0, 0};
        if (i < WIDTH / width) value = scratch[i];
        const Vec total = group_sum(value, lane_index, width);
        if (i == 0) linear_decision(a, c, mode, total);
    }
}

#define DOT_BODY(mode)              \
    GROUP Vec partials[WIDTH / 16]; \
    reduce_partial(a, c, i, SIMDGROUP, mode, partials)
#else
#define DOT_BODY(mode) REDUCE_BODY(mode)
#endif

KERNEL(projection)
{
    INDEX;
    DOT_BODY(Projection);
}

KERNEL(minimal_residual)
{
    INDEX;
    DOT_BODY(MinimalResidual);
}

KERNEL(direction)
{
    INDEX;
    DOT_BODY(Direction);
}
