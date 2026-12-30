// Portable dense kernels for the frontal matrices. The compiler maps the
// fixed-width vectors to NEON, AVX or AVX-512, so there is no BLAS dependency
// and no architecture-specific code. Apple cores share a matrix unit that only
// Accelerate can reach, so larger products go there on macOS. Tile sizes never
// depend on the number of threads, which keeps results identical for every team.
#pragma once
#include "cpu_kernels.h"
#if defined(__APPLE__) && defined(__clang__)
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#endif

namespace Resident::Cpu
{
#if defined(__AVX512F__)
constexpr int VECTOR_BYTES = 64;
#elif defined(__AVX__)
constexpr int VECTOR_BYTES = 32;
#else
constexpr int VECTOR_BYTES = 16;
#endif
constexpr int LANES  = VECTOR_BYTES / int(sizeof(R));
constexpr int STRIP  = 4 * LANES;    // columns held in registers
constexpr int PANEL  = 8 * BLOCK;    // pivots eliminated per trailing update
constexpr int TILE   = 128;          // rows and columns of one update task
constexpr size_t MATRIX_UNIT_WORK = 48 * 48 * BLOCK;
static_assert(TILE % STRIP == 0 && PANEL <= TILE);

typedef R Vector __attribute__((vector_size(VECTOR_BYTES)));

inline R fused(R a, R b, R c)
{
#if defined(__FMA__) || defined(__aarch64__) || defined(__FP_FAST_FMA)
    return std::fma(a, b, c);
#else
    return a * b + c;
#endif
}

inline Vector load(const R* p)
{
    Vector x;
    std::memcpy(&x, p, sizeof(x));
    return x;
}

inline void add_product(Vector& c, R a, const Vector& b)
{
    for (int l = 0; l < LANES; ++l)
        c[l] = fused(a, b[l], c[l]);
}

// c -= a * b for ROWS rows and one packed strip. Entries of a are visited in
// ascending pivot order, whatever the tiling.
template <int ROWS>
void strip_update(int depth, const R* a, const R* packed, R* c, int w, int cols)
{
    Vector sum[ROWS][4];
    R      edge[ROWS][STRIP];
    const bool full = cols == STRIP;
    for (int i = 0; i < ROWS; ++i) {
        const R* row = c + i * w;
        if (!full) {
            std::fill_n(edge[i], STRIP, R(0));
            std::copy_n(row, cols, edge[i]);
            row = edge[i];
        }
        for (int s = 0; s < 4; ++s)
            sum[i][s] = load(row + s * LANES);
    }
    for (int k = 0; k < depth; ++k) {
        const Vector b[4] = {load(packed + k * STRIP), load(packed + k * STRIP + LANES),
                             load(packed + k * STRIP + 2 * LANES), load(packed + k * STRIP + 3 * LANES)};
        // Without the hint GCC keeps the sums in memory.
#pragma GCC unroll 4
        for (int i = 0; i < ROWS; ++i)
#pragma GCC unroll 4
            for (int s = 0; s < 4; ++s)
                add_product(sum[i][s], -a[i * w + k], b[s]);
    }
    for (int i = 0; i < ROWS; ++i) {
        R* row = full ? c + i * w : edge[i];
        std::memcpy(row, sum[i], sizeof(sum[i]));
        if (!full) std::copy_n(edge[i], cols, c + i * w);
    }
}

// c(rows, cols) -= a(rows, depth) * b(depth, cols), all stored with stride w.
inline void subtract_product(int rows, int cols, int depth, const R* a, const R* b, R* c, int w)
{
#if defined(__APPLE__) && defined(__clang__)
    if (size_t(rows) * cols * depth >= MATRIX_UNIT_WORK) {
#ifdef FP64
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, rows, cols, depth, -1, a, w, b, w, 1, c, w);
#else
        cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, rows, cols, depth, -1, a, w, b, w, 1, c, w);
#endif
        return;
    }
#endif
    alignas(64) R packed[PANEL * STRIP];
    for (int j = 0; j < cols; j += STRIP) {
        const int width = std::min(STRIP, cols - j);
        for (int k = 0; k < depth; ++k) {
            R* out = packed + k * STRIP;
            std::copy_n(b + k * w + j, width, out);
            std::fill(out + width, out + STRIP, R(0));
        }
        int i = 0;
        for (; i + 4 <= rows; i += 4)
            strip_update<4>(depth, a + i * w, packed, c + i * w + j, w, width);
        for (; i < rows; ++i)
            strip_update<1>(depth, a + i * w, packed, c + i * w + j, w, width);
    }
}

// b = inverse * b for one pivot block.
inline void apply_inverse(const R* inverse, R* b, int cols, int w)
{
    alignas(64) R out[BLOCK][TILE];
    for (int j = 0; j < cols; j += TILE) {
        const int width = std::min(TILE, cols - j);
        for (int i = 0; i < BLOCK; ++i) {
            std::fill_n(out[i], width, R(0));
            for (int k = 0; k < BLOCK; ++k) {
                const R  x   = inverse[i * w + k];
                const R* row = b + k * w + j;
                for (int c = 0; c < width; ++c)
                    out[i][c] = fused(x, row[c], out[i][c]);
            }
        }
        for (int i = 0; i < BLOCK; ++i)
            std::copy_n(out[i], width, b + i * w + j);
    }
}
} // namespace Resident::Cpu
