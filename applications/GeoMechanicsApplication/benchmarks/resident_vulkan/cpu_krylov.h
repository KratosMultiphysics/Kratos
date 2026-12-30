// OpenMP execution of the same row updates and two-level reduction tree as
// the GPU BiCGStab path. Each group writes exactly one triple of partials.
#pragma once
#include "cpu_kernels.h"
#include "cpu_team.h"
#include <vector>

namespace Resident::Cpu
{
inline R3 sum_group(R3* pValues)
{
    for (int width = 64; width; width /= 2)
        for (int j = 0; j < width; ++j)
            pValues[j] += pValues[j + width];
    return pValues[0];
}

// Number of consecutive rows, up to three, that have the same columns. The
// displacement components of a node share one pattern, so reading its column
// indices once removes a large part of the memory traffic.
inline std::vector<unsigned char> shared_rows;

inline void find_shared_rows()
{
    shared_rows.assign(m.n, 1);
    const int* rows = ids + m.rows;
    const int* cols = ids + m.cols;
#pragma omp parallel for schedule(static)
    for (int g = 0; g < groups(m.n); ++g)
        for (int i = g * 128; i < std::min(m.n, g * 128 + 128);) {
            const int count = rows[i + 1] - rows[i];
            int       run   = 1;
            while (run < 3 && i + run < std::min(m.n, g * 128 + 128) &&
                   rows[i + run + 1] - rows[i + run] == count &&
                   std::equal(cols + rows[i], cols + rows[i] + count, cols + rows[i + run]))
                ++run;
            shared_rows[i] = run;
            i += run;
        }
}

// Rows of one node, each summed in CSR order exactly as spmv_row does. A row
// is one chain of dependent additions, so advancing several together keeps
// the core busy.
template <int ROWS>
void spmv_rows(int i, R* y)
{
    const int  first = ids[m.rows + i], count = ids[m.rows + i + 1] - first;
    const int* cols = ids + m.cols + first;
    const R*   a    = v + m.matrix + first;
    const R*   x    = v + project_k::at(project_k::SCALED, 0);
    R          sum[ROWS]{};
    for (int j = 0; j < count; ++j) {
        const R value = x[cols[j]];
        for (int r = 0; r < ROWS; ++r)
            sum[r] += a[r * count + j] * value;
    }
    for (int r = 0; r < ROWS; ++r)
        y[r] = sum[r] * v[m.scale + i + r];
}

inline void spmv_group(int first, int count, R* y)
{
    for (int i = 0; i < count;) {
        const int run = shared_rows[first + i];
        if (run == 3) spmv_rows<3>(first + i, y + i);
        else if (run == 2) spmv_rows<2>(first + i, y + i);
        else spmv_rows<1>(first + i, y + i);
        i += run;
    }
}

inline R3 project_row(int i, R y)
{
    v[project_k::at(project_k::PRODUCT, i)] = y;
    return R3(v[project_k::at(project_k::SHADOW, i)] * y, 0, 0);
}

inline R3 minimize_row(int i, R y)
{
    const R s = v[minimize_k::at(minimize_k::SECOND, i)];
    v[minimize_k::at(minimize_k::SECOND_PRODUCT, i)] = y;
    return R3(s * y, y * y, s * s);
}

inline void reduce_groups(int count, int mode)
{
    R3 sums[128];
    std::fill_n(sums, 128, R3(0));
    for (int k = 0; k < count; ++k)
        sums[k % 128] += load3(m.partials + 3 * k);
    reduce_k::coefficients(sum_group(sums), mode);
}

template <R3 (*Row)(int, R)>
void krylov_products(Team& team, int id, int mode)
{
    const int count = groups(m.n);
    team.Share(id, count, 4, [](int g) {
        const int first = g * 128, rows = std::min(128, m.n - first);
        R         y[128];
        R3        terms[128];
        spmv_group(first, rows, y);
        for (int j = 0; j < 128; ++j)
            terms[j] = j < rows ? Row(first + j, y[j]) : R3(0);
        store3(m.partials + 3 * g, sum_group(terms));
    });
    team.Meet(id, [=] { reduce_groups(count, mode); });
}

template <R3 (*Row)(int)>
void krylov_rows(Team& team, int id, int mode)
{
    const int count = groups(m.n);
    team.Share(id, count, 4, [](int g) {
        R3 terms[128];
        for (int j = 0; j < 128; ++j)
            terms[j] = Row(g * 128 + j);
        store3(m.partials + 3 * g, sum_group(terms));
    });
    team.Meet(id, [=] { reduce_groups(count, mode); });
}

inline void solve_krylov()
{
    if (shared_rows.empty()) find_shared_rows();
    // A thread without rows of its own would only lengthen each meeting.
    const int threads = std::min(fast_threads(), (groups(m.n) + 3) / 4);
    static Team team(threads);
    team.Run([&](int id) {
        krylov_rows<kinit::row_value>(team, id, 0);
        while (ids[PHASE] == KRYLOV) {
            krylov_products<project_row>(team, id, 1);
            if (ids[PHASE] != KRYLOV) break;
            team.Share(id, m.n, 1024, [](int i) { second_k::row_value(i); });
            team.Meet(id);
            krylov_products<minimize_row>(team, id, 2);
            if (ids[PHASE] != KRYLOV) break;
            krylov_rows<update_k::row_value>(team, id, 3);
            if (ids[PHASE] != KRYLOV) break;
            team.Share(id, m.n, 1024, [](int i) { search_k::row_value(i); });
            team.Meet(id);
        }
    });
}
} // namespace Resident::Cpu
