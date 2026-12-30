// OpenMP counterpart of direct.comp. It consumes the same dissection, CSR
// scatter indices and frontal matrices as the Vulkan path. Each thread takes
// whole subtrees first. The fronts above them follow level by level. When a
// level has fewer fronts than threads, a crew shares the tiles of each front,
// so the elimination does not narrow to one core at the top.
#pragma once
#include "cpu_dense.h"
#include "cpu_team.h"
#include "dissection.h"
#include <memory>

namespace Resident::Cpu
{
// The threads that work on one front, or a single thread.
struct Crew {
    Team* team = nullptr;
    int   id   = 0;

    template <class F>
    void Once(F func) const
    {
        if (team) team->Meet(id, func);
        else func();
    }

    template <class F>
    void Each(int count, F func) const
    {
        if (team) {
            team->Share(id, count, 1, func);
            team->Meet(id);
        } else {
            for (int i = 0; i < count; ++i)
                func(i);
        }
    }

    template <class F>
    void Tiles(int first, int last, F func) const
    {
        Each((last - first + TILE - 1) / TILE, [=](int i) {
            func(first + i * TILE, std::min(last, first + (i + 1) * TILE));
        });
    }
};

static int Number(int offset) { return (offset - m.fronts) / F_SIZE; }

class Direct
{
    static constexpr double TEAM_SCALE = 25; // measured on Apple M4 Max and EPYC Turin
    static constexpr int    WIDE_FRONT = 3 * TILE;

    const Dissection&    mrPlan;
    std::unique_ptr<R[]> factors; // first touched by the thread that assembles each front
    std::vector<int>     mStarts, mEntries, mRows;
    std::vector<double>  mWork;     // factorization work of each subtree
    std::vector<int>     mSubtrees; // largest first
    struct Level {
        std::vector<int>                   fronts; // largest first
        std::vector<std::unique_ptr<Team>> crews;  // one per front, or empty
    };
    std::vector<Level>    mLevels; // fronts above the subtrees, bottom up
    std::unique_ptr<Team> mTeam;
    std::atomic<int>      mNext{0};
    std::vector<char>     mRegular; // for each front, whether its pivots were usable

    static bool Pivot(R* a, int w)
    {
        alignas(64) R panel[BLOCK][2 * BLOCK]{};
        for (int i = 0; i < BLOCK; ++i) {
            std::copy_n(a + i * w, BLOCK, panel[i]);
            panel[i][BLOCK + i] = 1;
        }
        int pivot[BLOCK];
        std::fill_n(pivot, BLOCK, -1);
        for (int j = 0; j < BLOCK; ++j) {
            int best = -1;
            for (int i = 0; i < BLOCK; ++i)
                if (pivot[i] < 0 && (best < 0 || abs(panel[i][j]) > abs(panel[best][j]))) best = i;
            const R d = panel[best][j];
            if (d == 0 || !finite_number(d)) return false;
            pivot[best] = j;
            for (R& x : panel[best])
                x /= d;
            for (int i = 0; i < BLOCK; ++i) {
                if (i == best) continue;
                const R x = panel[i][j];
                for (int k = 0; k < 2 * BLOCK; ++k)
                    panel[i][k] -= x * panel[best][k];
            }
        }
        for (int i = 0; i < BLOCK; ++i)
            std::copy_n(panel[i] + BLOCK, BLOCK, a + pivot[i] * w);
        return true;
    }

    void Assemble(int offset, Crew crew)
    {
        const int* node = ids + offset;
        const int  w = node[1], k = node[2], number = Number(offset);
        R*         a = factors.get() + node[0];
        crew.Tiles(0, w, [=](int i, int end) { std::fill_n(a + size_t(i) * w, size_t(end - i) * w, R(0)); });
        crew.Once([&] {
            for (int j = mStarts[number]; j < mStarts[number + 1]; ++j) {
                const int pos = mEntries[j];
                factors[ids[m.scatter + pos]] =
                    v[m.scale + mRows[j]] * v[m.matrix + pos] * v[m.scale + ids[m.cols + pos]];
            }
            for (int j = node[5]; j < k; ++j)
                a[j * (w + 1)] = 1;
        });
        // Interface equations mostly keep their order, so add whole runs.
        struct Run {
            int to, from, count;
        };
        std::vector<Run> runs[2];
        for (int c = 0; c < 2; ++c) {
            if (node[6 + 2 * c] < 0) continue;
            const int* map = ids + node[7 + 2 * c];
            for (int i = 0; i < w; ++i) {
                if (map[i] < 0) continue;
                if (!runs[c].empty() && runs[c].back().to + runs[c].back().count == i &&
                    runs[c].back().from + runs[c].back().count == map[i])
                    ++runs[c].back().count;
                else runs[c].push_back({i, map[i], 1});
            }
        }
        crew.Tiles(0, w, [&](int first, int end) {
            for (int c = 0; c < 2; ++c) {
                if (runs[c].empty()) continue;
                const int* sub = ids + node[6 + 2 * c];
                const int* map = ids + node[7 + 2 * c];
                const R*   b   = factors.get() + sub[0];
                for (int i = first; i < end; ++i) {
                    if (map[i] < 0) continue;
                    R*       out = a + size_t(i) * w;
                    const R* in  = b + size_t(map[i]) * sub[1];
                    for (const Run& cols : runs[c])
                        for (int j = 0; j < cols.count; ++j)
                            out[cols.to + j] += in[cols.from + j];
                }
            }
        });
    }

    void Factor(int offset, Crew crew)
    {
        Assemble(offset, crew);
        const int* node = ids + offset;
        const int  w = node[1], k = node[2];
        R*         a  = factors.get() + node[0];
        const auto at = [=](int i, int j) { return a + size_t(i) * w + j; };
        for (int first = 0; first < k; first += PANEL) {
            const int last = std::min(first + PANEL, k);
            // Eliminate within the panel columns, then apply all its pivots
            // to the remaining columns while they are in cache.
            for (int p = first; p < last; p += BLOCK) {
                const int next    = p + BLOCK;
                char&     regular = mRegular[Number(offset)];
                crew.Once([&] {
                    regular = Pivot(at(p, p), w);
                    if (regular && next < last) apply_inverse(at(p, p), at(p, next), last - next, w);
                });
                if (!regular) {
                    atomicOr(ids[LINEAR_ERROR], 1);
                    return;
                }
                if (next == last) break;
                crew.Tiles(next, w, [=](int i, int end) {
                    subtract_product(end - i, last - next, BLOCK, at(i, p), at(p, next), at(i, next), w);
                });
            }
            if (last == w) break;
            crew.Tiles(last, w, [=](int j, int end) {
                for (int p = first; p < last; p += BLOCK) {
                    const int next = p + BLOCK;
                    apply_inverse(at(p, p), at(p, j), end - j, w);
                    if (next < last)
                        subtract_product(last - next, end - j, BLOCK, at(next, p), at(p, j), at(next, j), w);
                }
            });
            const int tiles = (w - last + TILE - 1) / TILE;
            crew.Each(tiles * tiles, [=](int tile) {
                const int i = last + tile / tiles * TILE, j = last + tile % tiles * TILE;
                subtract_product(std::min(TILE, w - i), std::min(TILE, w - j), last - first,
                                 at(i, first), at(first, j), at(i, j), w);
            });
        }
    }

    // Subtract a(i, 0..count) * x from b[i] in ascending column order. Eight
    // rows advance together because each row is a chain of dependent sums.
    static void Reduce(const R* a, int w, const R* x, int count, R* b, int rows)
    {
        int i = 0;
        for (; i + 8 <= rows; i += 8) {
            R        sum[8];
            const R* row[8];
            for (int r = 0; r < 8; ++r) {
                sum[r] = b[i + r];
                row[r] = a + size_t(i + r) * w;
            }
            for (int j = 0; j < count; ++j)
                for (int r = 0; r < 8; ++r)
                    sum[r] -= row[r][j] * x[j];
            std::copy_n(sum, 8, b + i);
        }
        for (; i < rows; ++i)
            for (int j = 0; j < count; ++j)
                b[i] -= a[size_t(i) * w + j] * x[j];
    }

    void Forward(int offset, Crew crew)
    {
        const int* node = ids + offset;
        const int  w = node[1], k = node[2];
        const int* eq = ids + node[3];
        const R*   a  = factors.get() + node[0];
        R*         b  = v + node[4];
        crew.Once([=] {
            for (int i = 0; i < w; ++i) {
                b[i] = i < k && eq[i] >= 0 ? v[m.temp + eq[i]] : 0;
                for (int child : {6, 8}) {
                    if (node[child] < 0) continue;
                    const int row = ids[node[child + 1] + i];
                    if (row >= 0) b[i] += v[ids[node[child] + 4] + row];
                }
            }
            // Read each factor row once, contiguously.
            for (int p = 0; p < k; p += BLOCK) {
                Reduce(a + size_t(p) * w, w, b, p, b + p, BLOCK);
                R tile[BLOCK]{};
                for (int i = 0; i < BLOCK; ++i)
                    for (int j = 0; j < BLOCK; ++j)
                        tile[i] += a[size_t(p + i) * w + p + j] * b[p + j];
                std::copy_n(tile, BLOCK, b + p);
            }
        });
        crew.Tiles(k, w, [=](int i, int end) {
            Reduce(a + size_t(i) * w, w, b, k, b + i, end - i);
        });
    }

    void Back(int offset, Crew = {})
    {
        const int* node = ids + offset;
        const int  w = node[1], k = node[2];
        const int* eq = ids + node[3];
        const R*   a  = factors.get() + node[0];
        R*         b  = v + node[4];
        for (int i = k; i < w; ++i)
            b[i] = eq[i] >= 0 ? v[m.solution + eq[i]] : 0;
        for (int p = k - BLOCK; p >= 0; p -= BLOCK) {
            for (int i = p; i < p + BLOCK; ++i) {
                R sums[8]{};
                for (int j = p + BLOCK; j < w; j += 8)
                    for (int lane = 0; lane < 8; ++lane)
                        sums[lane] += a[size_t(i) * w + j + lane] * b[j + lane];
                for (const R x : sums)
                    b[i] -= x;
                if (eq[i] >= 0) v[m.solution + eq[i]] = b[i];
            }
        }
    }

    template <void (Direct::*Visit)(int, Crew)>
    void Up(int offset)
    {
        for (int child : {6, 8})
            if (ids[offset + child] >= 0) Up<Visit>(ids[offset + child]);
        (this->*Visit)(offset, {});
    }

    void Down(int offset)
    {
        Back(offset);
        for (int child : {6, 8})
            if (ids[offset + child] >= 0) Down(ids[offset + child]);
    }

    // Hand out the items of a list in order.
    template <class F>
    void Take(int id, const std::vector<int>& list, F func)
    {
        for (int i; (i = mNext.fetch_add(1, std::memory_order_relaxed)) < int(list.size());)
            func(list[i]);
        mTeam->Meet(id, [this] { mNext = 0; });
    }

    template <void (Direct::*Visit)(int, Crew)>
    void Ascend(int id)
    {
        Take(id, mSubtrees, [this](int front) { Up<Visit>(front); });
        for (const auto& [fronts, crews] : mLevels) {
            if (crews.empty()) {
                Take(id, fronts, [this](int front) { (this->*Visit)(front, {}); });
                continue;
            }
            int crew = 0, first = 0;
            while (id >= first + crews[crew]->size)
                first += crews[crew++]->size;
            (this->*Visit)(fronts[crew], {crews[crew].get(), id - first});
            mTeam->Meet(id);
        }
    }

    void Descend(int id)
    {
        for (auto level = mLevels.rbegin(); level != mLevels.rend(); ++level)
            Take(id, level->fronts, [this](int front) { Back(front); });
        Take(id, mSubtrees, [this](int front) { Down(front); });
    }

    void Measure(int offset)
    {
        const int* node = ids + offset;
        double     work = double(node[2]) * node[1] * node[1];
        for (int child : {6, 8})
            if (node[child] >= 0) {
                Measure(node[child]);
                work += mWork[Number(node[child])];
            }
        mWork[Number(offset)] = work;
    }

    // Split the tree until no subtree holds more than a small share of the
    // work. Return the level of the front above the subtrees.
    int Divide(int offset, double limit)
    {
        if (mWork[Number(offset)] <= limit || (ids[offset + 6] < 0 && ids[offset + 8] < 0)) {
            mSubtrees.push_back(offset);
            return 0;
        }
        int level = 0;
        for (int child : {6, 8})
            if (ids[offset + child] >= 0) level = std::max(level, Divide(ids[offset + child], limit));
        if (int(mLevels.size()) <= level) mLevels.resize(level + 1);
        mLevels[level].fronts.push_back(offset);
        return level + 1;
    }

    int Root() const { return m.fronts + F_SIZE * mrPlan.Levels().front().first; }

public:
    Direct(const Dissection& plan, size_t entries) : mrPlan(plan), factors(new R[entries])
    {
        // Group matrix entries by front, so each one is filled just before
        // it is eliminated.
        const auto&                      last  = plan.Levels().back();
        const int                        count = last.first + last.count;
        std::vector<std::pair<int, int>> address(count);
        for (int i = 0; i < count; ++i)
            address[i] = {ids[m.fronts + F_SIZE * i], i};
        std::sort(address.begin(), address.end());
        std::vector<int> owner(m.nnz);
        mStarts.assign(count + 1, 0);
        for (int j = 0; j < m.nnz; ++j) {
            const auto next = std::upper_bound(address.begin(), address.end(),
                                               std::pair(ids[m.scatter + j], count));
            owner[j] = std::prev(next)->second;
            ++mStarts[owner[j] + 1];
        }
        std::partial_sum(mStarts.begin(), mStarts.end(), mStarts.begin());
        auto next = mStarts;
        mEntries.resize(m.nnz);
        mRows.resize(m.nnz);
        for (int i = 0; i < m.n; ++i)
            for (int j = ids[m.rows + i]; j < ids[m.rows + i + 1]; ++j) {
                const int to = next[owner[j]]++;
                mEntries[to] = j;
                mRows[to]    = i;
            }
        mWork.resize(count);
        mRegular.resize(count);
        Measure(Root());
        // Small systems lose more to waiting for a wide team than they gain.
        const double total = mWork[Number(Root())];
        const double wide  = std::cbrt(total) / TEAM_SCALE;
        mTeam = std::make_unique<Team>(int(std::clamp(wide, 1., double(fast_threads()))));
        Divide(Root(), mTeam->size > 1 ? total / (4 * mTeam->size) : total);
        const auto work   = [](int x) { return double(ids[x + 2]) * ids[x + 1] * ids[x + 1]; };
        const auto larger = [](auto size) {
            return [size](int x, int y) { return std::pair(-size(x), x) < std::pair(-size(y), y); };
        };
        std::sort(mSubtrees.begin(), mSubtrees.end(), larger([this](int x) { return mWork[Number(x)]; }));
        for (auto& [fronts, crews] : mLevels) {
            std::sort(fronts.begin(), fronts.end(), larger(work));
            const int count = int(fronts.size());
            if (count >= mTeam->size || ids[fronts.front() + 1] < WIDE_FRONT) continue;
            // The first crews get any remaining threads.
            for (int i = 0; i < count; ++i)
                crews.push_back(std::make_unique<Team>(mTeam->size / count + (i < mTeam->size % count)));
        }
    }

    template <class F>
    void Rows(int id, F func)
    {
        mTeam->Share(id, m.n, 1024, func);
        mTeam->Meet(id);
    }

    void Solve(int refinements)
    {
        mTeam->Run([=, this](int id) {
            Rows(id, [](int i) {
                R d = 0;
                for (int j = ids[m.rows + i]; j < ids[m.rows + i + 1]; ++j)
                    if (ids[m.cols + j] == i) d = abs(v[m.matrix + j]);
                v[m.scale + i]     = d > 0 ? R(1) / sqrt(d) : R(1);
                v[m.direction + i] = 0;
            });
            Ascend<&Direct::Factor>(id);
            for (int pass = 0; pass <= refinements; ++pass) {
                Rows(id, [=](int i) {
                    R sum = v[m.rhs + i], rest = 0;
                    if (pass) {
                        for (int j = ids[m.rows + i]; j < ids[m.rows + i + 1]; ++j) {
                            const R coef = v[m.matrix + j], x = v[m.direction + ids[m.cols + j]];
                            const R term = -coef * x, t = sum + term, z = t - sum;
                            rest += (sum - (t - z)) + (term - z) + std::fma(-coef, x, -term);
                            sum = t;
                        }
                    }
                    v[m.temp + i] = (sum + rest) * v[m.scale + i];
                });
                Ascend<&Direct::Forward>(id);
                Descend(id);
                Rows(id, [](int i) {
                    const R dx = v[m.solution + i] * v[m.scale + i];
                    v[m.direction + i] += dx;
                    if (!finite_number(dx)) atomicOr(ids[LINEAR_ERROR], 2);
                });
            }
        });
    }
};
} // namespace Resident::Cpu
