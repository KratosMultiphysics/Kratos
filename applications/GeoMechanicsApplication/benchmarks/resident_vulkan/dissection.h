// Geometric nested dissection followed by symbolic multifrontal assembly.
// Coordinates are only an ordering heuristic. CSR edges, including nonlocal
// supports, determine the separators and the exact fill pattern.
#pragma once
#include "matrix.h"

namespace Resident
{
class Dissection
{
    struct Front {
        Indices pivots, boundary;
        int     left = -1, right = -1, depth = 0;
        int     k = 0, width = 0, address = 0, vector = 0, number = 0;
    };

    struct Level {
        int first = 0, count = 0, k = 0, width = 0;
    };

    std::vector<Front> mTree;
    std::vector<Level> mLevels;
    Indices            mOwner, mLocal;
    System&            mrSystem;

    template <class F>
    void Neighbours(int i, F func) const
    {
        const auto& m = mrSystem.m;
        const auto& a = mrSystem.ids;
        for (int j = a[m.rows + i]; j < a[m.rows + i + 1]; ++j)
            func(a[m.cols + j], j);
    }

    int Split(Indices items, int depth)
    {
        Front node;
        node.depth         = depth;
        const auto& coords = mrSystem.location;
        // Select a short separator. Moving one endpoint of every edge that
        // skips the median plane into the separator decouples the subtrees.
        Indices left, right;
        double  best = double(items.size());
        if (items.size() > 32) {
            std::vector<double> values(items.size());
            for (int d = 0; d < 3; ++d) {
                for (size_t i = 0; i < items.size(); ++i)
                    values[i] = coords[items[i]][d];
                auto mid = values.begin() + values.size() / 2;
                std::nth_element(values.begin(), mid, values.end());
                const double cut = *mid;
                Indices      lo, hi, p;
                for (int i : items) {
                    if (coords[i][d] > cut) hi.push_back(i);
                    else if (coords[i][d] == cut) p.push_back(i);
                    else {
                        bool cross = false;
                        Neighbours(
                            i, [&](int j, int) { cross |= coords[j][d] > cut && mOwner[j] == -1; });
                        (cross ? p : lo).push_back(i);
                    }
                }
                const double score = p.size() + .3 * std::abs(double(lo.size()) - double(hi.size()));
                if (!lo.empty() && !hi.empty() && score < best) {
                    left.swap(lo);
                    right.swap(hi);
                    node.pivots.swap(p);
                    best = score;
                }
            }
        }
        if (left.empty()) node.pivots = std::move(items);
        else {
            for (int i : node.pivots)
                mOwner[i] = -2;
            node.left  = Split(std::move(left), depth + 1);
            node.right = Split(std::move(right), depth + 1);
        }
        const int index = checked(mTree.size());
        for (int i : node.pivots)
            mOwner[i] = index;
        auto add = [&](int j) {
            if (mOwner[j] == -2) node.boundary.push_back(j);
        };
        for (int i : node.pivots)
            Neighbours(i, [&](int j, int) { add(j); });
        for (int child : {node.left, node.right})
            if (child >= 0)
                for (int j : mTree[child].boundary)
                    add(j);
        auto& b = node.boundary;
        std::sort(b.begin(), b.end());
        b.erase(std::unique(b.begin(), b.end()), b.end());
        node.k     = groups(checked(node.pivots.size()), BLOCK) * BLOCK;
        node.width = node.k + groups(checked(b.size()), BLOCK) * BLOCK;
        require(node.width <= FRONT_LIMIT,
                "Direct separator exceeds GPU workgroup storage. Try linear_solver=bicgstab");
        node.address     = checked(mrSystem.factors);
        mrSystem.factors = checked(mrSystem.factors + size_t(node.width) * node.width);
        if (checked(mLevels.size()) <= depth) mLevels.resize(depth + 1);
        auto& l = mLevels[depth];
        ++l.count;
        l.k     = std::max(l.k, node.k);
        l.width = std::max(l.width, node.width);
        mTree.push_back(std::move(node));
        return index;
    }

    void Pack()
    {
        auto& m     = mrSystem.m;
        auto& a     = mrSystem.ids;
        int   total = 0;
        for (auto& l : mLevels) {
            l.first = total;
            total += l.count;
            l.count = 0;
        }
        m.fronts   = mrSystem.Integers(size_t(total) * F_SIZE);
        m.scatter  = mrSystem.Integers(m.nnz);
        m.scale    = mrSystem.Reserve(m.n);
        m.solution = mrSystem.Reserve(m.n);
        m.temp     = mrSystem.Reserve(m.n);
        m.work     = checked(mrSystem.size);
        Indices lookup(m.n, -1);
        for (auto& node : mTree) {
            auto& level = mLevels[node.depth];
            node.number = level.first + level.count++;
            const int w = node.width;
            Indices   eq(w, -1);
            std::copy(node.pivots.begin(), node.pivots.end(), eq.begin());
            std::copy(node.boundary.begin(), node.boundary.end(), eq.begin() + node.k);
            node.vector = mrSystem.Reserve(w);
            for (int i = 0; i < w; ++i)
                if (eq[i] >= 0) lookup[eq[i]] = i;
            // Each original entry belongs to the deeper of its row and
            // column owners. Schur updates arrive independently from below.
            for (int i : node.pivots) {
                Neighbours(i, [&](int j, int pos) {
                    const auto& front = mTree[mOwner[j]];
                    if (front.depth == node.depth)
                        require(mOwner[i] == mOwner[j], "Edge crosses two subtrees");
                    if (front.depth <= node.depth) {
                        require(lookup[j] >= 0, "Missing sparse entry");
                        a[m.scatter + pos] = node.address + lookup[i] * w + lookup[j];
                    } else {
                        const auto at = std::lower_bound(front.boundary.begin(), front.boundary.end(), i);
                        require(at != front.boundary.end() && *at == i, "Asymmetric CSR pattern");
                        const int row      = front.k + int(at - front.boundary.begin());
                        a[m.scatter + pos] = front.address + row * front.width + mLocal[j];
                    }
                });
                mLocal[i] = lookup[i];
            }
            const int base = m.fronts + node.number * F_SIZE;
            a[base]        = node.address;
            a[base + 1]    = w;
            a[base + 2]    = node.k;
            const int grid = mrSystem.Append(eq);
            a[base + 3]    = grid;
            a[base + 4]    = node.vector;
            a[base + 5]    = checked(node.pivots.size());
            for (int j = 0; j < 2; ++j) {
                const int c         = j == 0 ? node.left : node.right;
                a[base + 6 + 2 * j] = -1;
                if (c < 0) continue;
                const auto& child = mTree[c];
                Indices     map(w, -1);
                for (int k = 0; k < checked(child.boundary.size()); ++k) {
                    const int p = lookup[child.boundary[k]];
                    require(p >= 0, "Missing interface equation");
                    map[p] = k + child.k;
                }
                const int where     = mrSystem.Append(map);
                a[base + 6 + 2 * j] = m.fronts + child.number * F_SIZE;
                a[base + 7 + 2 * j] = where;
            }
            for (int i : eq)
                if (i >= 0) lookup[i] = -1;
        }
    }

public:
    explicit Dissection(System& system)
        : mOwner(system.m.n, -1), mLocal(system.m.n, -1), mrSystem(system)
    {
        Indices items(system.m.n);
        std::iota(items.begin(), items.end(), 0);
        Split(std::move(items), 0);
        Pack();
        std::cout << "SYMBOLIC fronts=" << mTree.size() << " depth=" << mLevels.size()
                  << " factor_entries=" << system.factors << std::endl;
        std::vector<Front>{}.swap(mTree);
        Indices{}.swap(mOwner);
        Indices{}.swap(mLocal);
    }

    const auto& Levels() const { return mLevels; }

    template <class Device>
    void Record(Device& gpu, int refinements) const
    {
        const int n = mrSystem.m.n;
        gpu.Run("scale", groups(n));
        for (const auto& l : mLevels)
            gpu.Run("zero", l.width / BLOCK, l.width / BLOCK, l.count, {l.first, l.count});
        gpu.Run("scatter", groups(n));
        gpu.Mark("scale_scatter");
        for (auto it = mLevels.rbegin(); it != mLevels.rend(); ++it) {
            const auto& l = *it;
            if (it != mLevels.rbegin())
                gpu.Run("merge", l.width / BLOCK, l.width / BLOCK, l.count, {l.first, l.count});
            for (int p = 0; p < l.k; p += BLOCK) {
                const Push args{l.first, l.count, p};
                const int  tiles = (l.width - p - BLOCK) / BLOCK;
                gpu.Run(gpu.ShuffleSupported() ? "shuffle" : "pivot", l.count, 1, 1, args);
                gpu.Run("right", tiles, 1, l.count, args);
                if (tiles >= 4) gpu.Run("tile", (tiles + 1) / 2, (tiles + 1) / 2, l.count, args);
                else gpu.Run("trailing", tiles, tiles, l.count, args);
            }
        }
        gpu.Mark("factor");
        for (int pass = 0; pass <= refinements; ++pass) {
            gpu.Run("residual", groups(n), 1, 1, {0, 0, 0, pass});
            for (auto it = mLevels.rbegin(); it != mLevels.rend(); ++it)
                gpu.Run("forward", it->count, 1, 1, {it->first, it->count});
            for (const auto& l : mLevels)
                gpu.Run("back", l.count, 1, 1, {l.first, l.count});
            gpu.Run("update", groups(n));
            gpu.Mark(pass == 0 ? "solve" : "refine");
        }
    }
};
} // namespace Resident
