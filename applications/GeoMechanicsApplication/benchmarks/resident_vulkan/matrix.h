// Fixed, structurally symmetric CSR pattern. Numerical entries can be nonsymmetric.
#pragma once
#include "device.h"
#include <limits>
#include <numeric>

namespace Resident
{
using Coordinate = std::array<double, 3>;
using Indices    = std::vector<int>;
static_assert(sizeof(int) == 4);

inline int checked(size_t size)
{
    require(size <= size_t(std::numeric_limits<int>::max()), "32-bit buffer index limit exceeded");
    return int(size);
}

inline int groups(int size, int width = 128) { return (size - 1) / width + int(size > 0); }

struct System {
    Layout                  m{};
    Indices                 ids  = Indices(HEAD);
    std::vector<double>     data = std::vector<double>(HEAD);
    std::vector<Coordinate> location;
    size_t                  size    = HEAD;
    size_t                  factors = 0;

    int Integers(size_t count)
    {
        const int offset = checked(ids.size());
        ids.resize(checked(count + ids.size()));
        return offset;
    }

    int Append(const Indices& values)
    {
        const int offset = Integers(values.size());
        std::copy(values.begin(), values.end(), ids.begin() + offset);
        return offset;
    }

    int Input(const std::vector<double>& values)
    {
        require(data.size() == size, "Input must precede workspace");
        const int offset = Reserve(values.size());
        data.insert(data.end(), values.begin(), values.end());
        return offset;
    }

    int Reserve(size_t count)
    {
        const int offset = checked(size);
        size             = checked(size + count);
        return offset;
    }

    int Pattern(std::vector<Indices>& rows, bool interleave)
    {
        m.n = checked(rows.size());
        require(m.n && m.n == checked(location.size()), "No coordinates for equations");
        m.rows = Integers(size_t(m.n) + 1);
        m.nnz  = 0;
        for (int i = 0; i < m.n; ++i) {
            auto& r = rows[i];
            r.push_back(i);
            std::sort(r.begin(), r.end());
            r.erase(std::unique(r.begin(), r.end()), r.end());
            require(r.front() >= 0 && r.back() < m.n, "Equation outside sparse matrix");
            ids[m.rows + i] = m.nnz;
            m.nnz = checked(size_t(m.nnz) + r.size());
        }
        ids[m.rows + m.n] = m.nnz;
        // SELL-C stores consecutive GPU lanes together. Every row still uses
        // its exact CSR length and original summation order. On a graph with
        // very uneven row widths, keep CSR to avoid excessive padding.
        size_t slots = 0;
        Indices starts;
        if (interleave) {
            starts.resize(m.n);
            for (int first = 0; first < m.n; first += SLICE) {
                size_t width = 0;
                for (int i = first; i < std::min(first + SLICE, m.n); ++i) {
                    width = std::max(width, rows[i].size());
                    starts[i] = checked(slots + i - first);
                }
                slots += SLICE * width;
                if (slots > size_t(m.nnz) * 3 / 2 || slots > size_t(INT32_MAX) - ids.size()) {
                    interleave = false;
                    break;
                }
            }
        }
        if (interleave) {
            m.slices = Append(starts);
            m.cols = Integers(slots);
            for (int i = 0; i < m.n; ++i)
                for (size_t j = 0; j < rows[i].size(); ++j)
                    ids[m.cols + starts[i] + SLICE * j] = rows[i][j];
            return checked(slots);
        }
        m.cols = checked(ids.size());
        for (const auto& row : rows) Append(row);
        return m.nnz;
    }

    template <class T, class Device>
    void Upload(Device& device)
    {
        const size_t index_bytes = sizeof(Layout) + ids.size() * sizeof(int);
        device.Prepare(index_bytes, size * sizeof(T), factors * sizeof(T));
        device.template Upload<T>(&m, sizeof(Layout), ids.data(), ids.size() * sizeof(int), data);
        // Only the layout and the dissection levels are used to record commands.
        Indices{}.swap(ids);
        std::vector<double>{}.swap(data);
        std::vector<Coordinate>{}.swap(location);
    }
};
} // namespace Resident
