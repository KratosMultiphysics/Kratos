// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#include "includes/define.h"
#include "includes/model_part.h"

namespace Kratos {

/// Exact closest points on piecewise-linear segments in three-dimensional space.
/// Phase classification is deliberately supplied by the caller.
class PiecewiseLinearInterfaceSearch
{
public:
    using PointType = std::array<double, 3>;
    using SegmentType = std::array<PointType, 2>;
    using ResultType = std::pair<double, PointType>;

    explicit PiecewiseLinearInterfaceSearch(std::vector<SegmentType> Segments)
        : mSegments(std::move(Segments))
    {
        for (std::size_t i = 0; i < mSegments.size(); ++i) {
            double length2 = 0.0;
            for (std::size_t d = 0; d < 3; ++d) {
                KRATOS_ERROR_IF_NOT(std::isfinite(mSegments[i][0][d]) && std::isfinite(mSegments[i][1][d]))
                    << "Interface segment coordinates must be finite." << std::endl;
                const double diff = mSegments[i][1][d] - mSegments[i][0][d];
                length2 += diff * diff;
            }
            if (length2 > 0.0) mIndices.push_back(i);
        }
        KRATOS_ERROR_IF(mIndices.empty()) << "Interface must contain a non-degenerate segment." << std::endl;
        Build(0, mIndices.size());
    }

    ResultType Closest(const PointType& rPoint) const
    {
        for (const double value : rPoint) KRATOS_ERROR_IF_NOT(std::isfinite(value)) << "Query point must be finite." << std::endl;
        double best2 = std::numeric_limits<double>::max();
        double best_distance = std::numeric_limits<double>::max();
        std::size_t best_id = std::numeric_limits<std::size_t>::max();
        PointType best_point{};
        std::vector<std::size_t> stack{0};
        while (!stack.empty()) {
            const auto node_id = stack.back();
            stack.pop_back();
            const auto& r_node = mNodes[node_id];
            if (BoxDistanceSquared(rPoint, r_node) > best2 + 1e-14 * std::max(1.0, best2)) continue;
            if (r_node.Left != Invalid()) {
                const double left = BoxDistanceSquared(rPoint, mNodes[r_node.Left]);
                const double right = BoxDistanceSquared(rPoint, mNodes[r_node.Right]);
                if (left <= right) { stack.push_back(r_node.Right); stack.push_back(r_node.Left); }
                else { stack.push_back(r_node.Left); stack.push_back(r_node.Right); }
            } else {
                for (std::size_t i = r_node.Begin; i < r_node.End; ++i) {
                    const auto id = mIndices[i];
                    const auto& r_segment = mSegments[id];
                    double numerator = 0.0, denominator = 0.0;
                    for (std::size_t d = 0; d < 3; ++d) {
                        const double delta = r_segment[1][d] - r_segment[0][d];
                        numerator += (rPoint[d] - r_segment[0][d]) * delta;
                        denominator += delta * delta;
                    }
                    const double fraction = std::max(0.0, std::min(1.0, numerator / denominator));
                    PointType projection{};
                    double distance2 = 0.0;
                    for (std::size_t d = 0; d < 3; ++d) {
                        projection[d] = r_segment[0][d] + fraction * (r_segment[1][d] - r_segment[0][d]);
                        const double diff = rPoint[d] - projection[d];
                        distance2 += diff * diff;
                    }
                    const double distance = std::sqrt(distance2);
                    if (distance < best_distance || (distance == best_distance && id < best_id)) {
                        best2 = distance2; best_distance = distance; best_id = id; best_point = projection;
                    }
                }
            }
        }
        return {best_distance, best_point};
    }

    std::vector<ResultType> ClosestPoints(const std::vector<PointType>& rPoints) const
    {
        std::vector<ResultType> result;
        result.reserve(rPoints.size());
        for (const auto& r_point : rPoints) result.push_back(Closest(r_point));
        return result;
    }

    std::vector<std::pair<ModelPart::IndexType, ResultType>> ClosestNodes(
        const ModelPart& rPart, const std::vector<ModelPart::IndexType>& rExcludedIds) const
    {
        auto excluded = rExcludedIds;
        std::sort(excluded.begin(), excluded.end());
        std::vector<std::pair<ModelPart::IndexType, ResultType>> result;
        result.reserve(rPart.NumberOfNodes());
        for (const auto& r_node : rPart.Nodes()) {
            if (!std::binary_search(excluded.begin(), excluded.end(), r_node.Id())) {
                result.emplace_back(r_node.Id(), Closest({r_node.X(), r_node.Y(), r_node.Z()}));
            }
        }
        return result;
    }

    std::vector<double> SignedDistances(const std::vector<PointType>& rPoints, const std::vector<int>& rLabels) const
    {
        KRATOS_ERROR_IF(rPoints.size() != rLabels.size()) << "Every query requires a phase label." << std::endl;
        std::vector<double> result;
        result.reserve(rPoints.size());
        for (std::size_t i = 0; i < rPoints.size(); ++i) {
            KRATOS_ERROR_IF(rLabels[i] != -1 && rLabels[i] != 1) << "Phase labels must be -1 or +1." << std::endl;
            result.push_back(rLabels[i] * Closest(rPoints[i]).first);
        }
        return result;
    }

private:
    struct TreeNode {
        PointType Min{}, Max{};
        std::size_t Begin = 0, End = 0, Left = Invalid(), Right = Invalid();
    };
    static constexpr std::size_t Invalid() { return std::numeric_limits<std::size_t>::max(); }
    std::vector<SegmentType> mSegments;
    std::vector<std::size_t> mIndices;
    std::vector<TreeNode> mNodes;

    std::size_t Build(const std::size_t Begin, const std::size_t End)
    {
        TreeNode node;
        node.Begin = Begin; node.End = End;
        node.Min.fill(std::numeric_limits<double>::max());
        node.Max.fill(std::numeric_limits<double>::lowest());
        for (std::size_t i = Begin; i < End; ++i)
            for (std::size_t d = 0; d < 3; ++d)
                for (std::size_t k = 0; k < 2; ++k) {
                    node.Min[d] = std::min(node.Min[d], mSegments[mIndices[i]][k][d]);
                    node.Max[d] = std::max(node.Max[d], mSegments[mIndices[i]][k][d]);
                }
        const auto id = mNodes.size();
        mNodes.push_back(node);
        if (End - Begin > 4) {
            std::size_t axis = 0;
            for (std::size_t d = 1; d < 3; ++d)
                if (node.Max[d] - node.Min[d] > node.Max[axis] - node.Min[axis]) axis = d;
            const auto middle = Begin + (End - Begin) / 2;
            std::nth_element(mIndices.begin() + Begin, mIndices.begin() + middle, mIndices.begin() + End,
                [&](std::size_t a, std::size_t b) {
                    const double ca = mSegments[a][0][axis] + mSegments[a][1][axis];
                    const double cb = mSegments[b][0][axis] + mSegments[b][1][axis];
                    return ca == cb ? a < b : ca < cb;
                });
            const auto left = Build(Begin, middle);
            const auto right = Build(middle, End);
            mNodes[id].Left = left; mNodes[id].Right = right;
        }
        return id;
    }

    static double BoxDistanceSquared(const PointType& rPoint, const TreeNode& rNode)
    {
        double value = 0.0;
        for (std::size_t d = 0; d < 3; ++d) {
            const double delta = std::max({rNode.Min[d] - rPoint[d], 0.0, rPoint[d] - rNode.Max[d]});
            value += delta * delta;
        }
        return value;
    }
};
} // namespace Kratos
