// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <iterator>
#include <map>
#include <set>
#include <tuple>
#include <vector>

#include "includes/element.h"
#include "includes/model_part.h"
#include "includes/variables.h"

namespace Kratos {

/// Mesh traversal for the 2D P1 height-contour workflow.
class HeightContourExtractionUtilities
{
public:
    using Id = ModelPart::IndexType;
    using Key = std::array<Id, 2>;
    using Point = std::array<double, 2>;
    using PointRecord = std::tuple<Id, Id, double, double>;
    using EdgeRecord = std::array<Id, 4>;
    using Result = std::tuple<std::vector<PointRecord>, std::vector<EdgeRecord>, std::vector<Key>,
                              std::vector<std::pair<Id, int>>, std::array<double, 4>>;
    using OrientedResult = std::tuple<Result, std::vector<int>>;

    static Result Collect(const ModelPart& rPart, const double Tolerance,
                          const std::vector<Id>& rExcludedElements = {})
    {
        return std::get<0>(CollectOriented(rPart, Tolerance, rExcludedElements));
    }

    static OrientedResult CollectOriented(const ModelPart& rPart, const double Tolerance,
                                          const std::vector<Id>& rExcludedElements = {})
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(Tolerance) && Tolerance > 0.0) << "Invalid contour tolerance." << std::endl;
        KRATOS_ERROR_IF(rPart.NumberOfNodes() == 0 || rPart.NumberOfElements() == 0)
            << "The level-set mesh must contain nodes and triangles." << std::endl;
        std::array<double, 4> bounds{std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest(),
                                     std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
        for (const auto& r_node : rPart.Nodes()) {
            KRATOS_ERROR_IF_NOT(std::isfinite(r_node.FastGetSolutionStepValue(DISTANCE)))
                << "The level-set values must be finite." << std::endl;
            bounds[0] = std::min(bounds[0], r_node.X()); bounds[1] = std::max(bounds[1], r_node.X());
            bounds[2] = std::min(bounds[2], r_node.Y()); bounds[3] = std::max(bounds[3], r_node.Y());
        }
        std::map<Key, Point> points;
        std::set<std::pair<Key, Key>> segments;
        std::map<std::pair<Key, Key>, int> orientation_masks;
        std::set<Key> isolated;
        std::map<Id, int> signs;
        const std::set<Id> excluded(rExcludedElements.begin(), rExcludedElements.end());
        for (const auto& r_element : rPart.Elements()) {
            if (excluded.count(r_element.Id())) continue;
            const auto& g = r_element.GetGeometry();
            KRATOS_ERROR_IF(g.size() != 3) << "The level-set mesh must contain only triangles." << std::endl;
            std::array<double, 3> phi;
            for (std::size_t i = 0; i < 3; ++i) phi[i] = g[i].FastGetSolutionStepValue(DISTANCE);
            KRATOS_ERROR_IF(std::abs(phi[0]) <= Tolerance && std::abs(phi[1]) <= Tolerance && std::abs(phi[2]) <= Tolerance)
                << "A triangle lies entirely on the level-set interface near element " << r_element.Id()
                << "; restart from an accepted checkpoint or rerun with a smaller fixed time step." << std::endl;
            for (std::size_t i = 0; i < 3; ++i) {
                if (std::abs(phi[i]) <= Tolerance) {
                    for (std::size_t j = 0; j < 3; ++j)
                        if (std::abs(phi[j]) > Tolerance) signs[g[i].Id()] |= phi[j] > 0.0 ? 1 : 2;
                }
            }
            std::set<Key> found;
            const auto vertex = [&](std::size_t i) {
                const Key key{g[i].Id(), g[i].Id()};
                points[key] = {g[i].X(), g[i].Y()};
                found.insert(key);
            };
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t j = (i+1)%3;
                const double a = phi[i], b = phi[j];
                if (std::abs(a) <= Tolerance && std::abs(b) <= Tolerance) {
                    vertex(i); vertex(j);
                } else if (std::abs(a) <= Tolerance) {
                    vertex(i);
                } else if (std::abs(b) <= Tolerance) {
                    vertex(j);
                } else if ((a < 0.0 && b > 0.0) || (b < 0.0 && a > 0.0)) {
                    const Key key{std::min(g[i].Id(), g[j].Id()), std::max(g[i].Id(), g[j].Id())};
                    const double fraction = a/(a-b);
                    points[key] = {g[i].X()+fraction*(g[j].X()-g[i].X()),
                                   g[i].Y()+fraction*(g[j].Y()-g[i].Y())};
                    found.insert(key);
                }
            }
            if (found.size() == 1) isolated.insert(*found.begin());
            else if (found.size() == 2) {
                const auto edge = std::make_pair(*found.begin(), *std::next(found.begin()));
                segments.insert(edge);
                const auto& a = points.at(edge.first);
                const auto& b = points.at(edge.second);
                const double cross_tolerance = Tolerance * std::hypot(b[0] - a[0], b[1] - a[1]);
                int& r_mask = orientation_masks[edge];
                for (std::size_t i = 0; i < 3; ++i) {
                    const double cross = (b[0] - a[0]) * (g[i].Y() - a[1]) -
                                         (b[1] - a[1]) * (g[i].X() - a[0]);
                    if (std::abs(phi[i]) > Tolerance && std::abs(cross) > cross_tolerance) {
                        r_mask |= phi[i] * cross > 0.0 ? 1 : 2;
                    }
                }
            }
            else if (found.size() > 2) {
                KRATOS_ERROR << "Ambiguous level-set intersection near element " << r_element.Id()
                    << "; restart from an accepted checkpoint or rerun with a smaller fixed time step." << std::endl;
            }
        }
        std::vector<PointRecord> point_records;
        for (const auto& r_item : points)
            point_records.emplace_back(r_item.first[0], r_item.first[1], r_item.second[0], r_item.second[1]);
        std::vector<EdgeRecord> edges;
        std::vector<int> orientations;
        for (const auto& r_edge : segments) {
            edges.push_back({r_edge.first[0], r_edge.first[1], r_edge.second[0], r_edge.second[1]});
            orientations.push_back(orientation_masks.at(r_edge));
        }
        return {{std::move(point_records), std::move(edges), std::vector<Key>(isolated.begin(), isolated.end()),
                 std::vector<std::pair<Id, int>>(signs.begin(), signs.end()), bounds}, std::move(orientations)};
    }


};
} // namespace Kratos
