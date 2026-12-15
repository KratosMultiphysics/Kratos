//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License: BSD License (kratos/license.txt)
//

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "includes/define.h"
#include "includes/model_part.h"
#include "includes/variables.h"
#include "custom_utilities/piecewise_linear_interface_search.h"
#include "custom_utilities/gap_q1_basis_regularization.h"

namespace Kratos {

/**
 * @brief Samples the physical support of a captured two-fluid Q1 phase.
 * @details The input is a snapshot, not a reference to the live model. Gap
 * polygons retain their Q1 parent, so interpolation may extend beyond that
 * parent. At a seam each distinct parent contributes exactly one trace.
 */
class TwoFluidPhaseVelocitySampler
{
public:
    using PointType = std::array<double, 2>;
    using VelocityType = std::array<double, 3>;
    using NodeType = std::tuple<std::size_t, double, double, VelocityType>;
    using ParentType = std::array<NodeType, 4>;
    using CellType = std::tuple<std::vector<PointType>, ParentType, std::string>;
    using CellsType = std::vector<CellType>;
    using OverlayPieceType = std::tuple<ModelPart::IndexType, std::vector<PointType>>;
    using ParentSnapshotsType = std::map<ModelPart::IndexType, ParentType>;

    /// Read a value snapshot using the existing Q1 element geometries.
    static ParentSnapshotsType CaptureParents(
        const ModelPart& rPhase,
        const std::set<ModelPart::IndexType>& rParentIds,
        const Variable<array_1d<double, 3>>& rVariable)
    {
        std::map<ModelPart::IndexType, NodeType> nodes;
        ParentSnapshotsType parents;
        for (const auto id : rParentIds) {
            const auto& r_geometry = rPhase.GetElement(id).GetGeometry();
            KRATOS_ERROR_IF(r_geometry.size() != 4) << "Phase history requires Q1 parent elements.";
            auto& r_parent = parents[id];
            for (std::size_t i = 0; i < r_parent.size(); ++i) {
                const auto& r_node = r_geometry[i];
                auto [it, inserted] = nodes.try_emplace(r_node.Id());
                if (inserted) {
                    const auto& r_velocity = r_node.FastGetSolutionStepValue(rVariable);
                    it->second = {r_node.Id(), r_node.X(), r_node.Y(),
                                  VelocityType{r_velocity[0], r_velocity[1], r_velocity[2]}};
                }
                r_parent[i] = it->second;
            }
        }
        return parents;
    }

    /// Build a value-owning sampler without passing nodal values through Python.
    static TwoFluidPhaseVelocitySampler FromWaterOverlay(
        const ModelPart& rPhase,
        std::vector<OverlayPieceType> Pieces,
        const std::map<std::size_t, ModelPart::IndexType>& rPieceParents,
        const std::set<ModelPart::IndexType>& rBulkCells,
        const std::map<ModelPart::IndexType, double>& rWaterAreas,
        const Variable<array_1d<double, 3>>& rVariable,
        const std::string& rPhaseName,
        const double Tolerance)
    {
        KRATOS_ERROR_IF(rPieceParents.size() != Pieces.size()) << "Every water overlay piece requires a parent.";
        std::set<ModelPart::IndexType> parent_ids;
        for (const auto id : rBulkCells) {
            if (rWaterAreas.at(id) > 0.0) {
                parent_ids.insert(id);
            }
        }
        for (std::size_t i = 0; i < Pieces.size(); ++i) {
            const auto id = rPieceParents.at(i);
            if (rBulkCells.count(std::get<0>(Pieces[i])) == 0) {
                parent_ids.insert(id);
            }
        }
        const auto parents = CaptureParents(rPhase, parent_ids, rVariable);
        CellsType cells;
        for (const auto id : rBulkCells) {
            if (rWaterAreas.at(id) <= 0.0) {
                continue;
            }
            const auto& r_parent = parents.at(id);
            std::vector<PointType> polygon;
            polygon.reserve(r_parent.size());
            for (const auto& r_node : r_parent) {
                polygon.push_back({std::get<1>(r_node), std::get<2>(r_node)});
            }
            cells.emplace_back(std::move(polygon), r_parent, "bulk");
        }
        for (std::size_t i = 0; i < Pieces.size(); ++i) {
            auto& [cell_id, polygon] = Pieces[i];
            if (rBulkCells.count(cell_id) == 0) {
                cells.emplace_back(std::move(polygon), parents.at(rPieceParents.at(i)), "gap");
            }
        }
        return TwoFluidPhaseVelocitySampler(std::move(cells), rPhaseName, Tolerance);
    }

    const CellsType& GetCells() const { return mCells; }

    /// Basis used by this snapshot, including the configured extrapolation map.
    std::array<double, 4> ParentBasis(const ParentType& rParent, PointType Point) const
    {
        const PointType lower{std::get<1>(rParent[0]), std::get<2>(rParent[0])};
        const PointType upper{std::get<1>(rParent[2]), std::get<2>(rParent[2])};
        if (mRegularize) {
            const PointType closest{std::clamp(Point[0], lower[0], upper[0]),
                                    std::clamp(Point[1], lower[1], upper[1])};
            const double distance = std::hypot(Point[0]-closest[0], Point[1]-closest[1]);
            const double limit = mMaxDistance * std::max(upper[0]-lower[0], upper[1]-lower[1]);
            if (distance > limit) {
                for (std::size_t d = 0; d < 2; ++d)
                    Point[d] = closest[d] + (Point[d]-closest[d]) * limit/distance;
            }
        }
        return GapQ1BasisRegularization::Evaluate(
            lower, upper, Point, mGapBasisRegularization, mGapBasisOnset, mGapBasisDecay).values;
    }

    TwoFluidPhaseVelocitySampler(CellsType Cells, std::string PhaseName, double Tolerance)
        : mCells(std::move(Cells)), mPhaseName(std::move(PhaseName)), mTolerance(Tolerance)
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(mTolerance) && mTolerance > 0.0)
            << "Phase velocity sampling requires a positive finite tolerance." << std::endl;
        for (const auto& r_cell : mCells) {
            const auto& r_parent = std::get<1>(r_cell);
            for (std::size_t i = 0; i < 4; ++i) {
                const auto& r_a = r_parent[i];
                const auto& r_b = r_parent[(i + 1) % 4];
                mWidth = std::max(mWidth, std::hypot(std::get<1>(r_b) - std::get<1>(r_a),
                                                     std::get<2>(r_b) - std::get<2>(r_a)));
            }
        }
        if (mWidth == 0.0) {
            return;
        }
        for (std::size_t i = 0; i < mCells.size(); ++i) {
            const auto& r_polygon = std::get<0>(mCells[i]);
            KRATOS_ERROR_IF(r_polygon.empty()) << "Empty historical phase polygon." << std::endl;
            double xmin = r_polygon[0][0], xmax = xmin;
            double ymin = r_polygon[0][1], ymax = ymin;
            for (const auto& r_point : r_polygon) {
                xmin = std::min(xmin, r_point[0]);
                xmax = std::max(xmax, r_point[0]);
                ymin = std::min(ymin, r_point[1]);
                ymax = std::max(ymax, r_point[1]);
            }
            for (long ix = Bin(xmin); ix <= Bin(xmax); ++ix) {
                for (long iy = Bin(ymin); iy <= Bin(ymax); ++iy) {
                    mBins[{ix, iy}].push_back(i);
                }
            }
        }
    }

    void SetTransportRegularization(const bool Enabled, const double MaxDistance)
    {
        KRATOS_ERROR_IF(Enabled && mGapBasisRegularization)
            << "Transport and gap-basis regularization cannot both be enabled." << std::endl;
        KRATOS_ERROR_IF_NOT(std::isfinite(MaxDistance) && MaxDistance > 0.0)
            << "Transport extrapolation distance must be finite and positive." << std::endl;
        mRegularize = Enabled;
        mMaxDistance = MaxDistance;
    }

    void SetGapBasisRegularization(const bool Enabled, const double Onset, const double Decay)
    {
        KRATOS_ERROR_IF(Enabled && mRegularize)
            << "Transport and gap-basis regularization cannot both be enabled." << std::endl;
        KRATOS_ERROR_IF_NOT(std::isfinite(Onset) && Onset >= 0.0 && std::isfinite(Decay) && Decay > 0.0)
            << "Gap basis onset must be nonnegative and decay length positive and finite." << std::endl;
        mGapBasisRegularization = Enabled;
        mGapBasisOnset = Onset;
        mGapBasisDecay = Decay;
    }

    void ResetTransportStatistics() { mStatistics = {}; }

    // Number regularized, maximum distance/h, maximum correction, point and
    // parent node IDs. Parent node IDs identify a parent in legacy snapshots.
    auto GetTransportStatistics() const
    {
        return std::make_tuple(mStatistics.count, mStatistics.max_ratio,
            mStatistics.max_correction, mStatistics.point, mStatistics.parent);
    }

    auto CompareTransportSample(const double X, const double Y)
    {
        const auto saved_statistics = mStatistics;
        const bool saved_regularize = mRegularize;
        try {
            mStatistics = {};
            mRegularize = true;
            const auto regularized = Sample(X, Y);
            const double ratio = mStatistics.max_ratio;
            mRegularize = false;
            const auto original = Sample(X, Y);
            mRegularize = saved_regularize;
            mStatistics = saved_statistics;
            return std::make_tuple(original, regularized, ratio);
        } catch (...) {
            mRegularize = saved_regularize;
            mStatistics = saved_statistics;
            throw;
        }
    }

    VelocityType Sample(const double X, const double Y) const
    {
        KRATOS_TRY
        KRATOS_ERROR_IF_NOT(std::isfinite(X) && std::isfinite(Y))
            << "Phase velocity sampling requires a finite point." << std::endl;
        std::set<std::size_t> candidates;
        if (mWidth == 0.0) {
            for (std::size_t i = 0; i < mCells.size(); ++i) {
                candidates.insert(i);
            }
        } else {
            // Match the Python history index, including its one-parent-width
            // search radius and original cell ordering.
            const double radius = mWidth + mTolerance;
            for (long ix = Bin(X - radius); ix <= Bin(X + radius); ++ix) {
                for (long iy = Bin(Y - radius); iy <= Bin(Y + radius); ++iy) {
                    const auto it = mBins.find({ix, iy});
                    if (it != mBins.end()) {
                        candidates.insert(it->second.begin(), it->second.end());
                    }
                }
            }
        }

        using ParentKeyType = std::array<std::size_t, 4>;
        std::map<ParentKeyType, std::size_t> parent_positions;
        std::vector<const ParentType*> parents;
        for (const auto index : candidates) {
            const auto& r_cell = mCells[index];
            if (!Contains(std::get<0>(r_cell), X, Y)) {
                continue;
            }
            const auto& r_parent = std::get<1>(r_cell);
            ParentKeyType key;
            for (std::size_t i = 0; i < 4; ++i) {
                key[i] = std::get<0>(r_parent[i]);
            }
            const auto insertion = parent_positions.emplace(key, parents.size());
            if (insertion.second) {
                parents.push_back(&r_parent);
            } else {
                // Python dictionaries retain the first position and replace
                // the value when multiple polygons have the same parent key.
                parents[insertion.first->second] = &r_parent;
            }
        }
        KRATOS_ERROR_IF(parents.empty()) << "No physical " << mPhaseName
            << " velocity support at (" << X << ", " << Y << ")" << std::endl;
        VelocityType result{0.0, 0.0, 0.0};
        for (const auto* p_parent : parents) {
            auto value = Interpolate(*p_parent, X, Y);
            if (mGapBasisRegularization) {
                const auto& a = (*p_parent)[0];
                const auto& c = (*p_parent)[2];
                const auto mapped = GapQ1BasisRegularization::Evaluate(
                    {{std::get<1>(a), std::get<2>(a)}}, {{std::get<1>(c), std::get<2>(c)}},
                    {{X, Y}}, true, mGapBasisOnset, mGapBasisDecay);
                value = Interpolate(*p_parent, mapped.mapped_point[0], mapped.mapped_point[1]);
            }
            if (mRegularize) {
                double xmin = std::get<1>((*p_parent)[0]), xmax = xmin;
                double ymin = std::get<2>((*p_parent)[0]), ymax = ymin;
                for (const auto& r_node : *p_parent) {
                    xmin = std::min(xmin, std::get<1>(r_node));
                    xmax = std::max(xmax, std::get<1>(r_node));
                    ymin = std::min(ymin, std::get<2>(r_node));
                    ymax = std::max(ymax, std::get<2>(r_node));
                }
                const double h = std::max(xmax - xmin, ymax - ymin);
                KRATOS_ERROR_IF(h <= 0.0) << "Degenerate transport parent" << std::endl;
                const double xc = std::clamp(X, xmin, xmax), yc = std::clamp(Y, ymin, ymax);
                const double distance = std::hypot(X - xc, Y - yc);
                mStatistics.max_ratio = std::max(mStatistics.max_ratio, distance / h);
                if (distance > mMaxDistance * h) {
                    const double scale = mMaxDistance * h / distance;
                    const auto regularized = Interpolate(*p_parent, xc + scale * (X - xc), yc + scale * (Y - yc));
                    const double correction = std::hypot(regularized[0] - value[0], regularized[1] - value[1]);
                    ++mStatistics.count;
                    if (mStatistics.count == 1 || correction > mStatistics.max_correction) {
                        mStatistics.max_correction = correction;
                        mStatistics.point = {X, Y};
                        for (std::size_t i = 0; i < 4; ++i) mStatistics.parent[i] = std::get<0>((*p_parent)[i]);
                    }
                    value = regularized;
                }
            }
            for (std::size_t d = 0; d < 3; ++d) {
                result[d] += value[d];
            }
        }
        for (double& r_value : result) {
            r_value /= parents.size();
        }
        return result;
        KRATOS_CATCH("")
    }

    /** Sample all level-set nodes without modifying the model part. */
    static std::vector<VelocityType> SampleNodes(
        const ModelPart& rModelPart,
        const TwoFluidPhaseVelocitySampler& rWater,
        const TwoFluidPhaseVelocitySampler& rAir,
        const double Tolerance)
    {
        std::vector<VelocityType> samples;
        samples.reserve(rModelPart.NumberOfNodes());
        for (const auto& r_node : rModelPart.Nodes()) {
            const double distance = r_node.FastGetSolutionStepValue(DISTANCE);
            VelocityType value;
            if (std::abs(distance) <= Tolerance) {
                const auto water = rWater.Sample(r_node.X(), r_node.Y());
                const auto air = rAir.Sample(r_node.X(), r_node.Y());
                ValidateVelocity(water, r_node.Id());
                ValidateVelocity(air, r_node.Id());
                value = {(water[0] + air[0]) / 2.0, (water[1] + air[1]) / 2.0, 0.0};
            } else {
                value = (distance < 0.0 ? rWater : rAir).Sample(r_node.X(), r_node.Y());
                ValidateVelocity(value, r_node.Id());
                value[2] = 0.0;
            }
            samples.push_back(value);
        }
        return samples;
    }

    /// Sample a one-phase water-normal extension at the supplied mesh nodes.
    static std::vector<VelocityType> SampleWaterNormalNodes(
        const ModelPart& rModelPart,
        const TwoFluidPhaseVelocitySampler& rWater,
        const PiecewiseLinearInterfaceSearch& rInterface,
        const double Tolerance)
    {
        std::vector<VelocityType> samples;
        samples.reserve(rModelPart.NumberOfNodes());
        for (const auto& r_node : rModelPart.Nodes()) {
            samples.push_back(SampleWaterNormalNode(r_node, rWater, rInterface, Tolerance));
        }
        return samples;
    }

    /// Same extension on a selected node subset, in the order supplied.
    static std::vector<VelocityType> SampleWaterNormalNodeIds(
        const ModelPart& rModelPart,
        const std::vector<ModelPart::IndexType>& rNodeIds,
        const TwoFluidPhaseVelocitySampler& rWater,
        const PiecewiseLinearInterfaceSearch& rInterface,
        const double Tolerance)
    {
        std::vector<VelocityType> samples;
        samples.reserve(rNodeIds.size());
        for (const auto id : rNodeIds) {
            samples.push_back(SampleWaterNormalNode(rModelPart.GetNode(id), rWater, rInterface, Tolerance));
        }
        return samples;
    }

    /// Return all triangles intersecting the zero level set in container order.
    static std::vector<ModelPart::IndexType> FindInterfaceElements(const ModelPart& rModelPart)
    {
        std::vector<ModelPart::IndexType> result;
        for (const auto& r_element : rModelPart.Elements()) {
            const auto& r_geometry = r_element.GetGeometry();
            KRATOS_ERROR_IF(r_geometry.size() != 3)
                << "Interface velocity diagnostics require triangular transport elements." << std::endl;
            const double a = r_geometry[0].FastGetSolutionStepValue(DISTANCE);
            const double b = r_geometry[1].FastGetSolutionStepValue(DISTANCE);
            const double c = r_geometry[2].FastGetSolutionStepValue(DISTANCE);
            if (std::min({a, b, c}) <= 0.0 && std::max({a, b, c}) >= 0.0) result.push_back(r_element.Id());
        }
        return result;
    }

private:
    static VelocityType SampleWaterNormalNode(
        const ModelPart::NodeType& rNode,
        const TwoFluidPhaseVelocitySampler& rWater,
        const PiecewiseLinearInterfaceSearch& rInterface,
        const double Tolerance)
    {
        const double distance = rNode.FastGetSolutionStepValue(DISTANCE);
        VelocityType value;
        if (distance < -Tolerance) {
            value = rWater.Sample(rNode.X(), rNode.Y());
        } else {
            const auto closest = rInterface.Closest({rNode.X(), rNode.Y(), rNode.Z()});
            value = rWater.Sample(closest.second[0], closest.second[1]);
            if (std::abs(distance) <= Tolerance) {
                const auto water = rWater.Sample(rNode.X(), rNode.Y());
                for (std::size_t d = 0; d < 2; ++d) value[d] = 0.5 * (value[d] + water[d]);
            }
        }
        ValidateVelocity(value, rNode.Id());
        value[2] = 0.0;
        return value;
    }
    CellsType mCells;
    std::string mPhaseName;
    double mTolerance;
    double mWidth = 0.0;
    bool mRegularize = false;
    bool mGapBasisRegularization = false;
    double mGapBasisOnset = 0.0;
    double mGapBasisDecay = 1.0;
    double mMaxDistance = 1.0;
    struct TransportStatistics {
        std::size_t count = 0;
        double max_ratio = 0.0;
        double max_correction = 0.0;
        PointType point{};
        std::array<std::size_t, 4> parent{};
    };
    mutable TransportStatistics mStatistics;
    std::map<std::pair<long, long>, std::vector<std::size_t>> mBins;

    long Bin(const double Coordinate) const
    {
        return static_cast<long>(std::floor(Coordinate / mWidth));
    }

    bool Contains(const std::vector<PointType>& rPolygon, const double X, const double Y) const
    {
        bool positive = false, negative = false;
        double distance = std::numeric_limits<double>::infinity();
        const double sign_tolerance = mTolerance * mTolerance;
        for (std::size_t i = 0; i < rPolygon.size(); ++i) {
            const auto& r_a = rPolygon[i];
            const auto& r_b = rPolygon[(i + 1) % rPolygon.size()];
            const double dx = r_b[0] - r_a[0], dy = r_b[1] - r_a[1];
            const double length2 = dx * dx + dy * dy;
            KRATOS_ERROR_IF(length2 <= 0.0) << "Degenerate historical phase polygon" << std::endl;
            const double cross = dx * (Y - r_a[1]) - dy * (X - r_a[0]);
            positive = positive || cross > sign_tolerance;
            negative = negative || cross < -sign_tolerance;
            const double fraction = std::max(0.0, std::min(1.0,
                ((X - r_a[0]) * dx + (Y - r_a[1]) * dy) / length2));
            distance = std::min(distance, std::hypot(X - r_a[0] - fraction * dx,
                                                     Y - r_a[1] - fraction * dy));
        }
        return !positive || !negative || distance <= mTolerance;
    }

    static void ValidateVelocity(const VelocityType& rVelocity, const std::size_t NodeId)
    {
        if (!std::isfinite(rVelocity[0]) || !std::isfinite(rVelocity[1])) {
            throw std::invalid_argument("Invalid phase velocity at node " + std::to_string(NodeId));
        }
    }

    static VelocityType Interpolate(const ParentType& rParent, const double X, const double Y)
    {
        const auto& a = rParent[0];
        const auto& b = rParent[1];
        const auto& d = rParent[3];
        const double ex = std::get<1>(b) - std::get<1>(a), ey = std::get<2>(b) - std::get<2>(a);
        const double fx = std::get<1>(d) - std::get<1>(a), fy = std::get<2>(d) - std::get<2>(a);
        const double determinant = ex * fy - ey * fx;
        KRATOS_ERROR_IF(std::abs(determinant) <= 1e-30) << "Degenerate phase-history parent" << std::endl;
        const double s = ((X - std::get<1>(a)) * fy - (Y - std::get<2>(a)) * fx) / determinant;
        const double t = (ex * (Y - std::get<2>(a)) - ey * (X - std::get<1>(a))) / determinant;
        const std::array<double, 4> shape{(1-s)*(1-t), s*(1-t), s*t, (1-s)*t};
        VelocityType value{0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                value[j] += shape[i] * std::get<3>(rParent[i])[j];
            }
        }
        return value;
    }
};
} // namespace Kratos
