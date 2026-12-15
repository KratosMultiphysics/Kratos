// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <vector>

#include "custom_utilities/fixed_solid_polygon_clipping.h"
#include "custom_utilities/general_contour_connectivity.h"
#include "custom_utilities/two_fluid_phase_velocity_sampler.h"
#include "integration/line_gauss_legendre_integration_points.h"
#include "linear_solvers/cg_solver.h"
#include "spaces/default_spaces.h"

namespace Kratos {

/// Correct a transferred history on the physical support of switched Q1 parents.
class GapVelocityHistoryProjection
{
public:
    using Id = ModelPart::IndexType;
    using Piece = GeneralContourConnectivity::Piece;
    using HistoryCells = TwoFluidPhaseVelocitySampler::CellsType;
    using BasisSettings = std::optional<std::array<double, 2>>;
    // Number of projected nodes, switched overlap area, and solve status.
    using Result = std::tuple<std::size_t, double, bool>;

    static Result Apply(
        const ModelPart& rWater,
        ModelPart& rComputing,
        const std::vector<Piece>& rPieces,
        const std::vector<Id>& rParents,
        const std::set<Id>& rBulkCells,
        const HistoryCells& rHistory,
        const std::vector<Id>& rHistoricalGapCells,
        const std::set<Id>& rWeakWallNodes,
        unsigned int Slot,
        const BasisSettings& rBasis,
        double Tolerance)
    {
        KRATOS_TRY
        KRATOS_ERROR_IF(rPieces.size() != rParents.size() || Slot == 0 ||
                        Slot >= rComputing.GetBufferSize() || !std::isfinite(Tolerance) || Tolerance <= 0.0)
            << "Invalid gap velocity history projection input." << std::endl;

        // Every physical piece is clipped to its background cell. On a
        // fixed Cartesian grid the lower-left node identifies that cell,
        // including bulk cells in the stored phase-velocity history.
        std::map<Id, std::vector<HistoricalPiece>> history_by_cell;
        std::size_t gap_index = 0;
        for (const auto& r_cell : rHistory) {
            const auto& [r_polygon, r_parent, r_kind] = r_cell;
            const bool gap = r_kind == "gap";
            const Id parent_key = std::get<0>(r_parent[0]);
            const Id cell_key = gap ?
                rWater.GetElement(rHistoricalGapCells.at(gap_index++)).GetGeometry()[0].Id() : parent_key;
            history_by_cell[cell_key].push_back({&r_cell, Bounds(r_polygon), parent_key});
        }
        KRATOS_ERROR_IF(gap_index != rHistoricalGapCells.size())
            << "Historical gap pieces and background cells differ in count." << std::endl;

        std::set<Id> changed_parents;
        double switched_area = 0.0;
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const auto& [cell_id, r_polygon] = rPieces[i];
            const auto& r_host = rWater.GetElement(cell_id).GetGeometry();
            const auto old = history_by_cell.find(r_host[0].Id());
            if (old == history_by_cell.end()) continue;
            const Id parent_key = rWater.GetElement(rParents[i]).GetGeometry()[0].Id();
            const auto bounds = Bounds(r_polygon);
            for (const auto& r_old : old->second) {
                if (r_old.ParentKey == parent_key || !bounds.Intersects(r_old.Box)) continue;
                const double area = Clipping::Area(Clipping::IntersectConvex(r_polygon, std::get<0>(*r_old.pCell)));
                if (area > AreaTolerance(r_host, Tolerance)) {
                    changed_parents.insert(rParents[i]);
                    switched_area += area;
                }
            }
        }

        std::map<Id, Rows> rows;
        const std::array<const Variable<double>*, 2> dofs{{&VELOCITY_X, &VELOCITY_Y}};
        for (const Id parent : changed_parents) {
            for (const auto& r_node : rWater.GetElement(parent).GetGeometry()) {
                if (!rWeakWallNodes.count(r_node.Id()) && !(r_node.IsFixed(VELOCITY_X) && r_node.IsFixed(VELOCITY_Y))) {
                    rows.emplace(r_node.Id(), Rows{{NoRow, NoRow}});
                }
            }
        }
        if (rows.empty()) return {0, switched_area, true};
        std::size_t size = 0;
        for (auto& [node_id, r_rows] : rows) {
            const auto& r_node = rComputing.GetNode(node_id);
            for (std::size_t d = 0; d < 2; ++d) {
                if (!r_node.IsFixed(*dofs[d])) r_rows[d] = size++;
            }
        }

        // Fit on the entire current support of the free DOFs, including any
        // unchanged neighboring pieces sharing those DOFs. On newly wetted
        // water the target is the original transfer, so only the mass term
        // is assembled there for the correction.
        Vector rhs = ZeroVector(size);
        std::map<std::pair<std::size_t, std::size_t>, double> entries;
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const auto& [cell_id, r_polygon] = rPieces[i];
            const auto& r_parent = rWater.GetElement(rParents[i]);
            const auto& r_nodes = r_parent.GetGeometry();
            std::array<Rows, 4> local_rows;
            bool affected = false;
            for (std::size_t j = 0; j < 4; ++j) {
                const auto it = rows.find(r_nodes[j].Id());
                local_rows[j] = it == rows.end() ? Rows{{NoRow, NoRow}} : it->second;
                affected |= it != rows.end();
            }
            if (!affected) continue;

            const auto lower = Coordinates(r_nodes[0]);
            const auto upper = Coordinates(r_nodes[2]);
            const bool gap = !rBulkCells.count(cell_id);
            const double rho = r_parent.GetProperties()[DENSITY];
            KRATOS_ERROR_IF_NOT(std::isfinite(rho) && rho > 0.0)
                << "Physical history projection requires positive density." << std::endl;
            std::array<std::array<double, 4>, 4> mass{};
            Integrate(r_polygon, [&](const Point& r_point, double Weight) {
                const auto shape = Shape(lower, upper, r_point, gap, rBasis);
                for (std::size_t j = 0; j < 4; ++j)
                    for (std::size_t k = 0; k < 4; ++k)
                        mass[j][k] += rho*Weight*shape[j]*shape[k];
            });
            for (std::size_t j = 0; j < 4; ++j) {
                for (std::size_t d = 0; d < 2; ++d) {
                    const auto row = local_rows[j][d];
                    if (row == NoRow) continue;
                    for (std::size_t k = 0; k < 4; ++k) {
                        const auto col = local_rows[k][d];
                        if (col != NoRow) entries[{row, col}] += mass[j][k];
                    }
                }
            }

            const auto& r_host = rWater.GetElement(cell_id).GetGeometry();
            const auto old = history_by_cell.find(r_host[0].Id());
            if (old == history_by_cell.end()) continue;
            const auto bounds = Bounds(r_polygon);
            for (const auto& r_old : old->second) {
                if (!bounds.Intersects(r_old.Box)) continue;
                const auto& [r_old_polygon, r_old_parent, r_kind] = *r_old.pCell;
                if (r_old.ParentKey == r_nodes[0].Id() &&
                    SameVelocity(r_nodes, r_old_parent, Slot)) continue;
                const auto overlap = Clipping::IntersectConvex(r_polygon, r_old_polygon);
                if (Clipping::Area(overlap) <= AreaTolerance(r_host, Tolerance)) continue;
                const auto old_lower = Coordinates(r_old_parent[0]);
                const auto old_upper = Coordinates(r_old_parent[2]);
                Integrate(overlap, [&](const Point& r_point, double Weight) {
                    const auto shape = Shape(lower, upper, r_point, gap, rBasis);
                    const auto old_shape = Shape(old_lower, old_upper, r_point, r_kind == "gap", rBasis);
                    for (std::size_t d = 0; d < 2; ++d) {
                        double difference = 0.0;
                        for (std::size_t j = 0; j < 4; ++j) {
                            difference += old_shape[j]*std::get<3>(r_old_parent[j])[d] -
                                shape[j]*r_nodes[j].FastGetSolutionStepValue(VELOCITY, Slot)[d];
                        }
                        for (std::size_t j = 0; j < 4; ++j) {
                            const auto row = local_rows[j][d];
                            if (row != NoRow) rhs[row] += rho*Weight*shape[j]*difference;
                        }
                    }
                });
            }
        }

        // Scale the mass matrix by its diagonal before solving. Reject an
        // unresolved correction atomically, retaining the original transfer.
        Vector scale(size);
        for (std::size_t row = 0; row < size; ++row) {
            const double diagonal = entries[{row, row}];
            if (!std::isfinite(diagonal) || diagonal <= 0.0) return {0, switched_area, false};
            scale[row] = 1.0/std::sqrt(diagonal);
            rhs[row] *= scale[row];
        }
        const double norm = norm_2(rhs);
        if (!std::isfinite(norm)) return {0, switched_area, false};
        if (norm == 0.0) return {0, switched_area, true};
        rhs /= norm;
        CompressedMatrix matrix(size, size, entries.size());
        for (const auto& [key, value] : entries) {
            matrix.push_back(key.first, key.second, value*scale[key.first]*scale[key.second]);
        }
        matrix.complete_index1_data();
        Vector correction = ZeroVector(size);
        CGSolver<DefaultSparseSpaceType, DefaultLocalSpaceType> solver(1e-10, std::max<std::size_t>(50, size));
        if (!solver.Solve(matrix, correction, rhs)) return {0, switched_area, false};
        const Vector defect = prod(matrix, correction) - rhs;
        if (!(norm_2(defect) < 1e-8)) return {0, switched_area, false};
        for (std::size_t row = 0; row < size; ++row) {
            correction[row] *= norm*scale[row];
            if (!std::isfinite(correction[row])) return {0, switched_area, false};
        }
        for (const auto& [node_id, r_rows] : rows) {
            const auto& r_velocity = rComputing.GetNode(node_id).FastGetSolutionStepValue(VELOCITY, Slot);
            for (std::size_t d = 0; d < 2; ++d) {
                if (r_rows[d] == NoRow) continue;
                correction[r_rows[d]] += r_velocity[d];
                if (!std::isfinite(correction[r_rows[d]])) return {0, switched_area, false};
            }
        }
        for (const auto& [node_id, r_rows] : rows) {
            auto& r_velocity = rComputing.GetNode(node_id).FastGetSolutionStepValue(VELOCITY, Slot);
            for (std::size_t d = 0; d < 2; ++d) {
                if (r_rows[d] != NoRow) r_velocity[d] = correction[r_rows[d]];
            }
        }
        return {rows.size(), switched_area, true};
        KRATOS_CATCH("")
    }

private:
    using Clipping = FixedSolidPolygonClipping;
    using Point = Clipping::Point;
    using Polygon = Clipping::Polygon;
    using Rows = std::array<std::size_t, 2>;
    static constexpr std::size_t NoRow = std::numeric_limits<std::size_t>::max();

    struct BoundingBox {
        Point Lower;
        Point Upper;

        bool Intersects(const BoundingBox& rOther) const
        {
            return Lower[0] < rOther.Upper[0] && Upper[0] > rOther.Lower[0] &&
                   Lower[1] < rOther.Upper[1] && Upper[1] > rOther.Lower[1];
        }
    };

    struct HistoricalPiece {
        const TwoFluidPhaseVelocitySampler::CellType* pCell;
        BoundingBox Box;
        Id ParentKey;
    };

    static BoundingBox Bounds(const Polygon& rPolygon)
    {
        BoundingBox bounds{rPolygon.front(), rPolygon.front()};
        for (const auto& r_point : rPolygon) {
            for (std::size_t d = 0; d < 2; ++d) {
                bounds.Lower[d] = std::min(bounds.Lower[d], r_point[d]);
                bounds.Upper[d] = std::max(bounds.Upper[d], r_point[d]);
            }
        }
        return bounds;
    }

    static double AreaTolerance(const Geometry<Node>& rCell, double Tolerance)
    {
        const double area = (rCell[2].X()-rCell[0].X())*(rCell[2].Y()-rCell[0].Y());
        return std::max(Tolerance*Tolerance, 64.0*std::numeric_limits<double>::epsilon()*area);
    }

    static Point Coordinates(const Node& rNode) { return {rNode.X(), rNode.Y()}; }

    static Point Coordinates(const TwoFluidPhaseVelocitySampler::NodeType& rNode)
    {
        return {std::get<1>(rNode), std::get<2>(rNode)};
    }

    static bool SameVelocity(
        const Geometry<Node>& rNodes, const TwoFluidPhaseVelocitySampler::ParentType& rParent, unsigned int Slot)
    {
        for (std::size_t i = 0; i < 4; ++i) {
            const auto& r_value = rNodes[i].FastGetSolutionStepValue(VELOCITY, Slot);
            const auto& r_old = std::get<3>(rParent[i]);
            if (r_value[0] != r_old[0] || r_value[1] != r_old[1]) return false;
        }
        return true;
    }

    static std::array<double, 4> Shape(
        const Point& rLower, const Point& rUpper, const Point& rPoint, bool Gap, const BasisSettings& rBasis)
    {
        if (Gap && rBasis) {
            return GapQ1BasisRegularization::Evaluate(rLower, rUpper, rPoint, true, (*rBasis)[0], (*rBasis)[1]).values;
        }
        const double s = (rPoint[0]-rLower[0])/(rUpper[0]-rLower[0]);
        const double t = (rPoint[1]-rLower[1])/(rUpper[1]-rLower[1]);
        return {(1-s)*(1-t), s*(1-t), s*t, (1-s)*t};
    }

    template<class TFunction>
    static void Integrate(const Polygon& rPolygon, const TFunction& rFunction)
    {
        // Positive tensor-product quadrature mapped onto each fan triangle.
        const auto& r_gauss = LineGaussLegendreIntegrationPoints4::IntegrationPoints();
        for (std::size_t i = 1; i + 1 < rPolygon.size(); ++i) {
            const auto& r_a = rPolygon[0];
            const auto& r_b = rPolygon[i];
            const auto& r_c = rPolygon[i+1];
            const Point ab{r_b[0]-r_a[0], r_b[1]-r_a[1]};
            const Point ac{r_c[0]-r_a[0], r_c[1]-r_a[1]};
            const double det = std::abs(ab[0]*ac[1]-ab[1]*ac[0]);
            if (det == 0.0) continue;
            for (const auto& r_s : r_gauss) {
                const double s = 0.5*(1.0+r_s.X());
                for (const auto& r_t : r_gauss) {
                    const double t = 0.5*(1.0-s)*(1.0+r_t.X());
                    const Point point{r_a[0]+s*ab[0]+t*ac[0], r_a[1]+s*ab[1]+t*ac[1]};
                    rFunction(point, 0.25*det*(1.0-s)*r_s.Weight()*r_t.Weight());
                }
            }
        }
    }
};

} // namespace Kratos
