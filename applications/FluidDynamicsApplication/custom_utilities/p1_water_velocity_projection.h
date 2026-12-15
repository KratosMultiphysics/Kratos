// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <vector>

#include "custom_utilities/fixed_solid_polygon_clipping.h"
#include "custom_utilities/two_fluid_phase_velocity_sampler.h"
#include "integration/triangle_gauss_legendre_integration_points.h"

namespace Kratos
{

/** Positive mass-lumped transfer from physical Q1 water to a fixed P1 mesh.
 * The mesh index persists across geometry changes. Build replaces the transfer
 * weights when water support or parent ownership changes; Apply reuses them for
 * independent accepted and fractional velocity snapshots on that same support.
 */
class P1WaterVelocityProjection
{
public:
    using Id = ModelPart::IndexType;
    using Clipping = FixedSolidPolygonClipping;
    using Point = Clipping::Point;
    using Sampler = TwoFluidPhaseVelocitySampler;
    using Values = std::map<Id, Sampler::VelocityType>;

    explicit P1WaterVelocityProjection(const ModelPart& rTransport)
    {
        for (const auto& r_element : rTransport.Elements()) {
            const auto& r_geometry = r_element.GetGeometry();
            KRATOS_ERROR_IF(r_geometry.size() != 3) << "P1 transfer requires triangles." << std::endl;
            Triangle triangle;
            for (std::size_t i = 0; i < 3; ++i) {
                triangle.nodes[i] = r_geometry[i].Id();
                triangle.points.push_back({r_geometry[i].X(), r_geometry[i].Y()});
                const auto& a = r_geometry[i];
                const auto& b = r_geometry[(i+1)%3];
                mBinWidth = std::max(mBinWidth, std::hypot(b.X()-a.X(), b.Y()-a.Y()));
            }
            KRATOS_ERROR_IF(Clipping::Area(triangle.points) == 0.0)
                << "Degenerate transport triangle." << std::endl;
            mTriangles.push_back(std::move(triangle));
        }
        KRATOS_ERROR_IF(mBinWidth == 0.0) << "P1 transfer requires a nonempty transport mesh." << std::endl;
        for (std::size_t i = 0; i < mTriangles.size(); ++i) {
            const auto bounds = Bounds(mTriangles[i].points);
            for (long x = Bin(bounds[0]); x <= Bin(bounds[2]); ++x)
                for (long y = Bin(bounds[1]); y <= Bin(bounds[3]); ++y)
                    mBins[{x, y}].push_back(i);
        }
    }

    void Build(const Sampler& rSource)
    {
        KRATOS_TRY
        std::map<Id, std::map<Id, long double>> entries;
        std::map<Id, long double> masses;
        long double water_area = 0.0L;
        for (const auto& [polygon, parent, kind] : rSource.GetCells()) {
            const auto bounds = Bounds(polygon);
            std::set<std::size_t> candidates;
            for (long x = Bin(bounds[0]); x <= Bin(bounds[2]); ++x) {
                for (long y = Bin(bounds[1]); y <= Bin(bounds[3]); ++y) {
                    const auto it = mBins.find({x, y});
                    if (it != mBins.end()) candidates.insert(it->second.begin(), it->second.end());
                }
            }
            long double covered = 0.0L;
            for (const auto index : candidates) {
                const auto& triangle = mTriangles[index];
                const auto overlap = Clipping::IntersectConvex(polygon, triangle.points);
                std::array<long double, 3> local_mass{};
                std::array<std::array<long double, 4>, 3> local_entries{};
                for (std::size_t i = 1; i+1 < overlap.size(); ++i) {
                    const auto& a = overlap[0];
                    const Point ab{overlap[i][0]-a[0], overlap[i][1]-a[1]};
                    const Point ac{overlap[i+1][0]-a[0], overlap[i+1][1]-a[1]};
                    const double determinant = std::abs(ab[0]*ac[1]-ab[1]*ac[0]);
                    if (determinant == 0.0) continue;
                    // This positive degree-four rule integrates unregularized
                    // P1*Q1 products exactly on each physical overlap triangle.
                    for (const auto& r_gp : TriangleGaussLegendreIntegrationPoints4::IntegrationPoints()) {
                        const Point point{a[0]+r_gp.X()*ab[0]+r_gp.Y()*ac[0],
                                          a[1]+r_gp.X()*ab[1]+r_gp.Y()*ac[1]};
                        const auto phi = Shape(triangle.points, point);
                        const auto shape = rSource.ParentBasis(parent, point);
                        const long double weight = determinant * r_gp.Weight();
                        covered += weight;
                        for (std::size_t j = 0; j < 3; ++j) {
                            const long double nodal_weight = weight * phi[j];
                            if (nodal_weight == 0.0L) continue;
                            local_mass[j] += nodal_weight;
                            for (std::size_t k = 0; k < 4; ++k)
                                local_entries[j][k] += nodal_weight * shape[k];
                        }
                    }
                }
                for (std::size_t j = 0; j < 3; ++j) {
                    if (local_mass[j] == 0.0L) continue;
                    masses[triangle.nodes[j]] += local_mass[j];
                    auto& row = entries[triangle.nodes[j]];
                    for (std::size_t k = 0; k < 4; ++k)
                        row[std::get<0>(parent[k])] += local_entries[j][k];
                }
            }
            const double area = Clipping::Area(polygon);
            const double scale = std::max({std::abs(bounds[0]), std::abs(bounds[1]),
                                           std::abs(bounds[2]), std::abs(bounds[3]), mBinWidth});
            const double area_roundoff = 64.0 * std::numeric_limits<double>::epsilon() *
                scale * (bounds[2]-bounds[0]+bounds[3]-bounds[1]);
            KRATOS_ERROR_IF(std::abs(covered-area) > std::max(1e-9*area, area_roundoff))
                << "P1 transfer does not cover its physical water polygon." << std::endl;
            water_area += covered;
        }
        std::map<Id, std::vector<std::pair<Id, double>>> weights;
        for (const auto& [node, mass] : masses) {
            KRATOS_ERROR_IF_NOT(std::isfinite(mass) && mass > 0.0L)
                << "Invalid physical P1 support." << std::endl;
            for (const auto& [source, entry] : entries.at(node))
                weights[node].emplace_back(source, static_cast<double>(entry/mass));
        }
        mWeights.swap(weights);
        mWaterArea = static_cast<double>(water_area);
        mInitialized = true;
        KRATOS_CATCH("")
    }

    Values Apply(const Sampler& rSource) const
    {
        KRATOS_TRY
        KRATOS_ERROR_IF_NOT(mInitialized) << "Build P1 transfer weights before applying them." << std::endl;
        Values source;
        for (const auto& [polygon, parent, kind] : rSource.GetCells()) {
            for (const auto& [id, x, y, velocity] : parent) {
                KRATOS_ERROR_IF_NOT(std::isfinite(velocity[0]) && std::isfinite(velocity[1]))
                    << "Non-finite fluid velocity at node " << id << std::endl;
                source.emplace(id, velocity);
            }
        }
        Values result;
        for (const auto& [node, row] : mWeights) {
            std::array<long double, 2> value{};
            for (const auto& [source_id, weight] : row) {
                const auto& velocity = source.at(source_id);
                for (std::size_t d = 0; d < 2; ++d) value[d] += weight*static_cast<long double>(velocity[d]);
            }
            const Sampler::VelocityType projected{
                static_cast<double>(value[0]), static_cast<double>(value[1]), 0.0};
            KRATOS_ERROR_IF_NOT(std::isfinite(projected[0]) && std::isfinite(projected[1]))
                << "Non-finite projected velocity at transport node " << node << std::endl;
            result[node] = projected;
        }
        return result;
        KRATOS_CATCH("")
    }

    double GetWaterArea() const { return mWaterArea; }

private:
    struct Triangle {
        std::array<Id, 3> nodes;
        Clipping::Polygon points;
    };
    std::vector<Triangle> mTriangles;
    std::map<std::pair<long, long>, std::vector<std::size_t>> mBins;
    std::map<Id, std::vector<std::pair<Id, double>>> mWeights;
    double mBinWidth = 0.0;
    double mWaterArea = 0.0;
    bool mInitialized = false;

    long Bin(double Coordinate) const { return static_cast<long>(std::floor(Coordinate/mBinWidth)); }

    static std::array<double, 4> Bounds(const Clipping::Polygon& rPolygon)
    {
        KRATOS_ERROR_IF(rPolygon.size() < 3) << "Invalid physical water polygon." << std::endl;
        std::array<double, 4> bounds{rPolygon[0][0], rPolygon[0][1], rPolygon[0][0], rPolygon[0][1]};
        for (const auto& p : rPolygon) {
            for (std::size_t d = 0; d < 2; ++d) {
                bounds[d] = std::min(bounds[d], p[d]);
                bounds[d+2] = std::max(bounds[d+2], p[d]);
            }
        }
        return bounds;
    }

    static std::array<double, 3> Shape(const Clipping::Polygon& rTriangle, const Point& rPoint)
    {
        const long double ax = rTriangle[1][0]-rTriangle[0][0], ay = rTriangle[1][1]-rTriangle[0][1];
        const long double bx = rTriangle[2][0]-rTriangle[0][0], by = rTriangle[2][1]-rTriangle[0][1];
        const long double px = rPoint[0]-rTriangle[0][0], py = rPoint[1]-rTriangle[0][1];
        const long double det = ax*by-ay*bx;
        const long double s = (px*by-py*bx)/det, t = (ax*py-ay*px)/det;
        std::array<double, 3> result{static_cast<double>(1-s-t), static_cast<double>(s), static_cast<double>(t)};
        double sum = 0.0;
        for (auto& value : result) {
            // Clipping at shared edges can leave coordinate-roundoff negatives.
            value = std::max(0.0, value);
            sum += value;
        }
        for (auto& value : result) value /= sum;
        return result;
    }
};

} // namespace Kratos
