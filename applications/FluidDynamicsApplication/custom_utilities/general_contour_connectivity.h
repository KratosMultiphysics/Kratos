// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <vector>

#include "custom_utilities/fixed_solid_polygon_clipping.h"
#include "custom_utilities/general_contour_overlay.h"
#include "includes/element.h"
#include "includes/model_part.h"

namespace Kratos {

/// Indexed polygon-edge adjacency on a Cartesian Q1 grid.
class GeneralContourConnectivity
{
public:
    using Point = std::array<double, 2>;
    using Polygon = std::vector<Point>;
    using Piece = std::tuple<ModelPart::IndexType, Polygon>;
    using Edge = std::array<Point, 2>;
    using Record = std::tuple<std::size_t, std::size_t, Edge>;
    using PhysicalSegment = std::tuple<ModelPart::IndexType, Point, Point>;
    using Connector = std::tuple<ModelPart::IndexType, ModelPart::IndexType, Point, Point>;
    using Triangle = std::array<Point, 3>;
    using TriangleRecord = std::tuple<ModelPart::IndexType, Triangle>;
    static constexpr double MaxParentExtension = 20.0;

    static std::vector<TriangleRecord> PrepareGapTriangles(const ModelPart& rPhase,
        const std::vector<Piece>& rPieces, const std::vector<ModelPart::IndexType>& rParents,
        const std::map<ModelPart::IndexType, double>& rAirAreas, double Tolerance)
    {
        return PrepareGapTrianglesImpl(rPhase, rPieces, rParents, rAirAreas, Tolerance, nullptr);
    }

    /// Triangulate physical cut-cell pieces using explicitly eligible cut parents.
    /// Complete cells remain bulk cells; eligible cut parents are never treated as bulk.
    static std::vector<TriangleRecord> PrepareGapTrianglesWithCutParents(const ModelPart& rPhase,
        const std::vector<Piece>& rPieces, const std::vector<ModelPart::IndexType>& rParents,
        const std::map<ModelPart::IndexType, double>& rAirAreas, double Tolerance,
        const std::set<ModelPart::IndexType>& rEligibleCutParents)
    {
        return PrepareGapTrianglesImpl(rPhase, rPieces, rParents, rAirAreas, Tolerance, &rEligibleCutParents);
    }

private:
    static std::vector<TriangleRecord> PrepareGapTrianglesImpl(const ModelPart& rPhase,
        const std::vector<Piece>& rPieces, const std::vector<ModelPart::IndexType>& rParents,
        const std::map<ModelPart::IndexType, double>& rAirAreas, double Tolerance,
        const std::set<ModelPart::IndexType>* pEligibleCutParents)
    {
        KRATOS_ERROR_IF(rPieces.size()!=rParents.size() || !std::isfinite(Tolerance) || Tolerance<=0.0)
            << "Invalid water gap triangulation input." << std::endl;
        std::vector<TriangleRecord> result;
        for (std::size_t i=0;i<rPieces.size();++i) {
            const auto cell_id=std::get<0>(rPieces[i]), parent_id=rParents[i];
            const auto cell_air=rAirAreas.find(cell_id), parent_air=rAirAreas.find(parent_id);
            KRATOS_ERROR_IF(cell_air==rAirAreas.end() || parent_air==rAirAreas.end() ||
                            !rPhase.HasElement(parent_id)) << "Water piece has no complete water parent." << std::endl;
            KRATOS_ERROR_IF(parent_air->second != 0.0 && pEligibleCutParents == nullptr)
                << "Water piece has no complete water parent." << std::endl;
            KRATOS_ERROR_IF(parent_air->second != 0.0 && pEligibleCutParents != nullptr &&
                pEligibleCutParents->count(parent_id) == 0)
                << "Water piece has no complete or eligible cut water parent." << std::endl;
            if (cell_air->second==0.0) {
                KRATOS_ERROR_IF(parent_id!=cell_id) << "Complete water cell must own its bulk pieces." << std::endl;
                continue;
            }
            const auto& polygon=std::get<1>(rPieces[i]);
            KRATOS_ERROR_IF(polygon.size()<3) << "Gap piece has fewer than three vertices." << std::endl;
            const auto& g=rPhase.GetElement(parent_id).GetGeometry();
            KRATOS_ERROR_IF(g.size()!=4) << "Water parent must be a Q1 element." << std::endl;
            double x0=g[0].X(),x1=x0,y0=g[0].Y(),y1=y0;
            for (const auto& n : g) { x0=std::min(x0,n.X()); x1=std::max(x1,n.X()); y0=std::min(y0,n.Y()); y1=std::max(y1,n.Y()); }
            const double limit=MaxParentExtension*std::max(x1-x0,y1-y0)+Tolerance;
            for (const auto& p : polygon) {
                const double dx=std::max({x0-p[0],0.0,p[0]-x1}),dy=std::max({y0-p[1],0.0,p[1]-y1});
                KRATOS_ERROR_IF(std::hypot(dx,dy)>limit) << "Gap piece exceeds its parent extension bound." << std::endl;
            }
            double signed_area=0.0, accumulated=0.0;
            const auto& a=polygon[0];
            for (std::size_t j=1;j+1<polygon.size();++j) {
                auto b=polygon[j],c=polygon[j+1];
                double det=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
                signed_area+=det;
                if (det==0.0) continue;
                if (det<0.0) { std::swap(b,c); det=-det; }
                accumulated+=0.5*det;
                result.emplace_back(parent_id,Triangle{{a,b,c}});
            }
            const double area=0.5*std::abs(signed_area);
            KRATOS_ERROR_IF(area<=0.0 || std::abs(accumulated-area)>std::max(1e-12*std::max(accumulated,area),Tolerance*Tolerance))
                << "Gap piece cannot be triangulated without overlap." << std::endl;
        }
        return result;
    }

public:
    static std::vector<Connector> FindConnectors(const std::vector<Piece>& rPieces,
        const std::vector<ModelPart::IndexType>& rParents, const std::vector<Record>& rEdges,
        const std::set<ModelPart::IndexType>& rBulkCells, double Tolerance)
    {
        KRATOS_ERROR_IF(rPieces.size()!=rParents.size() || !std::isfinite(Tolerance) || Tolerance<=0.0)
            << "Invalid water connector input." << std::endl;
        std::vector<Connector> result;
        for (const auto& record : rEdges) {
            const auto i=std::get<0>(record), j=std::get<1>(record);
            KRATOS_ERROR_IF(i>=rPieces.size() || j>=rPieces.size()) << "Invalid water adjacency index." << std::endl;
            if (rParents[i]==rParents[j] || (rBulkCells.count(std::get<0>(rPieces[i])) &&
                                             rBulkCells.count(std::get<0>(rPieces[j])))) continue;
            const auto& first=std::get<1>(rPieces[i]); const auto& second=std::get<1>(rPieces[j]);
            KRATOS_ERROR_IF(first.empty() || second.empty()) << "Empty water polygon." << std::endl;
            Point center_a{{0.0,0.0}}, center_b{{0.0,0.0}};
            for (const auto& p : first) { center_a[0]+=p[0]; center_a[1]+=p[1]; }
            for (const auto& p : second) { center_b[0]+=p[0]; center_b[1]+=p[1]; }
            for (std::size_t d=0; d<2; ++d) { center_a[d]/=first.size(); center_b[d]/=second.size(); }
            const auto& edge=std::get<2>(record); const auto& a=edge[0]; const auto& b=edge[1];
            const double dx=b[0]-a[0], dy=b[1]-a[1];
            const double orientation=dy*(center_b[0]-center_a[0])-dx*(center_b[1]-center_a[1]);
            const double scale=std::max({1.0,std::abs(a[0]),std::abs(a[1]),std::abs(b[0]),std::abs(b[1]),
                std::abs(center_a[0]),std::abs(center_a[1]),std::abs(center_b[0]),std::abs(center_b[1])});
            const double roundoff=std::min(Tolerance,16.0*(std::nextafter(scale,
                std::numeric_limits<double>::infinity())-scale));
            KRATOS_ERROR_IF(std::abs(orientation)<=roundoff*std::hypot(dx,dy)) << "Cannot orient water connector." << std::endl;
            result.emplace_back(rParents[i],rParents[j],orientation>0.0 ? a : b,orientation>0.0 ? b : a);
        }
        return result;
    }

    static std::vector<PhysicalSegment> FindPhysicalSegments(
        const std::vector<Point>& rContour, const std::vector<Piece>& rPieces,
        const std::vector<ModelPart::IndexType>& rParents, double Tolerance)
    {
        KRATOS_ERROR_IF(rContour.size() < 2 || rPieces.empty() || rPieces.size() != rParents.size() ||
                        !std::isfinite(Tolerance) || Tolerance <= 0.0)
            << "Invalid general-contour physical-interface input." << std::endl;
        std::vector<PhysicalSegment> result;
        using Interval = std::tuple<double, double, ModelPart::IndexType>;
        using Bin = std::pair<long, long>;
        double xmin=std::numeric_limits<double>::max(), ymin=xmin;
        double xmax=std::numeric_limits<double>::lowest(), ymax=xmax;
        for (const auto& piece : rPieces) for (const auto& point : std::get<1>(piece)) {
            xmin=std::min(xmin,point[0]); xmax=std::max(xmax,point[0]);
            ymin=std::min(ymin,point[1]); ymax=std::max(ymax,point[1]);
        }
        KRATOS_ERROR_IF_NOT(xmin<=xmax && ymin<=ymax) << "No physical water polygons." << std::endl;
        const double count=std::max(1.0,std::sqrt(static_cast<double>(rPieces.size())));
        const double hx=std::max((xmax-xmin)/count, 16.0*std::numeric_limits<double>::epsilon()*std::max(1.0,std::abs(xmax)));
        const double hy=std::max((ymax-ymin)/count, 16.0*std::numeric_limits<double>::epsilon()*std::max(1.0,std::abs(ymax)));
        const auto ix=[&](double x) { return static_cast<long>(std::floor((x-xmin)/hx)); };
        const auto iy=[&](double y) { return static_cast<long>(std::floor((y-ymin)/hy)); };
        std::map<Bin,std::vector<std::size_t>> bins;
        for (std::size_t i=0;i<rPieces.size();++i) {
            const auto& polygon=std::get<1>(rPieces[i]);
            KRATOS_ERROR_IF(polygon.empty()) << "Empty water polygon." << std::endl;
            double x0=polygon[0][0], x1=x0, y0=polygon[0][1], y1=y0;
            for (const auto& p : polygon) { x0=std::min(x0,p[0]); x1=std::max(x1,p[0]); y0=std::min(y0,p[1]); y1=std::max(y1,p[1]); }
            for (long x=ix(x0);x<=ix(x1);++x) for (long y=iy(y0);y<=iy(y1);++y) bins[{x,y}].push_back(i);
        }
        for (std::size_t s=1; s<rContour.size(); ++s) {
            const auto& a = rContour[s-1]; const auto& b = rContour[s];
            const double dx=b[0]-a[0], dy=b[1]-a[1], length=std::hypot(dx,dy);
            KRATOS_ERROR_IF(!std::isfinite(length))
                << "General physical interface contains a non-finite segment." << std::endl;
            // Avoid hiding substantial gaps or overlaps on a short edge.
            const double segment_tolerance = length > 2.0*Tolerance ? Tolerance :
                std::min(Tolerance, FixedSolidPolygonClipping::SegmentCoordinateRoundoff(a, b));
            KRATOS_ERROR_IF(length <= segment_tolerance)
                << "General physical interface contains a degenerate segment." << std::endl;
            const double line_tolerance = segment_tolerance*length;
            std::vector<Interval> intervals;
            std::set<std::size_t> candidates;
            for (long x=ix(std::min(a[0],b[0])-segment_tolerance);x<=ix(std::max(a[0],b[0])+segment_tolerance);++x) {
                for (long y=iy(std::min(a[1],b[1])-segment_tolerance);y<=iy(std::max(a[1],b[1])+segment_tolerance);++y) {
                    const auto it=bins.find({x,y});
                    if (it!=bins.end()) candidates.insert(it->second.begin(),it->second.end());
                }
            }
            for (const auto i : candidates) {
                const auto& polygon=std::get<1>(rPieces[i]);
                for (std::size_t k=0; k<polygon.size(); ++k) {
                    const auto& c=polygon[k]; const auto& d=polygon[(k+1)%polygon.size()];
                    if (std::abs(dx*(c[1]-a[1])-dy*(c[0]-a[0]))>line_tolerance ||
                        std::abs(dx*(d[1]-a[1])-dy*(d[0]-a[0]))>line_tolerance) continue;
                    const double tc=((c[0]-a[0])*dx+(c[1]-a[1])*dy)/(length*length);
                    const double td=((d[0]-a[0])*dx+(d[1]-a[1])*dy)/(length*length);
                    const double lo=std::max(0.0,std::min(tc,td)), hi=std::min(1.0,std::max(tc,td));
                    if ((hi-lo)*length>segment_tolerance) intervals.emplace_back(lo,hi,rParents[i]);
                }
            }
            std::sort(intervals.begin(),intervals.end());
            std::vector<Interval> merged;
            for (const auto& interval : intervals) {
                if (!merged.empty() && std::get<0>(interval)<=std::get<1>(merged.back()) &&
                    std::get<2>(interval)==std::get<2>(merged.back()))
                    std::get<1>(merged.back())=std::max(std::get<1>(merged.back()),std::get<1>(interval));
                else merged.push_back(interval);
            }
            double covered=0.0;
            for (std::size_t k=0; k<merged.size(); ++k) {
                double lo=std::get<0>(merged[k]), hi=std::get<1>(merged[k]);
                KRATOS_ERROR_IF((lo-covered)*length>segment_tolerance) << "Uncovered physical water interface near (" << a[0] << ", " << a[1] << ")" << std::endl;
                KRATOS_ERROR_IF((covered-lo)*length>segment_tolerance) << "Overlapping water support at physical interface near (" << a[0] << ", " << a[1] << ")" << std::endl;
                lo=covered;
                if (k+1==merged.size() && (1.0-hi)*length<=segment_tolerance) hi=1.0;
                if (hi>lo) result.emplace_back(std::get<2>(merged[k]),
                    hi == 1.0 ? b : Point{{a[0]+hi*dx,a[1]+hi*dy}},
                    lo == 0.0 ? a : Point{{a[0]+lo*dx,a[1]+lo*dy}});
                covered=std::max(covered,hi);
            }
            KRATOS_ERROR_IF((1.0-covered)*length>segment_tolerance) << "Uncovered physical water interface near (" << b[0] << ", " << b[1] << ")" << std::endl;
        }
        return result;
    }

    static std::vector<Record> FindSharedEdges(
        const ModelPart& rPhase, const std::vector<Piece>& rPieces, double Tolerance)
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(Tolerance) && Tolerance > 0.0)
            << "General-contour tolerance must be finite and positive." << std::endl;
        std::vector<double> xs, ys;
        for (const auto& r_node : rPhase.Nodes()) { xs.push_back(r_node.X()); ys.push_back(r_node.Y()); }
        std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
        std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        KRATOS_ERROR_IF(xs.size() < 2 || ys.size() < 2) << "Cartesian grid is empty." << std::endl;
        std::map<ModelPart::IndexType, std::array<double, 4>> bounds;
        std::map<ModelPart::IndexType, std::array<std::size_t, 2>> indices;
        for (const auto& r_element : rPhase.Elements()) {
            const auto& g = r_element.GetGeometry();
            KRATOS_ERROR_IF(g.size() != 4) << "General-contour connectivity requires Q1 cells." << std::endl;
            double xmin = g[0].X(), xmax = xmin, ymin = g[0].Y(), ymax = ymin;
            for (const auto& n : g) {
                xmin = std::min(xmin, n.X()); xmax = std::max(xmax, n.X());
                ymin = std::min(ymin, n.Y()); ymax = std::max(ymax, n.Y());
            }
            const auto ix = std::lower_bound(xs.begin(), xs.end(), xmin)-xs.begin();
            const auto iy = std::lower_bound(ys.begin(), ys.end(), ymin)-ys.begin();
            KRATOS_ERROR_IF(ix+1 >= xs.size() || iy+1 >= ys.size() || xs[ix+1] != xmax || ys[iy+1] != ymax)
                << "General-contour connectivity requires adjacent Cartesian grid rows." << std::endl;
            bounds[r_element.Id()] = {xmin, xmax, ymin, ymax};
            indices[r_element.Id()] = {static_cast<std::size_t>(ix), static_cast<std::size_t>(iy)};
        }
        return FindSharedEdgesOnGrid(rPieces, Tolerance,
            [&indices](Id id) -> const auto& {
                const auto it = indices.find(id);
                KRATOS_ERROR_IF(it == indices.end()) << "Overlay piece refers to an unknown fluid cell." << std::endl;
                return it->second;
            },
            [&bounds](Id id) -> const auto& { return bounds.at(id); });
    }

private:
    using Id = ModelPart::IndexType;

    template<class TIndices, class TBounds>
    static std::vector<Record> FindSharedEdgesOnGrid(
        const std::vector<Piece>& rPieces, double Tolerance,
        TIndices GetIndices, TBounds GetBounds)
    {
        using GridKey = std::pair<long, long>;
        std::map<GridKey, std::vector<std::size_t>> bins;
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const auto id = std::get<0>(rPieces[i]);
            const auto& r_grid = GetIndices(id);
            bins[{static_cast<long>(r_grid[0]), static_cast<long>(r_grid[1])}].push_back(i);
        }
        std::vector<Record> result;
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const auto id = std::get<0>(rPieces[i]);
            const auto& r_grid = GetIndices(id);
            const auto aabb = GetBounds(id);
            std::set<std::size_t> candidates;
            for (long di = -1; di <= 1; ++di) for (long dj = -1; dj <= 1; ++dj) {
                const auto it = bins.find({static_cast<long>(r_grid[0])+di, static_cast<long>(r_grid[1])+dj});
                if (it != bins.end()) for (auto j : it->second) if (j > i) candidates.insert(j);
            }
            for (const auto j : candidates) {
                const auto other = GetBounds(std::get<0>(rPieces[j]));
                if (aabb[1] < other[0]-Tolerance || other[1] < aabb[0]-Tolerance ||
                    aabb[3] < other[2]-Tolerance || other[3] < aabb[2]-Tolerance) continue;
                const auto& first = std::get<1>(rPieces[i]);
                const auto& second = std::get<1>(rPieces[j]);
                for (std::size_t k = 0; k < first.size(); ++k) {
                    const auto& a = first[k]; const auto& b = first[(k+1)%first.size()];
                    const double dx = b[0]-a[0], dy = b[1]-a[1], length = std::hypot(dx, dy);
                    if (length == 0.0) continue;
                    for (std::size_t l = 0; l < second.size(); ++l) {
                        const auto& c = second[l]; const auto& d = second[(l+1)%second.size()];
                        const double scale = std::max({1.0, std::abs(a[0]), std::abs(a[1]), std::abs(b[0]),
                            std::abs(b[1]), std::abs(c[0]), std::abs(c[1]), std::abs(d[0]), std::abs(d[1])});
                        const double roundoff = std::min(Tolerance, 16.0*(std::nextafter(scale,
                            std::numeric_limits<double>::infinity())-scale));
                        if (std::abs(dx*(c[1]-a[1])-dy*(c[0]-a[0])) > roundoff*length ||
                            std::abs(dx*(d[1]-a[1])-dy*(d[0]-a[0])) > roundoff*length) continue;
                        const double tc = ((c[0]-a[0])*dx+(c[1]-a[1])*dy)/(length*length);
                        const double td = ((d[0]-a[0])*dx+(d[1]-a[1])*dy)/(length*length);
                        const double lo = std::max(0.0, std::min(tc, td)), hi = std::min(1.0, std::max(tc, td));
                        if ((hi-lo)*length > roundoff)
                            result.emplace_back(i, j, Edge{{Point{{a[0]+lo*dx, a[1]+lo*dy}},
                                                         Point{{a[0]+hi*dx, a[1]+hi*dy}}}});
                    }
                }
            }
        }
        return result;
    }

public:
    static std::vector<Record> FindSharedEdgesOnTopology(
        const GeneralContourOverlay::MeshTopology& rTopology, const std::vector<Piece>& rPieces)
    {
        if (!rTopology.HasSameConnectivityAxes) {
            return FindSharedEdges(rTopology.mrFluid, rPieces, rTopology.mTolerance);
        }
        return FindSharedEdgesOnGrid(rPieces, rTopology.mTolerance,
            [&rTopology](Id id) -> const auto& { return rTopology.Cells.at(id).indices; },
            [&rTopology](Id id) {
                const auto& r_cell = rTopology.Cells.at(id);
                return std::array<double, 4>{r_cell.xmin, r_cell.xmax, r_cell.ymin, r_cell.ymax};
            });
    }

    /// Assign bounded complete parents, optionally allowing disconnected fallback.
    static std::vector<ModelPart::IndexType> AssignParents(
        const ModelPart& rPhase, const std::vector<Piece>& rPieces,
        const std::map<ModelPart::IndexType, double>& rAirAreas,
        const std::vector<Record>& rEdges, double Tolerance, bool AllowDisconnected = true,
        bool RequireWallAdjacent = true)
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(Tolerance) && Tolerance > 0.0)
            << "General-contour tolerance must be finite and positive." << std::endl;
        using Cell = GeneralContourOverlay::MeshTopology::Cell;
        std::map<ModelPart::IndexType, Cell> cells;
        double xmin = std::numeric_limits<double>::max(), xmax = std::numeric_limits<double>::lowest();
        double ymin = xmin, ymax = xmax;
        for (const auto& node : rPhase.Nodes()) {
            xmin = std::min(xmin, node.X()); xmax = std::max(xmax, node.X());
            ymin = std::min(ymin, node.Y()); ymax = std::max(ymax, node.Y());
        }
        for (const auto& element : rPhase.Elements()) {
            const auto& g = element.GetGeometry();
            KRATOS_ERROR_IF(g.size() != 4) << "Water parents must be Q1 cells." << std::endl;
            Cell cell{g[0].X(), g[0].X(), g[0].Y(), g[0].Y(), 0.0, {}};
            for (const auto& n : g) {
                cell.xmin = std::min(cell.xmin, n.X()); cell.xmax = std::max(cell.xmax, n.X());
                cell.ymin = std::min(cell.ymin, n.Y()); cell.ymax = std::max(cell.ymax, n.Y());
            }
            cell.h = std::max(cell.xmax-cell.xmin, cell.ymax-cell.ymin);
            cells[element.Id()] = cell;
        }
        return AssignParentsOnGrid(rPieces, rAirAreas, rEdges, Tolerance, AllowDisconnected,
                                   RequireWallAdjacent, cells, {xmin, xmax, ymin, ymax});
    }

    /// Keep support and adjacency native until the complete water ownership is available.
    static auto BuildWaterOwnership(const GeneralContourOverlay::MeshTopology& rTopology)
    {
        const double tolerance = rTopology.mTolerance;
        auto [polygons, water_areas, air_areas, cell_areas, water_area, tank_area, snapped, area_change] =
            GeneralContourOverlay::BuildOnTopology(rTopology);
        std::vector<Piece> pieces;
        std::set<Id> bulk_cells;
        for (auto& [cell_id, r_polygons] : polygons) {
            if (air_areas.at(cell_id) == 0.0) {
                bulk_cells.insert(cell_id);
            }
            for (auto& r_polygon : r_polygons) {
                pieces.emplace_back(cell_id, std::move(r_polygon));
            }
        }
        auto edges = FindSharedEdgesOnTopology(rTopology, pieces);
        auto parents = AssignParentsOnGrid(pieces, air_areas, edges, tolerance, true, true,
                                           rTopology.Cells, rTopology.DomainBounds);
        auto triangles = PrepareGapTriangles(rTopology.mrFluid, pieces, parents, air_areas, tolerance);
        auto connectors = FindConnectors(pieces, parents, edges, bulk_cells, tolerance);
        return std::make_tuple(std::move(pieces), std::move(parents), std::move(edges),
            std::move(bulk_cells), std::move(triangles), std::move(connectors),
            std::move(water_areas), std::move(air_areas), std::move(cell_areas),
            water_area, tank_area, snapped, area_change);
    }

private:
    static std::vector<Id> AssignParentsOnGrid(
        const std::vector<Piece>& rPieces, const std::map<Id, double>& rAirAreas,
        const std::vector<Record>& rEdges, double Tolerance, bool AllowDisconnected,
        bool RequireWallAdjacent, const std::map<Id, GeneralContourOverlay::MeshTopology::Cell>& cells,
        const std::array<double, 4>& rDomainBounds)
    {
        const auto& [xmin, xmax, ymin, ymax] = rDomainBounds;
        std::vector<std::size_t> representative(rPieces.size());
        for (std::size_t i = 0; i < representative.size(); ++i) representative[i] = i;
        const auto find = [&](std::size_t i) {
            while (representative[i] != i) i = representative[i];
            return i;
        };
        for (const auto& edge : rEdges) {
            const auto i = std::get<0>(edge), j = std::get<1>(edge);
            KRATOS_ERROR_IF(i >= rPieces.size() || j >= rPieces.size()) << "Invalid water adjacency index." << std::endl;
            const auto a = find(i), b = find(j);
            if (a != b) representative[b] = a;
        }
        std::map<std::size_t, std::set<ModelPart::IndexType>> component_parents;
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const auto id = std::get<0>(rPieces[i]);
            const auto air = rAirAreas.find(id);
            KRATOS_ERROR_IF(air == rAirAreas.end() || cells.find(id) == cells.end())
                << "Overlay piece refers to an unknown fluid cell." << std::endl;
            if (air->second == 0.0) component_parents[find(i)].insert(id);
        }
        KRATOS_ERROR_IF(component_parents.empty()) << "No complete water parent cells; refine the fluid mesh." << std::endl;
        double bin_width=0.0;
        for (const auto& item : cells) bin_width=std::max(bin_width,item.second.h);
        KRATOS_ERROR_IF_NOT(bin_width>0.0) << "Water parent mesh has zero cell width." << std::endl;
        using ParentBin = std::pair<long,long>;
        std::map<ParentBin,std::set<ModelPart::IndexType>> parent_bins;
        const auto bin=[&](double value) { return static_cast<long>(std::floor(value/bin_width)); };
        for (const auto& component : component_parents) for (const auto id : component.second) {
            const auto& c=cells.at(id);
            parent_bins[{bin((c.xmin+c.xmax)/2),bin((c.ymin+c.ymax)/2)}].insert(id);
        }
        std::vector<ModelPart::IndexType> owners;
        owners.reserve(rPieces.size());
        struct DisconnectedFallback {
            std::size_t count = 0;
            double x = 0.0;
            double y = 0.0;
            ModelPart::IndexType parent = 0;
            double max_ratio = 0.0;
        };
        std::map<std::size_t, DisconnectedFallback> disconnected_fallbacks;
        for (std::size_t i = 0; i < rPieces.size(); ++i) {
            const auto id = std::get<0>(rPieces[i]);
            if (rAirAreas.at(id) == 0.0) { owners.push_back(id); continue; }
            const auto& polygon = std::get<1>(rPieces[i]);
            KRATOS_ERROR_IF(polygon.empty()) << "Empty water overlay piece." << std::endl;
            double x = 0.0, y = 0.0;
            bool left = false, right = false, bottom = false, top = false;
            for (const auto& p : polygon) {
                x += p[0]; y += p[1];
                left |= std::abs(p[0]-xmin) <= Tolerance; right |= std::abs(p[0]-xmax) <= Tolerance;
                bottom |= std::abs(p[1]-ymin) <= Tolerance; top |= std::abs(p[1]-ymax) <= Tolerance;
            }
            x /= polygon.size(); y /= polygon.size();
            double best = std::numeric_limits<double>::max();
            double best_center = std::numeric_limits<double>::max();
            ModelPart::IndexType best_id = 0;
            const auto it = component_parents.find(find(i));
            const bool disconnected = it == component_parents.end() || it->second.empty();
            KRATOS_ERROR_IF(disconnected && !AllowDisconnected)
                << "Water piece at (" << x << ", " << y
                << ") has no complete parent in its connected water component." << std::endl;
            std::set<ModelPart::IndexType> local_candidates;
            // Any admissible piece vertex is within MaxParentExtension*h of
            // its parent; its centroid can be a further half diagonal from
            // the parent center. One extra bin width covers that offset.
            const double radius=(MaxParentExtension+1.0)*bin_width+Tolerance;
            for (long bx=bin(x-radius);bx<=bin(x+radius);++bx) {
                for (long by=bin(y-radius);by<=bin(y+radius);++by) {
                    const auto found=parent_bins.find({bx,by});
                    if (found!=parent_bins.end()) local_candidates.insert(found->second.begin(),found->second.end());
                }
            }
            for (const auto candidate : local_candidates) {
                if (!disconnected && !it->second.count(candidate)) continue;
                const auto& c = cells.at(candidate);
                if (RequireWallAdjacent && ((left && std::abs(c.xmin-xmin) > Tolerance) || (right && std::abs(c.xmax-xmax) > Tolerance) ||
                    (bottom && std::abs(c.ymin-ymin) > Tolerance) || (top && std::abs(c.ymax-ymax) > Tolerance))) continue;
                double maximum_distance = 0.0;
                for (const auto& p : polygon) {
                    const double dx = std::max({c.xmin-p[0], 0.0, p[0]-c.xmax});
                    const double dy = std::max({c.ymin-p[1], 0.0, p[1]-c.ymax});
                    maximum_distance = std::max(maximum_distance, std::hypot(dx, dy));
                }
                if (maximum_distance > MaxParentExtension*c.h+Tolerance) continue;
                const double center_distance = std::hypot(std::max({c.xmin-x, 0.0, x-c.xmax}),
                                                          std::max({c.ymin-y, 0.0, y-c.ymax}));
                if (maximum_distance < best || (maximum_distance == best &&
                    (center_distance < best_center || (center_distance == best_center &&
                     (best_id == 0 || candidate < best_id))))) {
                    best = maximum_distance; best_center = center_distance; best_id = candidate;
                }
            }
            if (best_id == 0) {
                if (it == component_parents.end() || it->second.empty()) {
                    KRATOS_ERROR << "Water piece at (" << x << ", " << y
                        << ") has no complete parent in its connected water component and no wall-compatible "
                        << "complete parent within " << MaxParentExtension << " cell widths; refine the mesh "
                        << "or use a wall-compatible cut-cell formulation." << std::endl;
                }
                ModelPart::IndexType nearest_id = 0;
                double nearest_ratio = std::numeric_limits<double>::max();
                double nearest_distance = std::numeric_limits<double>::max();
                for (const auto candidate : it->second) {
                    const auto& c = cells.at(candidate);
                    if (RequireWallAdjacent && ((left && std::abs(c.xmin-xmin) > Tolerance) || (right && std::abs(c.xmax-xmax) > Tolerance) ||
                        (bottom && std::abs(c.ymin-ymin) > Tolerance) || (top && std::abs(c.ymax-ymax) > Tolerance))) continue;
                    double distance = 0.0;
                    for (const auto& p : polygon) {
                        distance = std::max(distance, std::hypot(std::max({c.xmin-p[0], 0.0, p[0]-c.xmax}),
                                                                 std::max({c.ymin-p[1], 0.0, p[1]-c.ymax})));
                    }
                    const double ratio = distance/c.h;
                    if (ratio < nearest_ratio || (ratio == nearest_ratio && candidate < nearest_id)) {
                        nearest_id = candidate; nearest_ratio = ratio; nearest_distance = distance;
                    }
                }
                if (nearest_id == 0) {
                    KRATOS_ERROR << "Connected water component for piece at (" << x << ", " << y
                        << ") has " << it->second.size() << " complete parents, but none touches all required walls; "
                        << "refine the mesh or use a wall-compatible cut-cell formulation." << std::endl;
                }
                KRATOS_ERROR << "No connected water parent within " << MaxParentExtension << " cell widths for piece at (" << x << ", " << y
                    << "); nearest wall-compatible parent " << nearest_id << " requires extrapolation "
                    << nearest_distance << " (" << nearest_ratio << " cell widths); component has "
                    << it->second.size() << " complete parents. Refine the mesh or use a cut-cell formulation "
                    << "with suitable stabilization; increasing the extrapolation limit requires a stability study." << std::endl;
            }
            const double ratio = best / cells.at(best_id).h;
            if (disconnected) {
                auto& r_fallback = disconnected_fallbacks[find(i)];
                if (r_fallback.count == 0) {
                    r_fallback.x = x;
                    r_fallback.y = y;
                    r_fallback.parent = best_id;
                }
                ++r_fallback.count;
                r_fallback.max_ratio = std::max(r_fallback.max_ratio, ratio);
            } else if (ratio > 3.0) {
                KRATOS_WARNING("GeneralContourConnectivity")
                    << "Water piece at (" << x << ", " << y << ") uses parent " << best_id
                    << " with maximum extrapolation " << ratio << " fluid-cell widths (limit "
                    << MaxParentExtension << ")." << std::endl;
            }
            owners.push_back(best_id);
        }
        for (const auto& r_item : disconnected_fallbacks) {
            const auto& r_fallback = r_item.second;
            KRATOS_WARNING("GeneralContourConnectivity")
                << "Disconnected water component near (" << r_fallback.x << ", " << r_fallback.y
                << ") has no complete parent; " << r_fallback.count
                << " piece(s) use nearest wall-compatible parents from other water components "
                << "(first parent " << r_fallback.parent << ", maximum extrapolation "
                << r_fallback.max_ratio << " cell widths). This couples disconnected water regions numerically."
                << std::endl;
        }
        return owners;
    }
};
} // namespace Kratos
