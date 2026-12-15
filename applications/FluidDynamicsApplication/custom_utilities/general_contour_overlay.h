// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "includes/element.h"
#include "includes/model_part.h"
#include "includes/variables.h"
#include "custom_utilities/fixed_solid_polygon_clipping.h"

namespace Kratos {

/// Clip the negative P1 level-set region into Cartesian Q1 fluid cells.
class GeneralContourOverlay
{
public:
    using Id = ModelPart::IndexType;
    using Point = std::array<double, 2>;
    using Polygon = std::vector<Point>;
    using Polygons = std::vector<Polygon>;
    using Result = std::tuple<std::map<Id, Polygons>, std::map<Id, double>, std::map<Id, double>,
                              std::map<Id, double>, double, double, std::size_t, double>;

    /// Fixed geometry for a fluid patch and a level-set mesh. Only DISTANCE may change.
    class MeshTopology
    {
    public:
        struct Cell {
            double xmin, xmax, ymin, ymax, h;
            std::array<std::size_t, 2> indices;
        };

        MeshTopology(const ModelPart& rFluid, const ModelPart& rLevelSet, double Tolerance,
                     const FixedSolidPolygonClipping::Polygons& rExcludedSolids = {},
                     bool FluidBodyFitted = false,
                     const FixedSolidPolygonClipping::Polygons& rSolids = {})
            : mrFluid(rFluid), mrLevelSet(rLevelSet), mTolerance(Tolerance), Solids(rSolids)
        {
            KRATOS_ERROR_IF_NOT(std::isfinite(Tolerance) && Tolerance > 0.0) << "Invalid overlay tolerance." << std::endl;
            KRATOS_ERROR_IF(rFluid.NumberOfElements() == 0 || rLevelSet.NumberOfElements() == 0)
                << "Overlay requires fluid cells and level-set triangles." << std::endl;
            FixedSolidPolygonClipping::ValidateDisjoint(rExcludedSolids);
            std::vector<double> xs, ys;
            for (const auto& element : rFluid.Elements()) for (const auto& node : element.GetGeometry()) {
                xs.push_back(node.X()); ys.push_back(node.Y());
            }
            std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
            std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
            KRATOS_ERROR_IF(xs.size() < 2 || ys.size() < 2) << "Fluid patch must span a Cartesian grid." << std::endl;
            std::map<std::pair<std::size_t, std::size_t>, Id> grid;
            std::map<Id, Polygons> coverage_pieces;
            std::map<Id, double> covered;
            for (const auto& element : rFluid.Elements()) {
                const auto& g = element.GetGeometry();
                KRATOS_ERROR_IF(g.size() != 4) << "Fluid overlay requires Q1 quadrilateral cells." << std::endl;
                double x0 = g[0].X(), x1 = x0, y0 = g[0].Y(), y1 = y0;
                std::set<Point> corners;
                for (const auto& node : g) {
                    x0 = std::min(x0, node.X()); x1 = std::max(x1, node.X());
                    y0 = std::min(y0, node.Y()); y1 = std::max(y1, node.Y());
                    corners.insert({node.X(), node.Y()});
                }
                const auto i = static_cast<std::size_t>(std::lower_bound(xs.begin(), xs.end(), x0)-xs.begin());
                const auto j = static_cast<std::size_t>(std::lower_bound(ys.begin(), ys.end(), y0)-ys.begin());
                const std::set<Point> expected{{x0,y0},{x1,y0},{x1,y1},{x0,y1}};
                KRATOS_ERROR_IF(x0 == x1 || y0 == y1 || i+1 >= xs.size() || j+1 >= ys.size() ||
                                xs[i+1] != x1 || ys[j+1] != y1 || corners != expected || !grid.emplace(std::make_pair(i,j),element.Id()).second)
                    << "Fluid cell " << element.Id() << " is not a unique Cartesian Q1 cell." << std::endl;
                Cells.emplace(element.Id(), Cell{x0, x1, y0, y1, std::max(x1-x0, y1-y0), {i, j}});
                coverage_pieces[element.Id()] = {};
                covered[element.Id()] = 0.0;
            }
            if (!FluidBodyFitted) {
                KRATOS_ERROR_IF(grid.size() != (xs.size()-1)*(ys.size()-1)) << "Fluid patch must be a complete Cartesian grid." << std::endl;
            } else {
                KRATOS_ERROR_IF(rExcludedSolids.empty()) << "A body-fitted fluid patch requires fixed solids." << std::endl;
                for (std::size_t i = 0; i+1 < xs.size(); ++i) for (std::size_t j = 0; j+1 < ys.size(); ++j) {
                    FixedSolidPolygonClipping::Polygons physical{{{xs[i],ys[j]}, {xs[i+1],ys[j]},
                                                                  {xs[i+1],ys[j+1]}, {xs[i],ys[j+1]}}};
                    for (const auto& r_solid : rExcludedSolids) physical = FixedSolidPolygonClipping::Subtract(physical, r_solid);
                    double fluid_area = 0.0;
                    for (const auto& r_piece : physical) fluid_area += FixedSolidPolygonClipping::Area(r_piece);
                    const double cell_area = (xs[i+1]-xs[i])*(ys[j+1]-ys[j]);
                    const double area_tolerance = std::max(1e-12*cell_area, 100*Tolerance*Tolerance);
                    const bool present = grid.count({i,j}) != 0;
                    KRATOS_ERROR_IF(present && std::abs(fluid_area-cell_area) > area_tolerance)
                        << "Body-fitted fluid cell overlaps a fixed solid." << std::endl;
                    KRATOS_ERROR_IF(!present && fluid_area > area_tolerance)
                        << "Body-fitted fluid patch is missing a physical cell." << std::endl;
                }
            }
            for (const auto& element : rLevelSet.Elements()) {
                const auto& g = element.GetGeometry();
                KRATOS_ERROR_IF(g.size() != 3) << "Level-set overlay requires P1 triangles." << std::endl;
                for (const auto& node : g) {
                    KRATOS_ERROR_IF_NOT(std::isfinite(node.X()) && std::isfinite(node.Y()))
                        << "Level-set coordinates must be finite." << std::endl;
                }
                auto& r_targets = LevelSetCells.emplace_back(element.Id(), std::vector<Id>{}).second;
                Polygon whole{{g[0].X(), g[0].Y()}, {g[1].X(), g[1].Y()}, {g[2].X(), g[2].Y()}};
                KRATOS_ERROR_IF(Area(whole) == 0.0) << "Degenerate level-set triangle " << element.Id() << std::endl;
                if (!rExcludedSolids.empty()) {
                    FixedSolidPolygonClipping::Polygons physical{whole};
                    for (const auto& solid : rExcludedSolids) physical = FixedSolidPolygonClipping::Subtract(physical, solid);
                    double physical_area = 0.0;
                    for (const auto& piece : physical) physical_area += FixedSolidPolygonClipping::Area(piece);
                    const double triangle_area = Area(whole);
                    KRATOS_ERROR_IF(triangle_area-physical_area > std::max(1e-12*triangle_area,100*Tolerance*Tolerance))
                        << "Body-fitted level-set element " << element.Id() << " overlaps a fixed solid." << std::endl;
                }
                double x0 = whole[0][0], x1 = x0, y0 = whole[0][1], y1 = y0;
                for (const auto& p : whole) { x0=std::min(x0,p[0]); x1=std::max(x1,p[0]); y0=std::min(y0,p[1]); y1=std::max(y1,p[1]); }
                KRATOS_ERROR_IF(x0 < xs.front()-Tolerance || x1 > xs.back()+Tolerance || y0 < ys.front()-Tolerance || y1 > ys.back()+Tolerance)
                    << "Level-set triangle " << element.Id() << " extends outside the fluid patch." << std::endl;
                const auto first_x = std::max<std::ptrdiff_t>(0, std::upper_bound(xs.begin(),xs.end(),x0)-xs.begin()-1);
                const auto last_x = std::min<std::ptrdiff_t>(xs.size()-2, std::lower_bound(xs.begin(),xs.end(),x1)-xs.begin());
                const auto first_y = std::max<std::ptrdiff_t>(0, std::upper_bound(ys.begin(),ys.end(),y0)-ys.begin()-1);
                const auto last_y = std::min<std::ptrdiff_t>(ys.size()-2, std::lower_bound(ys.begin(),ys.end(),y1)-ys.begin());
                for (auto i=first_x; i<=last_x; ++i) for (auto j=first_y; j<=last_y; ++j) {
                    const auto cell = grid.find({static_cast<std::size_t>(i),static_cast<std::size_t>(j)});
                    if (cell == grid.end()) continue;
                    const Id id = cell->second;
                    r_targets.push_back(id);
                    auto full = ClipToCell(whole, Cells.at(id));
                    const double full_area = Area(full);
                    if (full_area > 0.0) {
                        covered[id] += full_area;
                        coverage_pieces[id].push_back(std::move(full));
                    }
                }
            }
            for (const auto& [id, r_cell] : Cells) {
                const double cell_area = (r_cell.xmax-r_cell.xmin)*(r_cell.ymax-r_cell.ymin);
                const double area_tolerance=std::max(1e-12*cell_area,100*Tolerance*Tolerance);
                const auto& full=coverage_pieces.at(id);
                for (std::size_t i=0;i<full.size();++i) {
                    for (std::size_t j=i+1;j<full.size();++j) {
                        KRATOS_ERROR_IF(Overlap(full[i],full[j])>area_tolerance)
                            << "Overlapping level-set triangles in fluid cell " << id << std::endl;
                    }
                }
                double expected_area = cell_area;
                if (!rExcludedSolids.empty()) {
                    const auto& geometry = rFluid.GetElement(id).GetGeometry();
                    FixedSolidPolygonClipping::Polygon cell;
                    for (const auto& node : geometry) cell.push_back({node.X(), node.Y()});
                    FixedSolidPolygonClipping::Polygons pieces{cell};
                    for (const auto& solid : rExcludedSolids) pieces = FixedSolidPolygonClipping::Subtract(pieces, solid);
                    expected_area = 0.0;
                    for (const auto& piece : pieces) expected_area += FixedSolidPolygonClipping::Area(piece);
                }
                KRATOS_ERROR_IF(std::abs(covered.at(id)-expected_area)>area_tolerance)
                    << "Level-set mesh does not cover the expected physical fluid area in cell " << id << "." << std::endl;
                CellAreas[id] = cell_area;
                PhysicalAreas[id] = expected_area;
            }
            TankArea = (xs.back()-xs.front())*(ys.back()-ys.front());
            // Parent assignment measures the tank extent over the phase nodes.
            std::vector<double> node_xs, node_ys;
            for (const auto& r_node : rFluid.Nodes()) {
                node_xs.push_back(r_node.X());
                node_ys.push_back(r_node.Y());
            }
            KRATOS_ERROR_IF(node_xs.empty()) << "Fluid patch has no nodes." << std::endl;
            std::sort(node_xs.begin(), node_xs.end());
            std::sort(node_ys.begin(), node_ys.end());
            node_xs.erase(std::unique(node_xs.begin(), node_xs.end()), node_xs.end());
            node_ys.erase(std::unique(node_ys.begin(), node_ys.end()), node_ys.end());
            DomainBounds = {node_xs.front(), node_xs.back(), node_ys.front(), node_ys.back()};
            HasSameConnectivityAxes = node_xs == xs && node_ys == ys;
            if (rSolids != rExcludedSolids) {
                FixedSolidPolygonClipping::ValidateDisjoint(rSolids);
            }
            for (const auto& r_solid : rSolids) {
                for (const auto& r_point : r_solid) {
                    KRATOS_ERROR_IF(r_point[0] < DomainBounds[0] || r_point[0] > DomainBounds[1] ||
                                    r_point[1] < DomainBounds[2] || r_point[1] > DomainBounds[3])
                        << "Solid polygon extends outside the tank." << std::endl;
                }
                SolidArea += FixedSolidPolygonClipping::Area(r_solid);
            }
            if (!rSolids.empty()) {
                for (const auto& [id, r_cell] : Cells) {
                    const Polygon polygon{{r_cell.xmin, r_cell.ymin}, {r_cell.xmax, r_cell.ymin},
                                          {r_cell.xmax, r_cell.ymax}, {r_cell.xmin, r_cell.ymax}};
                    for (const auto& r_solid : rSolids) {
                        if (FixedSolidPolygonClipping::HasPositiveAreaIntersection(polygon, r_solid)) {
                            SolidCells.insert(id);
                            break;
                        }
                    }
                }
            }
        }

        bool Matches(const ModelPart& rFluid, const ModelPart& rLevelSet, double Tolerance) const
        {
            return &mrFluid == &rFluid && &mrLevelSet == &rLevelSet && mTolerance == Tolerance &&
                   Cells.size() == rFluid.NumberOfElements() &&
                   LevelSetCells.size() == rLevelSet.NumberOfElements();
        }

        const ModelPart& mrFluid;
        const ModelPart& mrLevelSet;
        const double mTolerance;
        std::map<Id, Cell> Cells;
        std::vector<std::pair<Id, std::vector<Id>>> LevelSetCells;
        std::map<Id, double> CellAreas, PhysicalAreas;
        std::array<double, 4> DomainBounds{};
        double TankArea = 0.0;
        bool HasSameConnectivityAxes = false;
        const FixedSolidPolygonClipping::Polygons Solids;
        std::set<Id> SolidCells;
        double SolidArea = 0.0;
    };

    static Result Build(const ModelPart& rFluid, const ModelPart& rLevelSet, double Tolerance,
                        bool PositivePhase = false, const FixedSolidPolygonClipping::Polygons& rExcludedSolids = {},
                        bool FluidBodyFitted = false)
    {
        const MeshTopology topology(rFluid, rLevelSet, Tolerance, rExcludedSolids, FluidBodyFitted);
        return BuildOnTopology(topology, PositivePhase);
    }

    static Result BuildOnTopology(const MeshTopology& rTopology, bool PositivePhase = false,
                                  bool UseContourZeroTolerance = false,
                                  std::map<Id, Polygons>* pOppositePieces = nullptr)
    {
        const double tolerance = rTopology.mTolerance;
        std::map<Id, Polygons> pieces;
        std::map<Id, double> water_areas, air_areas;
        for (const auto& [id, area] : rTopology.CellAreas) {
            pieces[id] = {};
            water_areas[id] = air_areas[id] = 0.0;
            if (pOppositePieces) {
                (*pOppositePieces)[id] = {};
            }
        }
        long double independent_area = 0.0L, raw_area = 0.0L, opposite_area = 0.0L;
        std::set<Id> snapped_nodes;
        for (const auto& [element_id, target_ids] : rTopology.LevelSetCells) {
            const auto& g = rTopology.mrLevelSet.GetElement(element_id).GetGeometry();
            std::array<double, 3> raw_distances{};
            std::vector<Vertex> vertices;
            vertices.reserve(3);
            bool triangle_snapped = false;
            for (const auto& node : g) {
                const double phi = (PositivePhase ? -1.0 : 1.0) * node.FastGetSolutionStepValue(DISTANCE);
                KRATOS_ERROR_IF_NOT(std::isfinite(phi))
                    << "Level-set distances must be finite." << std::endl;
                raw_distances[vertices.size()] = phi;
                double zero_tolerance = tolerance;
                if (!UseContourZeroTolerance) {
                    const double scale = std::max({std::abs(node.X()), std::abs(node.Y()), std::abs(phi), 1.0});
                    zero_tolerance = 16.0*(std::nextafter(scale,std::numeric_limits<double>::infinity())-scale);
                }
                const bool snap = phi != 0.0 && std::abs(phi) <= zero_tolerance;
                if (snap) {
                    snapped_nodes.insert(node.Id());
                    triangle_snapped = true;
                }
                vertices.push_back({{node.X(),node.Y()},snap ? 0.0 : phi});
            }
            KRATOS_ERROR_IF(vertices[0].phi == 0.0 && vertices[1].phi == 0.0 && vertices[2].phi == 0.0)
                << "Ambiguous zero-distance triangle " << element_id << std::endl;
            const auto water = ClipLevelSet(vertices, true);
            const auto air = ClipLevelSet(vertices, false);
            const double area = Area(water);
            independent_area += area;
            if (triangle_snapped) {
                for (std::size_t i = 0; i < vertices.size(); ++i) {
                    vertices[i].phi = raw_distances[i];
                }
                raw_area += Area(ClipLevelSet(vertices, true));
            } else {
                raw_area += area;
            }
            if (pOppositePieces) {
                opposite_area += Area(air);
            }
            for (const Id id : target_ids) {
                const auto& r_cell = rTopology.Cells.at(id);
                auto w = ClipToCell(water, r_cell);
                auto a = ClipToCell(air, r_cell);
                RemoveDuplicates(w);
                const double water_area = Area(w);
                if (water_area > 0.0) {
                    water_areas.at(id) += water_area;
                    pieces.at(id).push_back(std::move(w));
                }
                if (pOppositePieces) {
                    // The opposite phase used the same clipping sequence in its own pass.
                    RemoveDuplicates(a);
                    const double air_area = Area(a);
                    if (air_area > 0.0) {
                        air_areas.at(id) += air_area;
                        pOppositePieces->at(id).push_back(std::move(a));
                    }
                } else {
                    air_areas.at(id) += Area(a);
                }
            }
        }
        long double sum_water = 0.0L, sum_air = 0.0L;
        for (const auto& [id, area] : water_areas) {
            sum_water += area;
            const double area_tolerance = std::max(1e-12*rTopology.CellAreas.at(id), 100*tolerance*tolerance);
            const double expected_area = rTopology.PhysicalAreas.at(id);
            KRATOS_ERROR_IF(area > expected_area+area_tolerance)
                << "Level-set water area exceeds the physical area in cell " << id << "." << std::endl;
            if (pOppositePieces) {
                const double air_area = air_areas.at(id);
                sum_air += air_area;
                KRATOS_ERROR_IF(air_area > expected_area+area_tolerance)
                    << "Level-set opposite phase area exceeds the physical area in cell " << id << "." << std::endl;
            }
        }
        const double tank_area = rTopology.TankArea;
        const double global_tolerance = std::max(1e-12*tank_area, 100*tolerance*tolerance);
        KRATOS_ERROR_IF(std::abs(sum_water-independent_area)>global_tolerance)
            << "Overlay does not cover the independent negative level-set area. "
            << "Overlay area: " << static_cast<double>(sum_water) << ", independent area: "
            << static_cast<double>(independent_area) << ", positive phase: " << PositivePhase << std::endl;
        KRATOS_ERROR_IF(pOppositePieces && std::abs(sum_air-opposite_area)>global_tolerance)
            << "Overlay does not cover the independent opposite level-set area." << std::endl;
        return {std::move(pieces), std::move(water_areas), std::move(air_areas), rTopology.CellAreas,
                static_cast<double>(independent_area), tank_area, snapped_nodes.size(),
                static_cast<double>(independent_area-raw_area)};
    }

private:
    static Polygon ClipToCell(const Polygon& rPolygon, const MeshTopology::Cell& rCell)
    {
        auto clipped = ClipAxis(rPolygon, 0, rCell.xmin, true);
        clipped = ClipAxis(clipped, 0, rCell.xmax, false);
        clipped = ClipAxis(clipped, 1, rCell.ymin, true);
        return ClipAxis(clipped, 1, rCell.ymax, false);
    }

    struct Vertex { Point p; double phi; };
    static void RemoveDuplicates(Polygon& rPolygon)
    {
        rPolygon.erase(std::unique(rPolygon.begin(),rPolygon.end()),rPolygon.end());
        if (rPolygon.size()>1 && rPolygon.front()==rPolygon.back()) rPolygon.pop_back();
    }
    static double Area(const Polygon& p)
    {
        if (p.size()<3) return 0.0;
        double value=0.0;
        for (std::size_t i=1;i+1<p.size();++i)
            value+=(p[i][0]-p[0][0])*(p[i+1][1]-p[0][1])-(p[i][1]-p[0][1])*(p[i+1][0]-p[0][0]);
        return 0.5*std::abs(value);
    }
    static Polygon ClipLevelSet(const std::vector<Vertex>& vertices, bool Negative)
    {
        Polygon result;
        for (std::size_t i=0;i<vertices.size();++i) {
            const auto& a=vertices[i]; const auto& b=vertices[(i+1)%vertices.size()];
            const bool inside_a=Negative ? a.phi<=0.0 : a.phi>=0.0;
            const bool inside_b=Negative ? b.phi<=0.0 : b.phi>=0.0;
            if (inside_a) result.push_back(a.p);
            if (inside_a != inside_b) {
                const double t=a.phi/(a.phi-b.phi);
                result.push_back({a.p[0]+t*(b.p[0]-a.p[0]),a.p[1]+t*(b.p[1]-a.p[1])});
            }
        }
        RemoveDuplicates(result);
        return result;
    }
    static Polygon ClipAxis(const Polygon& p, int Axis, double Value, bool Greater)
    {
        Polygon result;
        for (std::size_t i=0;i<p.size();++i) {
            const auto& a=p[i]; const auto& b=p[(i+1)%p.size()];
            const double da=(a[Axis]-Value)*(Greater?1.0:-1.0), db=(b[Axis]-Value)*(Greater?1.0:-1.0);
            if (da>=0.0) result.push_back(a);
            if ((da<0.0 && db>0.0)||(db<0.0 && da>0.0)) {
                const double t=da/(da-db); Point point{a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])};
                point[Axis]=Value; result.push_back(point);
            }
        }
        return result;
    }
    static double Overlap(const Polygon& first, const Polygon& second)
    {
        const auto origin=second[0]; double signed_area=0.0;
        for (std::size_t i=1;i+1<second.size();++i)
            signed_area+=(second[i][0]-origin[0])*(second[i+1][1]-origin[1])-
                         (second[i][1]-origin[1])*(second[i+1][0]-origin[0]);
        const double sign=signed_area>=0.0 ? 1.0 : -1.0;
        Polygon result=first;
        for (std::size_t i=0;i<second.size() && !result.empty();++i) {
            const auto a=second[i], b=second[(i+1)%second.size()];
            const auto side=[&](const Point& p) { return sign*((b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])); };
            Polygon clipped;
            for (std::size_t j=0;j<result.size();++j) {
                const auto& p=result[j]; const auto& q=result[(j+1)%result.size()];
                const double dp=side(p), dq=side(q);
                if (dp>=0.0) clipped.push_back(p);
                if ((dp<0.0 && dq>0.0)||(dq<0.0 && dp>0.0)) {
                    const double t=dp/(dp-dq); clipped.push_back({p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])});
                }
            }
            result=std::move(clipped);
        }
        return Area(result);
    }
};
} // namespace Kratos
