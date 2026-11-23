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

    static Result Build(const ModelPart& rFluid, const ModelPart& rLevelSet, double Tolerance, bool PositivePhase = false)
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(Tolerance) && Tolerance > 0.0) << "Invalid overlay tolerance." << std::endl;
        KRATOS_ERROR_IF(rFluid.NumberOfElements() == 0 || rLevelSet.NumberOfElements() == 0)
            << "Overlay requires fluid cells and level-set triangles." << std::endl;
        std::vector<double> xs, ys;
        for (const auto& element : rFluid.Elements()) for (const auto& node : element.GetGeometry()) {
            xs.push_back(node.X()); ys.push_back(node.Y());
        }
        std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
        std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        KRATOS_ERROR_IF(xs.size() < 2 || ys.size() < 2) << "Fluid patch must span a Cartesian grid." << std::endl;
        using GridKey = std::pair<std::size_t, std::size_t>;
        std::map<GridKey, Id> grid;
        std::map<Id, Polygons> pieces, coverage_pieces;
        std::map<Id, double> areas, covered, air_areas;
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
                            xs[i+1] != x1 || ys[j+1] != y1 || corners != expected || !grid.emplace(GridKey{i,j},element.Id()).second)
                << "Fluid cell " << element.Id() << " is not a unique Cartesian Q1 cell." << std::endl;
            pieces[element.Id()] = {}; coverage_pieces[element.Id()] = {};
            areas[element.Id()] = (x1-x0)*(y1-y0); covered[element.Id()] = 0.0; air_areas[element.Id()] = 0.0;
        }
        KRATOS_ERROR_IF(grid.size() != (xs.size()-1)*(ys.size()-1)) << "Fluid patch must be a complete Cartesian grid." << std::endl;
        double independent_area = 0.0, raw_area = 0.0;
        std::set<Id> snapped_nodes;
        for (const auto& element : rLevelSet.Elements()) {
            const auto& g = element.GetGeometry();
            KRATOS_ERROR_IF(g.size() != 3) << "Level-set overlay requires P1 triangles." << std::endl;
            std::vector<Vertex> raw, vertices;
            for (const auto& node : g) {
                const double phi = (PositivePhase ? -1.0 : 1.0) * node.FastGetSolutionStepValue(DISTANCE);
                KRATOS_ERROR_IF_NOT(std::isfinite(node.X()) && std::isfinite(node.Y()) && std::isfinite(phi))
                    << "Level-set coordinates and distances must be finite." << std::endl;
                raw.push_back({{node.X(),node.Y()},phi});
                const double scale = std::max({std::abs(node.X()), std::abs(node.Y()), std::abs(phi), 1.0});
                const double roundoff = 16.0*(std::nextafter(scale,std::numeric_limits<double>::infinity())-scale);
                const bool snap = std::abs(phi) > 0.0 && std::abs(phi) <= roundoff;
                if (snap) snapped_nodes.insert(node.Id());
                vertices.push_back({{node.X(),node.Y()},snap ? 0.0 : phi});
            }
            raw_area += Area(ClipLevelSet(raw, true));
            KRATOS_ERROR_IF(vertices[0].phi == 0.0 && vertices[1].phi == 0.0 && vertices[2].phi == 0.0)
                << "Ambiguous zero-distance triangle " << element.Id() << std::endl;
            Polygon whole{vertices[0].p,vertices[1].p,vertices[2].p};
            KRATOS_ERROR_IF(Area(whole) == 0.0) << "Degenerate level-set triangle " << element.Id() << std::endl;
            const auto water = ClipLevelSet(vertices, true), air = ClipLevelSet(vertices, false);
            independent_area += Area(water);
            double x0 = whole[0][0], x1 = x0, y0 = whole[0][1], y1 = y0;
            for (const auto& p : whole) { x0=std::min(x0,p[0]); x1=std::max(x1,p[0]); y0=std::min(y0,p[1]); y1=std::max(y1,p[1]); }
            KRATOS_ERROR_IF(x0 < xs.front()-Tolerance || x1 > xs.back()+Tolerance || y0 < ys.front()-Tolerance || y1 > ys.back()+Tolerance)
                << "Level-set triangle " << element.Id() << " extends outside the fluid patch." << std::endl;
            const auto first_x = std::max<std::ptrdiff_t>(0, std::upper_bound(xs.begin(),xs.end(),x0)-xs.begin()-1);
            const auto last_x = std::min<std::ptrdiff_t>(xs.size()-2, std::lower_bound(xs.begin(),xs.end(),x1)-xs.begin());
            const auto first_y = std::max<std::ptrdiff_t>(0, std::upper_bound(ys.begin(),ys.end(),y0)-ys.begin()-1);
            const auto last_y = std::min<std::ptrdiff_t>(ys.size()-2, std::lower_bound(ys.begin(),ys.end(),y1)-ys.begin());
            for (auto i=first_x; i<=last_x; ++i) for (auto j=first_y; j<=last_y; ++j) {
                const Id id = grid.at({static_cast<std::size_t>(i),static_cast<std::size_t>(j)});
                auto w=water, a=air, full=whole;
                for (const auto& boundary : {std::tuple<int,double,bool>{0,xs[i],true}, {0,xs[i+1],false},
                                              {1,ys[j],true}, {1,ys[j+1],false}}) {
                    const auto [axis,value,greater]=boundary;
                    w=ClipAxis(w,axis,value,greater); a=ClipAxis(a,axis,value,greater); full=ClipAxis(full,axis,value,greater);
                }
                RemoveDuplicates(w);
                const double full_area=Area(full), water_area=Area(w);
                if (full_area>0.0) { covered[id]+=full_area; coverage_pieces[id].push_back(std::move(full)); }
                if (water_area>0.0) pieces[id].push_back(std::move(w));
                air_areas[id]+=Area(a);
            }
        }
        std::map<Id,double> water_areas;
        double sum_water = 0.0;
        for (const auto& [id, polygons] : pieces) {
            double water_area=0.0; for (const auto& polygon : polygons) water_area+=Area(polygon);
            water_areas[id]=water_area; sum_water+=water_area;
            const double area_tolerance=std::max(1e-12*areas.at(id),100*Tolerance*Tolerance);
            const auto& full=coverage_pieces.at(id);
            for (std::size_t i=0;i<full.size();++i) {
                for (std::size_t j=i+1;j<full.size();++j) {
                    KRATOS_ERROR_IF(Overlap(full[i],full[j])>area_tolerance)
                        << "Overlapping level-set triangles in fluid cell " << id << std::endl;
                }
            }
            KRATOS_ERROR_IF(water_area>areas.at(id)+area_tolerance || std::abs(covered.at(id)-areas.at(id))>area_tolerance)
                << "Level-set mesh does not cover fluid cell " << id << " exactly." << std::endl;
        }
        const double tank_area=(xs.back()-xs.front())*(ys.back()-ys.front());
        KRATOS_ERROR_IF(std::abs(sum_water-independent_area)>std::max(1e-12*tank_area,100*Tolerance*Tolerance))
            << "Overlay does not cover the independent negative level-set area." << std::endl;
        return {std::move(pieces),std::move(water_areas),std::move(air_areas),std::move(areas),
                independent_area,tank_area,snapped_nodes.size(),independent_area-raw_area};
    }

private:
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
