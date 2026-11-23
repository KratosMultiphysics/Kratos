// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <utility>
#include <vector>

#include <boost/geometry.hpp>
#include <boost/geometry/index/rtree.hpp>

#include "includes/model_part.h"
#include "includes/variables.h"

namespace Kratos {

/// Validate an ordered open contour against the signed P1 nodal field.
class GeneralContourValidation
{
public:
    using Point = std::array<double, 2>;
    using Bounds = std::array<double, 4>;
    using BPoint = boost::geometry::model::point<double, 2, boost::geometry::cs::cartesian>;
    using Box = boost::geometry::model::box<BPoint>;
    using Entry = std::pair<Box, std::size_t>;
    using Tree = boost::geometry::index::rtree<Entry, boost::geometry::index::quadratic<16>>;

    static void Validate(const ModelPart& rPart, const std::vector<Point>& rContour,
                         const Bounds& rBounds, const double Tolerance, const bool Indexed)
    {
        KRATOS_ERROR_IF(rContour.size() < 2 || !std::isfinite(Tolerance) || Tolerance <= 0.0)
            << "Invalid general contour or tolerance." << std::endl;
        const double xmin = rBounds[0], xmax = rBounds[1], ymin = rBounds[2], ymax = rBounds[3];
        for (std::size_t i = 1; i + 1 < rContour.size(); ++i) {
            const auto& p = rContour[i];
            KRATOS_ERROR_IF(std::min({std::abs(p[0]-xmin), std::abs(p[0]-xmax),
                                      std::abs(p[1]-ymin), std::abs(p[1]-ymax)}) <= Tolerance)
                << "General interface has an additional boundary contact at (" << p[0] << ", " << p[1] << ")" << std::endl;
        }
        std::vector<Point> polygon = rContour;
        polygon.push_back({xmax, ymin});
        polygon.push_back({xmin, ymin});
        const std::size_t interface_size = rContour.size()-1;
        std::vector<Entry> entries;
        if (Indexed) {
            entries.reserve(polygon.size());
            for (std::size_t i = 0; i < polygon.size(); ++i)
                entries.emplace_back(MakeBox(polygon[i], polygon[(i+1)%polygon.size()], 0.0), i);
        }
        const Tree tree(entries.begin(), entries.end());
        const auto candidates = [&](const Box& rBox, const std::size_t Count) {
            std::vector<std::size_t> result;
            if (Indexed) {
                std::vector<Entry> hits;
                tree.query(boost::geometry::index::intersects(rBox), std::back_inserter(hits));
                for (const auto& hit : hits) if (hit.second < Count) result.push_back(hit.second);
                std::sort(result.begin(), result.end());
            } else {
                result.resize(Count);
                for (std::size_t i=0; i<Count; ++i) result[i]=i;
            }
            return result;
        };
        for (std::size_t i = 0; i < interface_size; ++i) {
            const auto& a = rContour[i]; const auto& b = rContour[i+1];
            KRATOS_ERROR_IF(Distance(a,b) <= Tolerance)
                << "Degenerate general-interface segment at (" << a[0] << ", " << a[1] << ")" << std::endl;
            for (const auto j : candidates(MakeBox(a,b,Tolerance), interface_size)) {
                if (j < i+2) continue;
                const auto& c = rContour[j]; const auto& d = rContour[j+1];
                if (!boost::geometry::intersects(MakeBox(a,b,Tolerance), MakeBox(c,d,0.0))) continue;
                const long double p=Cross(a,b,c), q=Cross(a,b,d), r=Cross(c,d,a), s=Cross(c,d,b);
                KRATOS_ERROR_IF(((((p<0 && q>0)||(p>0 && q<0)) && ((r<0 && s>0)||(r>0 && s<0)))) ||
                    OnSegment(a,b,c,Tolerance) || OnSegment(a,b,d,Tolerance) ||
                    OnSegment(c,d,a,Tolerance) || OnSegment(c,d,b,Tolerance))
                    << "General interface self-intersects between segments " << i << " and " << j << std::endl;
            }
        }
        for (const auto& node : rPart.Nodes()) {
            const double phi=node.FastGetSolutionStepValue(DISTANCE);
            if (std::abs(phi) <= Tolerance) continue;
            const double x=(node.X()<=xmin || node.X()>=xmax) ? std::nextafter(node.X(),0.5*(xmin+xmax)) : node.X();
            const double y=(node.Y()<=ymin || node.Y()>=ymax) ? std::nextafter(node.Y(),0.5*(ymin+ymax)) : node.Y();
            bool inside=false;
            const Point ray_start{x,y}, ray_end{std::max(x,xmax),y};
            for (const auto i : candidates(MakeBox(ray_start,ray_end,0.0),polygon.size())) {
                const auto& a=polygon[i]; const auto& b=polygon[(i+1)%polygon.size()];
                if ((a[1]>y)!=(b[1]>y) && a[0]+(y-a[1])*(b[0]-a[0])/(b[1]-a[1]) > x)
                    inside=!inside;
            }
            if (inside == (phi < 0.0)) continue;
            const Point point{node.X(),node.Y()};
            bool near=false;
            for (const auto i : candidates(MakeBox(point,point,Tolerance),interface_size)) {
                if (PointSegmentDistance(point,rContour[i],rContour[i+1]) <= Tolerance) { near=true; break; }
            }
            KRATOS_ERROR_IF_NOT(near) << "Level-set phase does not match the oriented contour at ("
                                      << node.X() << ", " << node.Y() << ")" << std::endl;
        }
    }

private:
    static Box MakeBox(const Point& a, const Point& b, double e)
    {
        return Box(BPoint(std::min(a[0],b[0])-e,std::min(a[1],b[1])-e),
                   BPoint(std::max(a[0],b[0])+e,std::max(a[1],b[1])+e));
    }
    static double Distance(const Point& a, const Point& b) { return std::hypot(a[0]-b[0],a[1]-b[1]); }
    static long double Cross(const Point& a, const Point& b, const Point& c)
    {
        return (static_cast<long double>(b[0])-a[0])*(static_cast<long double>(c[1])-a[1])-
               (static_cast<long double>(b[1])-a[1])*(static_cast<long double>(c[0])-a[0]);
    }
    static bool OnSegment(const Point& a, const Point& b, const Point& p, double tolerance)
    {
        return std::abs(Cross(a,b,p)) <= tolerance*std::max(Distance(a,b),tolerance) &&
            p[0]>=std::min(a[0],b[0])-tolerance && p[0]<=std::max(a[0],b[0])+tolerance &&
            p[1]>=std::min(a[1],b[1])-tolerance && p[1]<=std::max(a[1],b[1])+tolerance;
    }
    static double PointSegmentDistance(const Point& p, const Point& a, const Point& b)
    {
        const double dx=b[0]-a[0],dy=b[1]-a[1], length2=dx*dx+dy*dy;
        const double t=length2>0.0 ? std::clamp(((p[0]-a[0])*dx+(p[1]-a[1])*dy)/length2,0.0,1.0) : 0.0;
        return std::hypot(p[0]-a[0]-t*dx,p[1]-a[1]-t*dy);
    }
};
} // namespace Kratos
