//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

#pragma once

// Std includes
#include <array>
#include <list>

// System includes
#include "includes/define.h"

// External includes
#include "clipper/include/clipper2/clipper.h"

// Project includes
#include "geometries/geometry.h"
#include "geometries/point.h"
#include "geometries/brep_curve_on_surface.h"
#include "geometries/nurbs_curve_geometry.h"
#include "geometries/nurbs_surface_geometry.h"
#include "geometries/nurbs_shape_function_utilities/nurbs_curve_refinement_utilities.h"

#include "utilities/tessellation_utilities/curve_tessellation.h"
#include "includes/node.h"
#include "utilities/nnls.h"
#include "utilities/polynomial_fitting_utilities.h"

namespace Kratos
{
    ///@name Kratos Classes
    ///@{

    //using namespace ClipperLib;

    template<bool TShiftedBoundary>
    class KRATOS_API(KRATOS_CORE) BrepTrimmingUtilities
    {
    public:
        ///@name Type Definitions
        ///@{

        typedef std::size_t IndexType;
        typedef std::size_t SizeType;

        typedef IntegrationPoint<3> IntegrationPointType;
        typedef std::vector<IntegrationPointType> IntegrationPointsArrayType;

        typedef array_1d<double, 3> CoordinatesArrayType;

        //typedef CurveTessellation<PointerVector<Node>> CurveTesselationType;
        typedef std::vector<std::pair<double, CoordinatesArrayType>> TessellationType;

        typedef signed long long cInt;

        using BrepCurveOnSurfacePointerType = typename BrepCurveOnSurface<PointerVector<Node>, TShiftedBoundary, PointerVector<Point>>::Pointer;

        //template<class TBrepLoopType, class TPointType>
        static void CreateBrepSurfaceTrimmingIntegrationPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const std::vector<double>& rSpansU,
            const std::vector<double>& rSpansV,
            IntegrationInfo& rIntegrationInfo);
        
        // This function computes the triangulation of a given knot span. This function is used for the IgaVTKOutputProcess
        static void ComputeSpanTriangulation(
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const double u0,
            const double u1,
            const double v0,
            const double v1,
            bool& rIsTrimmed,
            std::vector<Matrix>& rTriangles);

        struct DPState {
            bool visible;
            double weight;
            long best_vertex;
        };

        struct Diagonal {
            long index1;
            long index2;
        };

        //Triangulation 
        static void Triangulate_OPT(const Clipper2Lib::Path64& polygon, std::vector<Matrix>& triangles, const double factor, const double span_area,
            const bool skip_small_triangles = false)
        {
            array_1d<double, 2> p1, p2, p3, p4;
            int best_vertex;
            double weight = 0;
            double d1 = 0.0, d2 = 0.0;
            double min_weight = std::numeric_limits<double>::max();
            Diagonal diagonal, new_diagonal;

            std::queue<Diagonal> diagonals;

            IndexType n = polygon.size();
            std::vector< Clipper2Lib::Point64 > const& points = polygon;

            //if first and last point are coincide, neglect the last point
            double p0_x, p0_y, pn_x, pn_y, dpx, dpy;
            p0_x = BrepTrimmingUtilities::IntPointToDoublePoint(points[0], factor)[0];
            p0_y = BrepTrimmingUtilities::IntPointToDoublePoint(points[0], factor)[1];
            pn_x = BrepTrimmingUtilities::IntPointToDoublePoint(points[n - 1], factor)[0];
            pn_y = BrepTrimmingUtilities::IntPointToDoublePoint(points[n - 1], factor)[1];
            dpx = pn_x - p0_x;
            dpy = pn_y - p0_y;

            if(sqrt((dpx*dpx+dpy*dpy)) < 1e-9){
                n = n - 1;
            }

            if (n == 3) //special case with only one triangle
            {
                Matrix triangle(3, 2);
                triangle(0, 0) = BrepTrimmingUtilities::IntPointToDoublePoint(polygon[0], factor)[0];
                triangle(0, 1) = BrepTrimmingUtilities::IntPointToDoublePoint(polygon[0], factor)[1];
                triangle(1, 0) = BrepTrimmingUtilities::IntPointToDoublePoint(polygon[1], factor)[0];
                triangle(1, 1) = BrepTrimmingUtilities::IntPointToDoublePoint(polygon[1], factor)[1];
                triangle(2, 0) = BrepTrimmingUtilities::IntPointToDoublePoint(polygon[2], factor)[0];
                triangle(2, 1) = BrepTrimmingUtilities::IntPointToDoublePoint(polygon[2], factor)[1];
                triangles.push_back(triangle);
                return;
            }

            boost::numeric::ublas::matrix<DPState> dpstates(n, n);

            //init states and visibility
            for (IndexType i = 0; i < (n - 1); i++) {
                p1 = BrepTrimmingUtilities::IntPointToDoublePoint(points[i], factor);
                for (IndexType j = i + 1; j < n; j++) {
                    dpstates(j, i).visible = true;
                    dpstates(j, i).weight = 0;
                    dpstates(j, i).best_vertex = -1;
                    if (j != (i + 1)) {
                        p2 = BrepTrimmingUtilities::IntPointToDoublePoint(points[j], factor);

                        //visibility check
                        if (i == 0) p3 = BrepTrimmingUtilities::IntPointToDoublePoint(points[n - 1], factor);
                        else p3 = BrepTrimmingUtilities::IntPointToDoublePoint(points[i - 1], factor);
                        if (i == (n - 1)) p4 = BrepTrimmingUtilities::IntPointToDoublePoint(points[0], factor);
                        else p4 = BrepTrimmingUtilities::IntPointToDoublePoint(points[i + 1], factor);
                        if (!BrepTrimmingUtilities::InCone(p3, p1, p4, p2)) {
                            dpstates(j, i).visible = false;
                            continue;
                        }

                        if (j == 0) p3 = BrepTrimmingUtilities::IntPointToDoublePoint(points[n - 1], factor);
                        else p3 = BrepTrimmingUtilities::IntPointToDoublePoint(points[j - 1], factor);
                        if (j == (n - 1)) p4 = BrepTrimmingUtilities::IntPointToDoublePoint(points[0], factor);
                        else p4 = BrepTrimmingUtilities::IntPointToDoublePoint(points[j + 1], factor);
                        if (!BrepTrimmingUtilities::InCone(p3, p2, p4, p1)) {
                            dpstates(j, i).visible = false;
                            continue;
                        }

                        for (IndexType k = 0; k < n; k++) {
                            p3 = BrepTrimmingUtilities::IntPointToDoublePoint(points[k], factor);
                            if (k == (n - 1)) p4 = BrepTrimmingUtilities::IntPointToDoublePoint(points[0], factor);
                            else p4 = BrepTrimmingUtilities::IntPointToDoublePoint(points[k + 1], factor);
                            if (BrepTrimmingUtilities::Intersects(p1, p2, p3, p4)) {
                                dpstates(j, i).visible = false;
                                break;
                            }
                        }
                    }
                }
            }

            dpstates(n - 1, 0).visible = true;
            dpstates(n - 1, 0).weight = 0;
            dpstates(n - 1, 0).best_vertex = -1;

            for (IndexType gap = 2; gap < n; gap++) {
                for (IndexType i = 0; i < (n - gap); i++) {
                    IndexType j = i + gap;
                    if (!dpstates(j, i).visible) continue;
                    best_vertex = -1;
                    for (IndexType k = (i + 1); k < j; k++) {
                        if (!dpstates(k, i).visible) continue;
                        if (!dpstates(j, k).visible) continue;

                        if (k <= (i + 1)) d1 = 0;
                        else d1 = BrepTrimmingUtilities::Distance(BrepTrimmingUtilities::IntPointToDoublePoint(points[i], factor), BrepTrimmingUtilities::IntPointToDoublePoint(points[k], factor));
                        if (j <= (k + 1)) d2 = 0;
                        else d2 = BrepTrimmingUtilities::Distance(BrepTrimmingUtilities::IntPointToDoublePoint(points[k], factor), BrepTrimmingUtilities::IntPointToDoublePoint(points[j], factor));

                        weight = dpstates(k, i).weight + dpstates(j, k).weight + d1 + d2;

                        if ((best_vertex == -1) || (weight < min_weight)) {
                            best_vertex = k;
                            min_weight = weight;
                        }
                    }
                    if (best_vertex == -1) {
                        // this diagonal cannot be used
                        dpstates(j, i).visible = false;
                        continue;
                    }

                    dpstates(j, i).best_vertex = best_vertex;
                    dpstates(j, i).weight = min_weight;
                }
            }

            new_diagonal.index1 = 0;
            new_diagonal.index2 = n - 1;
            diagonals.push(new_diagonal);

            while (!diagonals.empty()) {
                diagonal = diagonals.front();
                diagonals.pop();

                best_vertex = dpstates(diagonal.index2, diagonal.index1).best_vertex;
                if (best_vertex == -1) {
                    break;
                }
                Matrix triangle(3, 2);
                triangle(0, 0) = BrepTrimmingUtilities::IntPointToDoublePoint(points[diagonal.index1], factor)[0];
                triangle(0, 1) = BrepTrimmingUtilities::IntPointToDoublePoint(points[diagonal.index1], factor)[1];
                triangle(1, 0) = BrepTrimmingUtilities::IntPointToDoublePoint(points[best_vertex], factor)[0];
                triangle(1, 1) = BrepTrimmingUtilities::IntPointToDoublePoint(points[best_vertex], factor)[1];
                triangle(2, 0) = BrepTrimmingUtilities::IntPointToDoublePoint(points[diagonal.index2], factor)[0];
                triangle(2, 1) = BrepTrimmingUtilities::IntPointToDoublePoint(points[diagonal.index2], factor)[1];

                double span_area_norm = span_area * factor * factor;
                if (!skip_small_triangles || BrepTrimmingUtilities::GetAreaOfTriangle(triangle)/span_area_norm > 1e-5)
                    triangles.push_back(triangle);
                if (best_vertex > (diagonal.index1 + 1)) {
                    new_diagonal.index1 = diagonal.index1;
                    new_diagonal.index2 = best_vertex;
                    diagonals.push(new_diagonal);
                }
                if (diagonal.index2 > (best_vertex + 1)) {
                    new_diagonal.index1 = best_vertex;
                    new_diagonal.index2 = diagonal.index2;
                    diagonals.push(new_diagonal);
                }
            }
        }

        static bool InCone(array_1d<double, 2>& p1, array_1d<double, 2>& p2,
            array_1d<double, 2>& p3, array_1d<double, 2>& p)
        {
            if (BrepTrimmingUtilities::IsConvex(p1, p2, p3)) {
                if (!BrepTrimmingUtilities::IsConvex(p1, p2, p)) return false;
                if (!BrepTrimmingUtilities::IsConvex(p2, p3, p)) return false;
                return true;
            }
            else {
                if (BrepTrimmingUtilities::IsConvex(p1, p2, p)) return true;
                if (BrepTrimmingUtilities::IsConvex(p2, p3, p)) return true;
                return false;
            }
        }

        static bool IsConvex(
            const array_1d<double, 2>& p1,
            const array_1d<double, 2>& p2,
            const array_1d<double, 2>& p3)
        {
            double tmp;
            tmp = (p3[1] - p1[1]) * (p2[0] - p1[0]) - (p3[0] - p1[0]) * (p2[1] - p1[1]);
            if (tmp > 0) return true;
            else return false;
        }

        static double Distance(array_1d<double, 2> point_1, array_1d<double, 2> point_2)
        {
            return std::sqrt((point_1[0] - point_2[0]) * (point_1[0] - point_2[0]) + (point_1[1] - point_2[1]) * (point_1[1] - point_2[1]));
        }

        static double GetAreaOfTriangle(const Matrix& triangle)
        {
            double area = (triangle(0, 0) * (triangle(1, 1) - triangle(2, 1))
                + triangle(1, 0) * (triangle(2, 1) - triangle(0, 1))
                + triangle(2, 0) * (triangle(0, 1) - triangle(1, 1))) / 2;

            return area;
        }

        //checks if two lines intersect
        static bool Intersects(array_1d<double, 2>& p11, array_1d<double, 2>& p12,
            array_1d<double, 2>& p21, array_1d<double, 2>& p22)
        {
            if ((p11[0] == p21[0]) && (p11[1] == p21[1])) return false;
            if ((p11[0] == p22[0]) && (p11[1] == p22[1])) return false;
            if ((p12[0] == p21[0]) && (p12[1] == p21[1])) return false;
            if ((p12[0] == p22[0]) && (p12[1] == p22[1])) return false;

            array_1d<double, 2> v1ort, v2ort, v;
            double dot11, dot12, dot21, dot22;

            v1ort[0] = p12[1] - p11[1];
            v1ort[1] = p11[0] - p12[0];

            v2ort[0] = p22[1] - p21[1];
            v2ort[1] = p21[0] - p22[0];

            v[0] = p21[0] - p11[0];
            v[1] = p21[1] - p11[1];
            dot21 = v[0] * v1ort[0] + v[1] * v1ort[1];
            v[0] = p22[0] - p11[0];
            v[1] = p22[1] - p11[1];
            dot22 = v[0] * v1ort[0] + v[1] * v1ort[1];

            v[0] = p11[0] - p21[0];
            v[1] = p11[1] - p21[1];
            dot11 = v[0] * v2ort[0] + v[1] * v2ort[1];
            v[0] = p12[0] - p21[0];
            v[1] = p12[1] - p21[1];
            dot12 = v[0] * v2ort[0] + v[1] * v2ort[1];

            if (dot11 * dot12 > 0) return false;
            if (dot21 * dot22 > 0) return false;

            return true;
        }

        static Clipper2Lib::Point64 ToIntPoint(
            const double x,
            const double y,
            const double factor)
        {
            Clipper2Lib::Point64 int_point;

            double temp_x = std::round(x / factor);
            double temp_y = std::round(y / factor);

            int_point.x = static_cast<cInt>(temp_x);
            int_point.y = static_cast<cInt>(temp_y);

            return int_point;
        }

        static array_1d<double, 2> IntPointToDoublePoint(
            const Clipper2Lib::Point64& int_point,
            const double factor)
        {
            array_1d<double, 2> point;

            point[0] = int_point.x * factor;
            point[1] = int_point.y * factor;

            return point;
        }

        //Computes constant terms of moment fitting equation via area integration points.
        static void ComputeConstantTerms(
            Vector& rConstantTerms, IntegrationPointsArrayType& rElementIntegrationPoints,
            double U0, double U1, double V0, double V1,
            IntegrationInfo& rIntegrationInfo);

        //Start point elimination algorihtm. Final quadrature rule is stored in rElement.
        static double PointElimination(
            Vector& rConstantTerms, IntegrationPointsArrayType& rElementIntegrationPoints,
            IntegrationPointsArrayType& rElementNewIntegrationPoints,
            double U0, double U1, double V0, double V1,
            IntegrationInfo& rIntegrationInfo,
            const double clip_area);

        //Set-Up and solve moment fitting equation. Solve the moment fitting equation for the weights of the integration points.
        static double MomentFitting(
            Vector& rConstantTerms, IntegrationPointsArrayType& rElementIntegrationPoints,
            double U0, double U1, double V0, double V1,
            IntegrationInfo& rIntegrationInfo,
            const double clip_area);

        /////// Integration points of a trimmed knot span

        /// Knot span or part of it: {u0, u1, v0, v1}
        using CellType = std::array<double, 4>;

        /// Scale between the parameter space and the integer coordinates of Clipper
        static constexpr double ClipperFactor = 1e-10;

        enum orientation {od_none,od_north,od_east,od_south,od_west};

        /// Polygons of the trimming loops: first the outer loop, then the inner loops
        static Clipper2Lib::Paths64 TessellateLoops(
            const DenseVector<BrepCurveOnSurfacePointerType>& rOuterLoop,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const double Tolerance);

        static bool IsInsideDomain(const Clipper2Lib::Paths64& rLoops, const double U, const double V);

        /// Standard Gauss rule of an untrimmed cell
        static void AddGaussPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const CellType& rCell,
            IntegrationInfo& rIntegrationInfo);

        /// Ruled surfaces between the trimming curve and the opposite side (with quadtree). Returns false if not possible.
        static bool AddRuledSurfacePoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const Clipper2Lib::Paths64& rLoops,
            const CellType& rCell,
            IntegrationInfo& rIntegrationInfo);

        /// Gauss-Green rule on the exact trimming curves, reduced by moment fitting
        static void AddGaussGreenPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const Clipper2Lib::Paths64& rLoops,
            const CellType& rCell,
            IntegrationInfo& rIntegrationInfo);

        /// Triangles with one curved side (Kim et al., 2009, with quadtree)
        static void AddTriangleFanPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const Clipper2Lib::Paths64& rLoops,
            const CellType& rCell,
            IntegrationInfo& rIntegrationInfo);

        /// Reduces the points of a trimmed knot span by moment fitting
        static void CompressSpanPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const IndexType SpanPointsBegin,
            const Clipper2Lib::Paths64& rLoops,
            const CellType& rCell,
            IntegrationInfo& rIntegrationInfo);

        /// Methods on the polygon of the trimmed knot span: AGIP or triangulation
        static void AddPolygonPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const Clipper2Lib::Paths64& rClippedSpan,
            const Clipper2Lib::Rect64& rRectangle,
            const CellType& rCell,
            const double ClipArea,
            IntegrationInfo& rIntegrationInfo);

        /// Polygon for AGIP. Returns false if AGIP cannot be used.
        static bool CreateAgipPolygon(
            const Clipper2Lib::Path64& rPiece,
            const Clipper2Lib::Rect64& rRectangle,
            std::list<c_vector<double, 2>>& rPolygon,
            orientation& rReplacedBorder);

        static void AddAgipPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const std::list<c_vector<double, 2>>& rPolygon,
            const double VBase,
            IntegrationInfo& rIntegrationInfo);

        static void AddOriginalAgipPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            std::list<c_vector<double, 2>>& rPolygon,
            const orientation ReplacedBorder,
            IntegrationInfo& rIntegrationInfo);

        static void AddTriangulationPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const Clipper2Lib::Paths64& rClippedSpan,
            const IndexType PieceIndex,
            const Clipper2Lib::Rect64& rRectangle,
            const bool UseOriginal,
            IntegrationInfo& rIntegrationInfo);

        static void EliminateTriangulationPoints(
            IntegrationPointsArrayType& rIntegrationPoints,
            const IndexType PointsBegin,
            const CellType& rCell,
            const double ClipArea,
            IntegrationInfo& rIntegrationInfo);

        /////// AGIP

        //Computes all trimmed ranges and the max inclianation; evaluation points must have correct order
        static bool comp_heights_and_correction(std::list<c_vector<double,2> >& _polygon,
                              std::vector<c_vector<double,2> >& _eval_point_corr_range,
                              std::vector<double>& _equal_height);

        //check_polygon if it is suited for DIP integration and extend it appropriatly
        static bool check_polygon(std::list<c_vector<double,2> >& _polygon, c_vector<double,4> Borders, orientation& _replaced_bourder, 
                            std::list<c_vector<double,2> >::iterator& _iter);

        //create trimmed domains from a trimming polygon if possible
        static bool create_trimmed_domain(std::list<c_vector<double,2> >& _polygon, c_vector<double,4> Borders, orientation Replaced_border);

        //computes all quadrature points of the subdomain
        static void compute_bounding_box(std::list<c_vector<double,2> >& _polygon, c_vector<double,4>& _bounding_box);

        //transform polygon to Gaussian Space
        static void map_polygon(std::list<c_vector<double,2> >& _polygon, c_matrix<double,2,2> _rot, c_vector<double,2> _shifts, c_vector<double,2> _scales);

        //transform quadrature points from Gaussian Space
        static void map_quadrature_points(std::vector<std::vector<c_vector<double,2> > >& _quadpoints, 
                             c_matrix<double,2,2> _rot, c_vector<double,2> _shifts, c_vector<double,2> _scales);

        //checks whether point is on the left or right of the line a-b
        static bool is_on_Left(c_vector<double,2> a, c_vector<double,2> b, c_vector<double,2> c);

        /////// NURBS trimmed reparametrization
        enum Element_Face {NORTH,EAST,SOUTH,WEST,NONE};

        struct TrimCurveSegment {
            BrepCurveOnSurfacePointerType pCurve;
            double LocalParameterStart;
            double LocalParameterEnd;
        };

        static bool CollectTrimCurveSegmentsForSpan(
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const double u0,
            const double u1,
            const double v0,
            const double v1,
            std::vector<TrimCurveSegment>& rTrimCurves);

        struct RawTrimCurve {
            SizeType Degree = 0;
            std::vector<array_1d<double, 2>> Points;
            Vector Weights;
            Vector Knots;
        };

        using ParametrizationPatchType = NurbsSurfaceGeometry<2, PointerVector<Point>>;
        using ParametrizationPatchPointerType = typename ParametrizationPatchType::Pointer;

        struct RuledSurfacePatch {
            ParametrizationPatchPointerType Surface;
            array_1d<double, 2> OppositeStart;
            array_1d<double, 2> OppositeEnd;
            RawTrimCurve TrimCurve;
        };

        static RawTrimCurve ExtractRawCurve(const TrimCurveSegment& rSegment);

        static RawTrimCurve RestrictCurveToRange(const RawTrimCurve& rCurve, const double TStart, const double TEnd);

        static RawTrimCurve DegreeElevateCurve(const RawTrimCurve& rCurve, const SizeType DegreeIncrease);

        static RawTrimCurve ReverseCurve(const RawTrimCurve& rCurve);

        static bool MergeCurves(RawTrimCurve& rMasterCurve, RawTrimCurve CurveToAdd, const double Tolerance);

        static RawTrimCurve BuildStraightLineCurve(
            const array_1d<double, 2>& rPointA, const array_1d<double, 2>& rPointB,
            const double TStart, const double TEnd);

        static RuledSurfacePatch BuildRuledSurfacePatch(
            const array_1d<double, 2>& rOppositeStart, const array_1d<double, 2>& rOppositeEnd,
            const RawTrimCurve& rTrimCurve);

        static void EvaluateRuledSurface(
            const RuledSurfacePatch& rPatch,
            const double U, const double V,
            array_1d<double, 2>& rPosition,
            double& rDetJacobian);

        static Element_Face ClassifyFace(
            array_1d<double, 2>& rPoint,
            const double u0, const double u1, const double v0, const double v1,
            const double Tolerance);

        static bool calc_nurbs_patch(
            const std::vector<array_1d<double, 2>>& rCornerPoints, // SW, SE, NW, NE
            const double u0, const double u1, const double v0, const double v1,
            RawTrimCurve TrimCurve, Element_Face FaceStart, Element_Face FaceEnd,
            const double Tolerance,
            std::vector<RuledSurfacePatch>& rPatches);

        static bool parametrize_local_trimmed_domain(
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
            const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
            const double u0,
            const double u1,
            const double v0,
            const double v1,
            std::vector<RuledSurfacePatch>& rPatches);

        ///@}
    };
    ///@} // Kratos Classes
} // namespace Kratos.
