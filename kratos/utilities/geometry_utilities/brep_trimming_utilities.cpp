//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

// System includes
#include <algorithm>
#include <functional>

// Project includes
#include "brep_trimming_utilities.h"
#include "trimmed_cell_integration.h"

namespace Kratos
{
    namespace TCI = TrimmedCellIntegration;

    ///@name Kratos Classes
    ///@{
    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::CreateBrepSurfaceTrimmingIntegrationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const std::vector<double>& rSpansU,
        const std::vector<double>& rSpansV,
        IntegrationInfo& rIntegrationInfo)
    {
        using TrimmingMethod = IntegrationInfo::TrimmingMethod;
        const TrimmingMethod method = rIntegrationInfo.GetTrimmingMethod();

        // Chordal tolerance of the polygons that approximate the trimming loops.
        const double tessellation_tolerance = 1e-7;
        const double factor = ClipperFactor;

        for (IndexType i_outer_loops = 0; i_outer_loops < rOuterLoops.size(); ++i_outer_loops) {

            const Clipper2Lib::Paths64 all_loops = TessellateLoops(rOuterLoops[i_outer_loops], rInnerLoops, tessellation_tolerance);

            for (IndexType i = 0; i < rSpansU.size() - 1; ++i) {
                for (IndexType j = 0; j < rSpansV.size() - 1; ++j) {

                    const Clipper2Lib::Rect64 rectangle(
                        static_cast<cInt>(rSpansU[i] / factor), static_cast<cInt>(rSpansV[j] / factor),
                        static_cast<cInt>(rSpansU[i + 1] / factor), static_cast<cInt>(rSpansV[j + 1] / factor));

                    // Part of the knot span inside the domain (outer boundaries: positive area, holes: negative area).
                    const Clipper2Lib::Paths64 clipped_span = Clipper2Lib::Intersect(
                        Clipper2Lib::Paths64{rectangle.AsPath()}, all_loops, Clipper2Lib::FillRule::EvenOdd);

                    const double span_area = std::abs(Clipper2Lib::Area(rectangle.AsPath()));
                    double clip_area = 0.0;
                    for (const auto& r_path : clipped_span) clip_area += Clipper2Lib::Area(r_path);
                    clip_area = std::abs(clip_area);

                    const CellType cell = {rSpansU[i], rSpansU[i + 1], rSpansV[j], rSpansV[j + 1]};

                    // Empty knot span
                    if (clipped_span.empty() || clip_area / span_area < 1e-6) {
                        continue;
                    }

                    // Full knot span
                    if (std::abs(1 - clip_area / span_area) < 1e-8) {
                        AddGaussPoints(rIntegrationPoints, cell, rIntegrationInfo);
                        continue;
                    }

                    // Trimmed knot span
                    const IndexType span_points_begin = rIntegrationPoints.size();

                    if (method == TrimmingMethod::RULED) {
                        if (!AddRuledSurfacePoints(rIntegrationPoints, rOuterLoops, rInnerLoops, all_loops, cell, rIntegrationInfo)) {
                            // The span cannot be split into ruled surfaces: use the Gauss-Green rule.
                            AddGaussGreenPoints(rIntegrationPoints, rOuterLoops, rInnerLoops, all_loops, cell, rIntegrationInfo);
                        }
                    }
                    else if (method == TrimmingMethod::GAUSS_GREEN) {
                        AddGaussGreenPoints(rIntegrationPoints, rOuterLoops, rInnerLoops, all_loops, cell, rIntegrationInfo);
                    }
                    else if (method == TrimmingMethod::KIM) {
                        AddTriangleFanPoints(rIntegrationPoints, rOuterLoops, rInnerLoops, all_loops, cell, rIntegrationInfo);
                    }
                    else {
                        AddPolygonPoints(rIntegrationPoints, clipped_span, rectangle, cell, clip_area, rIntegrationInfo);
                    }

                    if (rIntegrationInfo.GetCompressTrimmedIntegrationPoints()) {
                        CompressSpanPoints(rIntegrationPoints, span_points_begin, all_loops, cell, rIntegrationInfo);
                    }

                    // Check that the weights add up to the area of the clipped span.
                    double sum_of_weights = 0.0;
                    for (IndexType k = span_points_begin; k < rIntegrationPoints.size(); ++k) {
                        sum_of_weights += rIntegrationPoints[k].Weight();
                    }
                    const double area = clip_area * factor * factor;
                    const double area_tolerance = 1e-6 * span_area * factor * factor + 3.0 * tessellation_tolerance * std::sqrt(span_area) * factor;
                    KRATOS_WARNING_IF("BrepTrimmingUtilities", std::abs(sum_of_weights - area) > area_tolerance)
                        << "knot span [" << cell[0] << ", " << cell[1] << "] x [" << cell[2] << ", " << cell[3]
                        << "]: the integration weights sum to " << sum_of_weights
                        << " but the clipped area is " << area << std::endl;
                }
            }
        }
    }

    template<bool TShiftedBoundary>
    Clipper2Lib::Paths64 BrepTrimmingUtilities<TShiftedBoundary>::TessellateLoops(
        const DenseVector<BrepCurveOnSurfacePointerType>& rOuterLoop,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const double Tolerance)
    {
        auto tessellate_loop = [&](const DenseVector<BrepCurveOnSurfacePointerType>& rLoop) {
            Clipper2Lib::Path64 path;
            Clipper2Lib::Point64 int_point;
            int_point.x = static_cast<cInt>(std::numeric_limits<int>::min());
            int_point.y = static_cast<cInt>(std::numeric_limits<int>::min());
            for (IndexType j = 0; j < rLoop.size(); ++j) {
                CurveTessellation<PointerVector<Node>> curve_tesselation;
                auto geometry = *(rLoop[j].get());
                curve_tesselation.Tessellate(geometry, Tolerance, 1, true);
                const auto tesselation = curve_tesselation.GetTessellation();
                for (IndexType u = 0; u < tesselation.size(); ++u) {
                    const auto new_int_point = ToIntPoint(std::get<1>(tesselation[u])[0], std::get<1>(tesselation[u])[1], ClipperFactor);
                    if (!(int_point.x == new_int_point.x && int_point.y == new_int_point.y)) {
                        path.push_back(new_int_point);
                        int_point = new_int_point;
                    }
                }
            }
            return path;
        };

        Clipper2Lib::Paths64 all_loops;
        all_loops.push_back(tessellate_loop(rOuterLoop));
        for (IndexType i = 0; i < rInnerLoops.size(); ++i) {
            all_loops.push_back(tessellate_loop(rInnerLoops[i]));
        }
        return all_loops;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::IsInsideDomain(
        const Clipper2Lib::Paths64& rLoops, const double U, const double V)
    {
        const Clipper2Lib::Point64 point(static_cast<cInt>(U / ClipperFactor), static_cast<cInt>(V / ClipperFactor));
        if (Clipper2Lib::PointInPolygon(point, rLoops[0]) == Clipper2Lib::PointInPolygonResult::IsOutside) return false;
        for (IndexType k = 1; k < rLoops.size(); ++k) {
            if (rLoops[k].empty()) continue;
            if (Clipper2Lib::PointInPolygon(point, rLoops[k]) == Clipper2Lib::PointInPolygonResult::IsInside) return false;
        }
        return true;
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddGaussPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const CellType& rCell,
        IntegrationInfo& rIntegrationInfo)
    {
        const SizeType points_u = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0);
        const SizeType points_v = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1);

        const IndexType initial_size = rIntegrationPoints.size();
        rIntegrationPoints.resize(initial_size + points_u * points_v);
        auto integration_point_iterator = rIntegrationPoints.begin() + initial_size;

        IntegrationPointUtilities::IntegrationPoints2D(
            integration_point_iterator, points_u, points_v, rCell[0], rCell[1], rCell[2], rCell[3]);
    }

    ///@}
    ///@name Ruled surfaces
    ///@{

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::AddRuledSurfacePoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const Clipper2Lib::Paths64& rLoops,
        const CellType& rCell,
        IntegrationInfo& rIntegrationInfo)
    {
        const int max_depth = 6;

        std::vector<RuledSurfacePatch> patches;
        std::vector<CellType> full_cells;

        // Quadtree: a cell is divided until it is empty, full, or cut by a single curve.
        std::function<bool(const CellType&, int)> subdivide = [&](const CellType& rSubCell, const int Depth) -> bool {
            const double a0 = rSubCell[0], a1 = rSubCell[1], b0 = rSubCell[2], b1 = rSubCell[3];

            std::vector<RuledSurfacePatch> cell_patches;
            if (parametrize_local_trimmed_domain(rOuterLoops, rInnerLoops, a0, a1, b0, b1, cell_patches)) {
                if (cell_patches.empty() && IsInsideDomain(rLoops, 0.5 * (a0 + a1), 0.5 * (b0 + b1))) {
                    full_cells.push_back(rSubCell);
                }
                patches.insert(patches.end(), cell_patches.begin(), cell_patches.end());
                return true;
            }
            if (Depth >= max_depth) return false;

            const double am = 0.5 * (a0 + a1), bm = 0.5 * (b0 + b1);
            return subdivide({a0, am, b0, bm}, Depth + 1) && subdivide({am, a1, b0, bm}, Depth + 1)
                && subdivide({a0, am, bm, b1}, Depth + 1) && subdivide({am, a1, bm, b1}, Depth + 1);
        };

        if (!subdivide(rCell, 0)) return false;

        for (const auto& r_full_cell : full_cells) {
            AddGaussPoints(rIntegrationPoints, r_full_cell, rIntegrationInfo);
        }

        const SizeType points_span_u = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0);
        const SizeType points_span_v = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1);
        const SizeType max_points = IntegrationPointUtilities::s_gauss_legendre.size();

        for (const auto& r_patch : patches) {
            bool is_rational = false;
            for (IndexType w = 0; w < r_patch.TrimCurve.Weights.size(); ++w) {
                if (std::abs(r_patch.TrimCurve.Weights[w] - 1.0) > 1e-12) is_rational = true;
            }

            // 2(p+1) points across and (p+1)(q+1) points along the trimming curve of degree q.
            // Rational curves get (p+1) more points along the curve.
            const SizeType q = r_patch.TrimCurve.Degree;
            const SizeType points_u = std::min(2 * points_span_u, max_points);
            const SizeType points_v = std::min(points_span_v * (q + 1) + (is_rational ? points_span_v : 0), max_points);

            std::vector<double> patch_spans_u, patch_spans_v;
            r_patch.Surface->SpansLocalSpace(patch_spans_u, 0);
            r_patch.Surface->SpansLocalSpace(patch_spans_v, 1);

            IntegrationPointsArrayType patch_points(
                (patch_spans_u.size() - 1) * (patch_spans_v.size() - 1) * points_u * points_v);
            auto patch_point_iterator = patch_points.begin();
            for (IndexType su = 0; su + 1 < patch_spans_u.size(); ++su) {
                for (IndexType sv = 0; sv + 1 < patch_spans_v.size(); ++sv) {
                    IntegrationPointUtilities::IntegrationPoints2D(
                        patch_point_iterator, points_u, points_v,
                        patch_spans_u[su], patch_spans_u[su + 1],
                        patch_spans_v[sv], patch_spans_v[sv + 1]);
                }
            }

            // The signed Jacobian is needed, since the ruled surface can overlap itself at concave curves.
            const IndexType initial_size = rIntegrationPoints.size();
            rIntegrationPoints.resize(initial_size + patch_points.size());
            double sum_of_weights = 0.0;
            for (IndexType k = 0; k < patch_points.size(); ++k) {
                array_1d<double, 2> position;
                double det_jacobian;
                EvaluateRuledSurface(r_patch, patch_points[k][0], patch_points[k][1], position, det_jacobian);

                auto& r_point = rIntegrationPoints[initial_size + k];
                r_point[0] = position[0];
                r_point[1] = position[1];
                r_point.Weight() = patch_points[k].Weight() * det_jacobian;
                sum_of_weights += r_point.Weight();
            }
            if (sum_of_weights < 0.0) {
                for (IndexType k = initial_size; k < rIntegrationPoints.size(); ++k) {
                    rIntegrationPoints[k].Weight() *= -1.0;
                }
            }
        }
        return true;
    }

    ///@}
    ///@name Gauss-Green rule, triangle fan and moment fitting
    ///@{

    namespace
    {
        /// Appends points to the integration points.
        template<class TIntegrationPointsArrayType>
        void AppendPoints(TIntegrationPointsArrayType& rIntegrationPoints, const std::vector<TCI::QuadPoint>& rPoints)
        {
            const std::size_t initial_size = rIntegrationPoints.size();
            rIntegrationPoints.resize(initial_size + rPoints.size());
            for (std::size_t k = 0; k < rPoints.size(); ++k) {
                rIntegrationPoints[initial_size + k][0] = rPoints[k].S;
                rIntegrationPoints[initial_size + k][1] = rPoints[k].R;
                rIntegrationPoints[initial_size + k][2] = 0.0;
                rIntegrationPoints[initial_size + k].Weight() = rPoints[k].W;
            }
        }

        /// Exact boundary of the trimmed cell: pieces of the trimming curves and of the cell sides, counter-clockwise.
        /// rBox returns the bounding box {u0, u1, v0, v1} of the trimmed cell.
        template<class TSegmentsType>
        void CollectBoundaryPieces(
            const TSegmentsType& rSegments,
            const std::array<double, 4>& rCell,
            const std::function<bool(double, double)>& rIsInside,
            std::vector<TCI::BoundaryPiece>& rPieces,
            std::array<double, 4>& rBox)
        {
            const double a0 = rCell[0], a1 = rCell[1], b0 = rCell[2], b1 = rCell[3];
            const double h = std::max(a1 - a0, b1 - b0);
            const double eps = 1e-9 * h;

            rPieces.clear();
            rBox = {1e300, -1e300, 1e300, -1e300};
            auto extend_box = [&rBox](const TCI::Point2& rX) {
                rBox[0] = std::min(rBox[0], rX[0]); rBox[1] = std::max(rBox[1], rX[0]);
                rBox[2] = std::min(rBox[2], rX[1]); rBox[3] = std::max(rBox[3], rX[1]);
            };

            // Trimming curves. The points where they meet the sides (south, east, north, west) are stored.
            std::array<std::vector<double>, 4> crossings;
            for (const auto& r_segment : rSegments) {
                const auto p_curve = r_segment.pCurve->pGetCurveOnSurface()->pGetCurve();
                TCI::BoundaryPiece piece;
                piece.Evaluate = [p_curve](const double t, TCI::Point2& rX, TCI::Point2& rDX) {
                    array_1d<double, 3> local_t = ZeroVector(3);
                    local_t[0] = t;
                    std::vector<array_1d<double, 3>> derivatives;
                    p_curve->GlobalSpaceDerivatives(derivatives, local_t, 1);
                    rX = {derivatives[0][0], derivatives[0][1]};
                    rDX = {derivatives[1][0], derivatives[1][1]};
                };
                piece.T0 = r_segment.LocalParameterStart;
                piece.T1 = r_segment.LocalParameterEnd;
                piece.Degree = p_curve->PolynomialDegree(0);
                const Vector weights = p_curve->Weights();
                for (std::size_t k = 0; k < weights.size(); ++k) {
                    if (std::abs(weights[k] - 1.0) > 1e-12) piece.Rational = true;
                }

                for (std::size_t k = 0; k <= 16; ++k) {
                    TCI::Point2 x, dx;
                    piece.Evaluate(piece.T0 + (piece.T1 - piece.T0) * k / 16.0, x, dx);
                    extend_box(x);
                    if (k == 0 || k == 16) {
                        if (std::abs(x[1] - b0) < eps) crossings[0].push_back(x[0]);
                        if (std::abs(x[0] - a1) < eps) crossings[1].push_back(x[1]);
                        if (std::abs(x[1] - b1) < eps) crossings[2].push_back(x[0]);
                        if (std::abs(x[0] - a0) < eps) crossings[3].push_back(x[1]);
                    }
                }
                rPieces.push_back(piece);
            }

            // Parts of the cell sides that lie inside the domain.
            const double side_start[4] = {a0, b0, a0, b0}, side_end[4] = {a1, b1, a1, b1};
            for (std::size_t side = 0; side < 4; ++side) {
                std::vector<double> c = crossings[side];
                c.push_back(side_start[side]);
                c.push_back(side_end[side]);
                std::sort(c.begin(), c.end());
                for (std::size_t k = 0; k + 1 < c.size(); ++k) {
                    if (c[k + 1] - c[k] < eps) continue;
                    const double m = 0.5 * (c[k] + c[k + 1]);
                    TCI::Point2 start, end, probe;
                    if (side == 0)      { start = {c[k], b0}; end = {c[k + 1], b0}; probe = {m, b0 + 1e-7 * h}; }
                    else if (side == 1) { start = {a1, c[k]}; end = {a1, c[k + 1]}; probe = {a1 - 1e-7 * h, m}; }
                    else if (side == 2) { start = {c[k + 1], b1}; end = {c[k], b1}; probe = {m, b1 - 1e-7 * h}; }
                    else                { start = {a0, c[k + 1]}; end = {a0, c[k]}; probe = {a0 + 1e-7 * h, m}; }
                    if (!rIsInside(probe[0], probe[1])) continue;
                    rPieces.push_back(TCI::StraightPiece(start, end));
                    extend_box(start);
                    extend_box(end);
                }
            }
        }

        /// Gauss-Green rule of the trimmed cell. The columns start at the bounding box and follow its shorter side.
        std::vector<TCI::QuadPoint> CreateGaussGreenPoints(
            const std::vector<TCI::BoundaryPiece>& rPieces, const std::array<double, 4>& rBox, const std::size_t Degree)
        {
            const std::size_t direction = (rBox[3] - rBox[2]) < (rBox[1] - rBox[0]) ? 1 : 0;
            std::vector<TCI::QuadPoint> points;
            TCI::GaussGreenRule(rPieces, direction == 0 ? rBox[0] : rBox[2], Degree, points, direction);
            return points;
        }

        /// Polynomial degree that belongs to the number of integration points per span.
        std::size_t IntegrationDegree(const IntegrationInfo& rIntegrationInfo)
        {
            return std::max(rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0),
                            rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1)) - 1;
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddGaussGreenPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const Clipper2Lib::Paths64& rLoops,
        const CellType& rCell,
        IntegrationInfo& rIntegrationInfo)
    {
        const SizeType degree = IntegrationDegree(rIntegrationInfo);
        auto is_inside = [&rLoops](const double U, const double V) { return IsInsideDomain(rLoops, U, V); };

        std::vector<TrimCurveSegment> segments;
        CollectTrimCurveSegmentsForSpan(rOuterLoops, rInnerLoops, rCell[0], rCell[1], rCell[2], rCell[3], segments);

        std::vector<TCI::BoundaryPiece> pieces;
        std::array<double, 4> box;
        CollectBoundaryPieces(segments, rCell, is_inside, pieces, box);
        if (pieces.empty()) return;

        const std::vector<TCI::QuadPoint> points = CreateGaussGreenPoints(pieces, box, degree);

        // Points of the Gauss-Green rule can lie outside the domain: replace them by interior points with positive weights.
        std::vector<TCI::Point2> candidates;
        for (const auto& r_point : points) {
            if (is_inside(r_point.S, r_point.R)) candidates.push_back({r_point.S, r_point.R});
        }
        std::vector<TCI::QuadPoint> fitted_points;
        double residual;
        if (TCI::CompressMomentFitting(points, rCell, box, 2 * degree, is_inside, fitted_points, residual, candidates)) {
            AppendPoints(rIntegrationPoints, fitted_points);
        } else {
            KRATOS_WARNING("BrepTrimmingUtilities") << "knot span [" << rCell[0] << ", " << rCell[1] << "] x [" << rCell[2] << ", " << rCell[3]
                << "]: moment fitting did not converge (residual " << residual << "), the Gauss-Green rule is used directly." << std::endl;
            AppendPoints(rIntegrationPoints, points);
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddTriangleFanPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const Clipper2Lib::Paths64& rLoops,
        const CellType& rCell,
        IntegrationInfo& rIntegrationInfo)
    {
        const int max_depth = 6;
        const SizeType degree = IntegrationDegree(rIntegrationInfo);
        auto is_inside = [&rLoops](const double U, const double V) { return IsInsideDomain(rLoops, U, V); };

        std::function<void(const CellType&, int)> add_cell = [&](const CellType& rSubCell, const int Depth) {
            const double a0 = rSubCell[0], a1 = rSubCell[1], b0 = rSubCell[2], b1 = rSubCell[3];

            std::vector<TrimCurveSegment> segments;
            CollectTrimCurveSegmentsForSpan(rOuterLoops, rInnerLoops, a0, a1, b0, b1, segments);

            std::vector<TCI::BoundaryPiece> pieces;
            std::array<double, 4> box;
            CollectBoundaryPieces(segments, rSubCell, is_inside, pieces, box);
            if (pieces.empty()) return;

            // Candidates for the apex: centroid of the trimmed cell and the cell corners inside the domain.
            double area = 0.0, moment_u = 0.0, moment_v = 0.0;
            for (const auto& r_point : CreateGaussGreenPoints(pieces, box, degree)) {
                area += r_point.W;
                moment_u += r_point.W * r_point.S;
                moment_v += r_point.W * r_point.R;
            }
            std::vector<TCI::Point2> apexes;
            if (area > 0.0) apexes.push_back({moment_u / area, moment_v / area});
            const double shift = 1e-7 * std::max(a1 - a0, b1 - b0);
            if (is_inside(a0 + shift, b0 + shift)) apexes.push_back({a0, b0});
            if (is_inside(a1 - shift, b0 + shift)) apexes.push_back({a1, b0});
            if (is_inside(a1 - shift, b1 - shift)) apexes.push_back({a1, b1});
            if (is_inside(a0 + shift, b1 - shift)) apexes.push_back({a0, b1});

            std::vector<TCI::QuadPoint> best_fan;
            double best_quality = -1e300;
            for (const auto& r_apex : apexes) {
                std::vector<TCI::QuadPoint> fan;
                std::array<double, 2> min_max_det;
                TCI::FanRule(pieces, r_apex, degree, fan, min_max_det);
                if (min_max_det[0] > best_quality) {
                    best_quality = min_max_det[0];
                    best_fan.swap(fan);
                }
            }

            // Without an apex that sees the whole boundary, the cell is divided.
            const bool is_star_shaped = best_quality > -1e-12;
            const bool has_curved_piece = std::any_of(pieces.begin(), pieces.end(),
                [](const TCI::BoundaryPiece& rPiece) { return rPiece.Degree != 1 || rPiece.Rational; });
            if (!is_star_shaped && has_curved_piece && Depth < max_depth) {
                const double am = 0.5 * (a0 + a1), bm = 0.5 * (b0 + b1);
                add_cell({a0, am, b0, bm}, Depth + 1);
                add_cell({am, a1, b0, bm}, Depth + 1);
                add_cell({a0, am, bm, b1}, Depth + 1);
                add_cell({am, a1, bm, b1}, Depth + 1);
                return;
            }
            KRATOS_WARNING_IF("BrepTrimmingUtilities", !is_star_shaped) << "cell [" << a0 << ", " << a1 << "] x [" << b0 << ", " << b1
                << "] is not star-shaped: the triangle fan has negative weights." << std::endl;
            AppendPoints(rIntegrationPoints, best_fan);
        };

        add_cell(rCell, 0);
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::CompressSpanPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const IndexType SpanPointsBegin,
        const Clipper2Lib::Paths64& rLoops,
        const CellType& rCell,
        IntegrationInfo& rIntegrationInfo)
    {
        const SizeType degree = 2 * IntegrationDegree(rIntegrationInfo);
        if (rIntegrationPoints.size() - SpanPointsBegin <= (degree + 1) * (degree + 1)) return;

        auto is_inside = [&rLoops](const double U, const double V) { return IsInsideDomain(rLoops, U, V); };

        std::vector<TCI::QuadPoint> points;
        std::vector<TCI::Point2> candidates;
        std::array<double, 4> box = {1e300, -1e300, 1e300, -1e300};
        for (IndexType k = SpanPointsBegin; k < rIntegrationPoints.size(); ++k) {
            const double u = rIntegrationPoints[k][0], v = rIntegrationPoints[k][1], w = rIntegrationPoints[k].Weight();
            points.push_back({u, v, w});
            if (w <= 0.0) continue;
            box[0] = std::min(box[0], u); box[1] = std::max(box[1], u);
            box[2] = std::min(box[2], v); box[3] = std::max(box[3], v);
            if (is_inside(u, v)) candidates.push_back({u, v});
        }

        // The original points are kept if the moment fitting does not converge.
        std::vector<TCI::QuadPoint> fitted_points;
        double residual;
        if (box[0] <= box[1] && TCI::CompressMomentFitting(points, rCell, box, degree, is_inside, fitted_points, residual, candidates)) {
            rIntegrationPoints.resize(SpanPointsBegin);
            AppendPoints(rIntegrationPoints, fitted_points);
        }
    }

    ///@}
    ///@name AGIP and triangulation
    ///@{

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddPolygonPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const Clipper2Lib::Paths64& rClippedSpan,
        const Clipper2Lib::Rect64& rRectangle,
        const CellType& rCell,
        const double ClipArea,
        IntegrationInfo& rIntegrationInfo)
    {
        using TrimmingMethod = IntegrationInfo::TrimmingMethod;
        const TrimmingMethod method = rIntegrationInfo.GetTrimmingMethod();
        const bool use_agip = method == TrimmingMethod::AGIP || method == TrimmingMethod::AGIP_ORIGINAL;
        const bool use_original = method == TrimmingMethod::AGIP_ORIGINAL || method == TrimmingMethod::TRIANGULATION_ORIGINAL;

        for (IndexType i_piece = 0; i_piece < rClippedSpan.size(); ++i_piece) {
            std::list<c_vector<double, 2>> polygon;
            orientation replaced_border = od_none;

            // AGIP needs a single cut that replaces one side of the knot span, otherwise the piece is triangulated.
            if (use_agip && CreateAgipPolygon(rClippedSpan[i_piece], rRectangle, polygon, replaced_border)) {
                if (use_original) {
                    AddOriginalAgipPoints(rIntegrationPoints, polygon, replaced_border, rIntegrationInfo);
                } else {
                    AddAgipPoints(rIntegrationPoints, polygon, rCell[2], rIntegrationInfo);
                }
            } else {
                const IndexType initial_size = rIntegrationPoints.size();
                AddTriangulationPoints(rIntegrationPoints, rClippedSpan, i_piece, rRectangle, use_original, rIntegrationInfo);
                if (use_original) {
                    EliminateTriangulationPoints(rIntegrationPoints, initial_size, rCell, ClipArea, rIntegrationInfo);
                }
            }
        }
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::CreateAgipPolygon(
        const Clipper2Lib::Path64& rPiece,
        const Clipper2Lib::Rect64& rRectangle,
        std::list<c_vector<double, 2>>& rPolygon,
        orientation& rReplacedBorder)
    {
        // Count how often the piece leaves the border of the knot span.
        auto on_border = [&rRectangle](const Clipper2Lib::Point64& rPoint) {
            return rPoint.x == rRectangle.left || rPoint.x == rRectangle.right
                || rPoint.y == rRectangle.top || rPoint.y == rRectangle.bottom;
        };
        IndexType number_of_cuts = 0;
        bool previous_on_border = on_border(rPiece.back());
        for (const auto& r_point : rPiece) {
            const bool current_on_border = on_border(r_point);
            if (previous_on_border && !current_on_border) ++number_of_cuts;
            previous_on_border = current_on_border;
        }
        if (number_of_cuts != 1) return false;

        // Remove the corners of the knot span, only the trimming curve remains.
        const std::vector<Clipper2Lib::Point64> corners = {
            {rRectangle.left, rRectangle.top}, {rRectangle.left, rRectangle.bottom},
            {rRectangle.right, rRectangle.top}, {rRectangle.right, rRectangle.bottom}};
        std::vector<Clipper2Lib::Point64> curve_points;
        for (const auto& r_point : rPiece) {
            const bool is_corner = std::any_of(corners.begin(), corners.end(), [&r_point](const Clipper2Lib::Point64& rCorner) {
                return std::sqrt((r_point.x - rCorner.x) * (r_point.x - rCorner.x) + (r_point.y - rCorner.y) * (r_point.y - rCorner.y)) < 100;
            });
            if (!is_corner) curve_points.push_back(r_point);
        }
        if (curve_points.back() == rPiece.back() && curve_points.front() == rPiece.front()) {
            const Clipper2Lib::Point64 last = curve_points.back();
            curve_points.pop_back();
            curve_points.insert(curve_points.begin(), last);
        }

        for (const auto& r_point : curve_points) {
            const array_1d<double, 2> point = IntPointToDoublePoint(r_point, ClipperFactor);
            c_vector<double, 2> polygon_point;
            polygon_point[0] = point[0];
            polygon_point[1] = point[1];
            rPolygon.push_back(polygon_point);
        }

        c_vector<double, 4> borders;
        borders[0] = rRectangle.bottom * ClipperFactor;
        borders[1] = rRectangle.right * ClipperFactor;
        borders[2] = rRectangle.top * ClipperFactor;
        borders[3] = rRectangle.left * ClipperFactor;

        std::list<c_vector<double, 2>>::iterator iter;
        if (!check_polygon(rPolygon, borders, rReplacedBorder, iter)) return false;

        create_trimmed_domain(rPolygon, borders, rReplacedBorder);
        return true;
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddAgipPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const std::list<c_vector<double, 2>>& rPolygon,
        const double VBase,
        IntegrationInfo& rIntegrationInfo)
    {
        const std::vector<c_vector<double, 2>> polygon(rPolygon.begin(), rPolygon.end());
        const auto& r_gauss_u = IntegrationPointUtilities::s_gauss_legendre[rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0)];
        const auto& r_gauss_v = IntegrationPointUtilities::s_gauss_legendre[rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1)];

        // Signed trapezoid between each edge of the polygon and the line v = VBase.
        std::vector<TCI::QuadPoint> points;
        double sum_of_weights = 0.0;
        for (IndexType e = 0; e < polygon.size(); ++e) {
            const auto& r_a = polygon[e];
            const auto& r_b = polygon[(e + 1) % polygon.size()];
            const double du = r_a[0] - r_b[0];
            if (std::abs(du) < 1e-14) continue;
            for (const auto& r_t : r_gauss_u) {
                const double u = r_a[0] + (r_b[0] - r_a[0]) * r_t[0];
                const double height = r_a[1] + (r_b[1] - r_a[1]) * r_t[0] - VBase;
                if (std::abs(height) < 1e-14) continue;
                for (const auto& r_s : r_gauss_v) {
                    points.push_back({u, VBase + height * r_s[0], du * r_t[1] * height * r_s[1]});
                    sum_of_weights += points.back().W;
                }
            }
        }
        if (sum_of_weights < 0.0) {
            for (auto& r_point : points) r_point.W *= -1.0;
        }
        AppendPoints(rIntegrationPoints, points);
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddOriginalAgipPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        std::list<c_vector<double, 2>>& rPolygon,
        const orientation ReplacedBorder,
        IntegrationInfo& rIntegrationInfo)
    {
        // Gauss points on [-1, 1]
        auto gauss_points = [](const SizeType NumberOfPoints) {
            std::vector<c_vector<double, 2>> points;
            for (const auto& r_point : IntegrationPointUtilities::s_gauss_legendre[NumberOfPoints - 1]) {
                c_vector<double, 2> point;
                point[0] = r_point[0] * 2 - 1;
                point[1] = r_point[1] * 2;
                points.push_back(point);
            }
            return points;
        };
        std::vector<c_vector<double, 2>> gauss_u = gauss_points(rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0));
        std::vector<c_vector<double, 2>> gauss_v = gauss_points(rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1));
        if (ReplacedBorder == od_west || ReplacedBorder == od_east) std::swap(gauss_u, gauss_v);

        c_vector<double, 4> bounding_box; // north, east, south, west
        compute_bounding_box(rPolygon, bounding_box);
        const double u1 = bounding_box(3);
        const double u2 = bounding_box(1);
        const double v1 = bounding_box(2);
        const double v2 = bounding_box(0);

        // Map the polygon to the Gauss space, such that the replaced border is at the top.
        c_vector<double, 2> shifts, scales;
        shifts(0) = (u2 + u1) / 2.0;
        shifts(1) = (v2 + v1) / 2.0;
        scales(0) = 2.0 / (u2 - u1);
        scales(1) = 2.0 / (v2 - v1);

        double cosine = 1.0, sine = 0.0; // north
        if (ReplacedBorder == od_east) { cosine = 0.0; sine = 1.0; }
        else if (ReplacedBorder == od_south) { cosine = -1.0; sine = 0.0; }
        else if (ReplacedBorder == od_west) { cosine = 0.0; sine = -1.0; }

        c_matrix<double, 2, 2> rotation;
        rotation.clear();
        rotation(0, 0) = cosine; rotation(0, 1) = -sine;
        rotation(1, 0) = sine;   rotation(1, 1) = cosine;
        map_polygon(rPolygon, rotation, shifts, scales);

        // Height of the polygon at the Gauss points, from right to left. Entries with even index are the strip borders.
        std::vector<double> heights(gauss_u.size());
        std::vector<c_vector<double, 2>> evaluation_points(2 * gauss_u.size() + 1);
        double strip_border = 1.0;
        evaluation_points[0](0) = strip_border;
        for (IndexType i = 0; i < gauss_u.size(); ++i) {
            const auto& r_gauss_point = gauss_u[gauss_u.size() - 1 - i];
            evaluation_points[2 * i + 1](0) = r_gauss_point(0) + 1e-10; // avoids hitting a vertex
            strip_border -= r_gauss_point(1);
            evaluation_points[2 * i + 2](0) = strip_border;
        }
        evaluation_points.back()(0) = -1.0;
        comp_heights_and_correction(rPolygon, evaluation_points, heights);

        // Gauss points scaled with the heights
        std::vector<std::vector<c_vector<double, 2>>> points(gauss_u.size(), std::vector<c_vector<double, 2>>(gauss_v.size()));
        std::vector<std::vector<double>> weights(gauss_u.size(), std::vector<double>(gauss_v.size()));
        for (IndexType i = 0; i < gauss_u.size(); ++i) {
            const double height = heights[gauss_u.size() - 1 - i];
            for (IndexType j = 0; j < gauss_v.size(); ++j) {
                points[i][j](0) = gauss_u[i](0);
                points[i][j](1) = (gauss_v[j](0) + 1.0) * height * 0.5 - 1.0;
                weights[i][j] = gauss_u[i](1) * gauss_v[j](1) * (height * 0.5);
            }
        }

        // Map the points back to the knot span.
        rotation(0, 1) = sine;
        rotation(1, 0) = -sine;
        scales(0) = (u2 - u1) / 2.0;
        scales(1) = (v2 - v1) / 2.0;
        map_quadrature_points(points, rotation, shifts, scales);

        const double det_jacobian = (u2 - u1) * (v2 - v1) * 0.25;
        for (IndexType i = 0; i < points.size(); ++i) {
            for (IndexType j = 0; j < points[i].size(); ++j) {
                rIntegrationPoints.push_back(IntegrationPointType(points[i][j](0), points[i][j](1), det_jacobian * weights[i][j]));
            }
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::AddTriangulationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const Clipper2Lib::Paths64& rClippedSpan,
        const IndexType PieceIndex,
        const Clipper2Lib::Rect64& rRectangle,
        const bool UseOriginal,
        IntegrationInfo& rIntegrationInfo)
    {
        const double factor = ClipperFactor;
        const double span_area = std::abs(Clipper2Lib::Area(rRectangle.AsPath()));

        auto signed_area = [](const Clipper2Lib::Path64& rPath) {
            double area = 0.0;
            for (IndexType k = 0; k < rPath.size(); ++k) {
                const auto& r_p = rPath[k];
                const auto& r_q = rPath[(k + 1) % rPath.size()];
                area += static_cast<double>(r_p.x) * static_cast<double>(r_q.y) - static_cast<double>(r_q.x) * static_cast<double>(r_p.y);
            }
            return 0.5 * area;
        };

        // The largest piece is always an outer boundary. Pieces with the opposite orientation are holes.
        double largest_area = 0.0;
        for (const auto& r_piece : rClippedSpan) {
            const double area = signed_area(r_piece);
            if (std::abs(area) > std::abs(largest_area)) largest_area = area;
        }

        // Insert vertices that lie on another edge into this edge, so that every touching point is a repeated vertex.
        const Clipper2Lib::Path64& r_piece = rClippedSpan[PieceIndex];
        Clipper2Lib::Path64 refined_piece;
        for (IndexType e = 0; e < r_piece.size(); ++e) {
            const auto& r_a = r_piece[e];
            const auto& r_b = r_piece[(e + 1) % r_piece.size()];
            refined_piece.push_back(r_a);
            const double edge_x = static_cast<double>(r_b.x - r_a.x);
            const double edge_y = static_cast<double>(r_b.y - r_a.y);
            const double squared_length = edge_x * edge_x + edge_y * edge_y;
            if (squared_length <= 0.0) continue;
            std::vector<std::pair<double, Clipper2Lib::Point64>> points_on_edge;
            for (const auto& r_v : r_piece) {
                if (r_v == r_a || r_v == r_b) continue;
                if (static_cast<__int128>(r_b.x - r_a.x) * (r_v.y - r_a.y) - static_cast<__int128>(r_b.y - r_a.y) * (r_v.x - r_a.x) != 0) continue;
                const double t = (static_cast<double>(r_v.x - r_a.x) * edge_x + static_cast<double>(r_v.y - r_a.y) * edge_y) / squared_length;
                if (t > 0.0 && t < 1.0) points_on_edge.push_back({t, r_v});
            }
            std::sort(points_on_edge.begin(), points_on_edge.end(), [](const auto& rL, const auto& rR) { return rL.first < rR.first; });
            for (const auto& r_point : points_on_edge) refined_piece.push_back(r_point.second);
        }

        // Split the piece into simple loops at the repeated vertices.
        std::vector<Clipper2Lib::Path64> simple_loops;
        Clipper2Lib::Path64 open_loop;
        for (const auto& r_point : refined_piece) {
            const auto it = std::find(open_loop.begin(), open_loop.end(), r_point);
            if (it != open_loop.end()) {
                const Clipper2Lib::Path64 loop(it, open_loop.end());
                if (loop.size() >= 3) simple_loops.push_back(loop);
                open_loop.erase(it + 1, open_loop.end());
            } else {
                open_loop.push_back(r_point);
            }
        }
        if (open_loop.size() >= 3) simple_loops.push_back(open_loop);

        // If the triangles do not cover the polygon, it is divided into four quadrants.
        std::function<void(const Clipper2Lib::Path64&, const Clipper2Lib::Rect64&, int, std::vector<Matrix>&)> triangulate =
            [&](const Clipper2Lib::Path64& rPath, const Clipper2Lib::Rect64& rQuadrant, const int Depth, std::vector<Matrix>& rTriangles) {
            std::vector<Matrix> path_triangles;
            Triangulate_OPT(rPath, path_triangles, factor, span_area, UseOriginal);
            double triangles_area = 0.0;
            for (const auto& r_triangle : path_triangles) triangles_area += GetAreaOfTriangle(r_triangle);
            const double polygon_area = std::abs(signed_area(rPath)) * factor * factor;
            if (std::abs(triangles_area - polygon_area) <= 1e-10 * span_area * factor * factor || Depth >= 12) {
                rTriangles.insert(rTriangles.end(), path_triangles.begin(), path_triangles.end());
                return;
            }
            const auto middle_x = (rQuadrant.left + rQuadrant.right) / 2;
            const auto middle_y = (rQuadrant.top + rQuadrant.bottom) / 2;
            const Clipper2Lib::Rect64 quadrants[4] = {
                Clipper2Lib::Rect64(rQuadrant.left, rQuadrant.top, middle_x, middle_y),
                Clipper2Lib::Rect64(middle_x, rQuadrant.top, rQuadrant.right, middle_y),
                Clipper2Lib::Rect64(rQuadrant.left, middle_y, middle_x, rQuadrant.bottom),
                Clipper2Lib::Rect64(middle_x, middle_y, rQuadrant.right, rQuadrant.bottom)};
            for (const auto& r_quadrant : quadrants) {
                const Clipper2Lib::Paths64 parts = Clipper2Lib::Intersect(
                    Clipper2Lib::Paths64{rPath}, Clipper2Lib::Paths64{r_quadrant.AsPath()}, Clipper2Lib::FillRule::NonZero);
                for (auto part : parts) {
                    const double area = signed_area(part);
                    if (std::abs(area) < 1e-30) continue;
                    if (area < 0.0) std::reverse(part.begin(), part.end());
                    part = Clipper2Lib::TrimCollinear(part, false);
                    if (part.size() >= 3) triangulate(part, r_quadrant, Depth + 1, rTriangles);
                }
            }
        };

        std::vector<Matrix> triangles;
        for (auto& r_loop : simple_loops) {
            const double loop_area = signed_area(r_loop);
            if (std::abs(loop_area) < 1e-30) continue;

            // The triangulation needs a counter-clockwise loop without collinear points.
            if (loop_area < 0.0) std::reverse(r_loop.begin(), r_loop.end());
            r_loop = Clipper2Lib::TrimCollinear(r_loop, false);
            if (r_loop.size() < 3) continue;

            std::vector<Matrix> loop_triangles;
            triangulate(r_loop, rRectangle, 0, loop_triangles);

            // Triangles of holes are reversed to obtain negative weights.
            const bool is_hole = loop_area * largest_area < 0.0;
            for (auto& r_triangle : loop_triangles) {
                if (is_hole) {
                    std::swap(r_triangle(1, 0), r_triangle(2, 0));
                    std::swap(r_triangle(1, 1), r_triangle(2, 1));
                }
                triangles.push_back(r_triangle);
            }
        }

        // The highest available triangle rule is used, the original rule has p + 1 as index.
        const SizeType rule = UseOriginal
            ? std::max(rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0), rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1))
            : IntegrationPointUtilities::s_gauss_triangle.size() - 1;

        const IndexType initial_size = rIntegrationPoints.size();
        rIntegrationPoints.resize(initial_size + triangles.size() * IntegrationPointUtilities::s_gauss_triangle[rule].size());
        auto integration_point_iterator = rIntegrationPoints.begin() + initial_size;
        for (const auto& r_triangle : triangles) {
            IntegrationPointUtilities::IntegrationPointsTriangle2D(
                integration_point_iterator, rule,
                r_triangle(0, 0), r_triangle(1, 0), r_triangle(2, 0),
                r_triangle(0, 1), r_triangle(1, 1), r_triangle(2, 1));
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::EliminateTriangulationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const IndexType PointsBegin,
        const CellType& rCell,
        const double ClipArea,
        IntegrationInfo& rIntegrationInfo)
    {
        // Only pieces with few points are reduced (modified from Meßmer et al., 2022).
        const SizeType min_number_of_points = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0) * rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1);
        if (rIntegrationPoints.size() - PointsBegin >= min_number_of_points) return;

        IntegrationPointsArrayType points(rIntegrationPoints.begin() + PointsBegin, rIntegrationPoints.end());
        IntegrationPointsArrayType reduced_points;

        Vector constant_terms;
        ComputeConstantTerms(constant_terms, points, rCell[0], rCell[1], rCell[2], rCell[3], rIntegrationInfo);
        PointElimination(constant_terms, points, reduced_points,
            rCell[0], rCell[1], rCell[2], rCell[3], rIntegrationInfo, ClipArea * ClipperFactor * ClipperFactor);

        rIntegrationPoints.resize(PointsBegin);
        rIntegrationPoints.insert(rIntegrationPoints.end(), reduced_points.begin(), reduced_points.end());
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::ComputeSpanTriangulation(
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const double u0,
        const double u1,
        const double v0,
        const double v1,
        bool& rIsTrimmed,
        std::vector<Matrix>& rTriangles)
    {
        using namespace Clipper2Lib;

        rTriangles.clear();
        rIsTrimmed = true; // assume trimmed unless proven otherwise

        const double factor = 1e-10;

        for (IndexType i_outer_loops = 0; i_outer_loops < rOuterLoops.size(); ++i_outer_loops)
        {
            Paths64 all_loops(1 + rInnerLoops.size());

            Point64 int_point;
            int_point.x = static_cast<cInt>(std::numeric_limits<int>::min());
            int_point.y = static_cast<cInt>(std::numeric_limits<int>::min());

            for (IndexType j = 0; j < rOuterLoops[i_outer_loops].size(); ++j)
            {
                CurveTessellation<PointerVector<Node>> curve_tesselation;
                auto geometry_outer = *(rOuterLoops[i_outer_loops][j].get());

                curve_tesselation.Tessellate(geometry_outer, 0.001, 1, true);
                auto tesselation = curve_tesselation.GetTessellation();

                for (IndexType u = 0; u < tesselation.size(); ++u)
                {
                    auto new_int_point = BrepTrimmingUtilities::ToIntPoint(
                        std::get<1>(tesselation[u])[0],
                        std::get<1>(tesselation[u])[1],
                        factor);

                    if (!(int_point.x == new_int_point.x && int_point.y == new_int_point.y))
                    {
                        all_loops[0].push_back(new_int_point); 
                        int_point = new_int_point;
                    }
                }
            }

            for (IndexType i_inner_loops = 0; i_inner_loops < rInnerLoops.size(); ++i_inner_loops)
            {
                int_point.x = static_cast<cInt>(std::numeric_limits<int>::min());
                int_point.y = static_cast<cInt>(std::numeric_limits<int>::min());

                for (IndexType j = 0; j < rInnerLoops[i_inner_loops].size(); ++j)
                {
                    CurveTessellation<PointerVector<Node>> curve_tesselation;
                    auto geometry_inner = *(rInnerLoops[i_inner_loops][j].get());

                    curve_tesselation.Tessellate(geometry_inner, 0.001, 1, true);
                    auto tesselation = curve_tesselation.GetTessellation();

                    for (IndexType u = 0; u < tesselation.size(); ++u)
                    {
                        auto new_int_point = BrepTrimmingUtilities::ToIntPoint(
                            std::get<1>(tesselation[u])[0],
                            std::get<1>(tesselation[u])[1],
                            factor);

                        if (!(int_point.x == new_int_point.x && int_point.y == new_int_point.y))
                        {
                            all_loops[i_inner_loops + 1].push_back(new_int_point);
                            int_point = new_int_point;
                        }
                    }
                }
            }

            // Clip with knot span (rectangle)
            Rect64 rectangle(
                static_cast<cInt>(u0 / factor),
                static_cast<cInt>(v0 / factor),
                static_cast<cInt>(u1 / factor),
                static_cast<cInt>(v1 / factor));

            Paths64 solution_outer = RectClip(rectangle, all_loops);

            const double span_area = std::abs(Area(rectangle.AsPath()));

            if (solution_outer.empty())
                continue;

            double clip_area = std::abs(Area(solution_outer[0]));
            for (IndexType k = 1; k < solution_outer.size(); ++k)
                clip_area -= std::abs(Area(solution_outer[k]));

            // Subtract inner loops
            Clipper64 clipper_operation_inner;
            clipper_operation_inner.AddSubject(solution_outer);

            Paths64 solution_inner;
            clipper_operation_inner.Execute(
                ClipType::Difference,
                FillRule::NonZero,
                solution_inner);

            // Classify the knot span
            if (clip_area / span_area < 1e-6)
            {
                continue; // empty for this outer loop
            }

            if (std::abs(1.0 - clip_area / span_area) < 1e-6)
            {
                // FULL → not trimmed
                rIsTrimmed = false;

                Matrix tri1(3,2), tri2(3,2);

                tri1(0,0)=u0; tri1(0,1)=v0;
                tri1(1,0)=u1; tri1(1,1)=v0;
                tri1(2,0)=u1; tri1(2,1)=v1;

                tri2(0,0)=u0; tri2(0,1)=v0;
                tri2(1,0)=u1; tri2(1,1)=v1;
                tri2(2,0)=u0; tri2(2,1)=v1;

                rTriangles.push_back(tri1);
                rTriangles.push_back(tri2);
            }
            else
            {
                rIsTrimmed = true;

                for (IndexType i = 0; i < solution_inner.size(); ++i)
                {
                    BrepTrimmingUtilities::Triangulate_OPT(
                        solution_inner[i],
                        rTriangles,
                        factor,
                        span_area);
                }
            }
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::ComputeConstantTerms(
        Vector& rConstantTerms, IntegrationPointsArrayType& rElementIntegrationPoints,
        double U0, double U1, double V0, double V1,
        IntegrationInfo& rIntegrationInfo
        )
    {
        // Initialize const variables.
        const IndexType order_u = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0) - 1;
        const IndexType order_v = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1) - 1;


        const IndexType number_of_functions = (order_u + 1) * (order_v + 1);

        // Resize constant terms.
        rConstantTerms.resize(number_of_functions, false);
        std::fill( rConstantTerms.begin(),rConstantTerms.end(), 0.0);

        // Loop over all boundary integration points.
        IndexType row_index = 0UL;
        typename IntegrationPointsArrayType::iterator integration_point_iterator = rElementIntegrationPoints.begin();

        for (IndexType i = 0; i < rElementIntegrationPoints.size(); ++i)
        {
            // For all functions
            row_index = 0;
            const double weight = (*integration_point_iterator).Weight();
            for( IndexType i_x = 0; i_x <= order_u; ++i_x){
                for( IndexType i_y = 0; i_y <= order_v; ++i_y ){
                    // Assemble RHS
                    const double value = Polynomial::f_x((*integration_point_iterator)[0], i_x, U0, U1)
                                       * Polynomial::f_x((*integration_point_iterator)[1], i_y, V0, V1);
                    rConstantTerms[row_index] += value * weight;
                    row_index++;
                }
            }
            // Get next iterator
            integration_point_iterator++;
        }
    }

    template<bool TShiftedBoundary>
    double BrepTrimmingUtilities<TShiftedBoundary>::PointElimination(
        Vector& rConstantTerms, IntegrationPointsArrayType& rElementIntegrationPoints,
        IntegrationPointsArrayType& rElementNewIntegrationPoints,
        double U0, double U1, double V0, double V1,
        IntegrationInfo& rIntegrationInfo,
        const double clip_area
        )
    {
        /// Initialize variables.
        const SizeType order_u = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0) - 1;
        const SizeType order_v = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1) - 1;


        const IndexType number_of_functions = (order_u + 1) * (order_v+1);
        const IndexType min_number_of_points = order_u*order_v;

        const double targeted_residual = 1e-14;
        double global_residual = std::numeric_limits<double>::min();
        double prev_residual = 0.0;
        const SizeType maximum_iteration = 1000UL;
        SizeType number_iterations = 0UL;
        bool point_is_eliminated = false;
        IntegrationPointsArrayType prev_solution{};

        // If any point is eliminated, we must run another moment fitting loop, to guarantee that the weights are correct.
        // Also keep iterating, until targeted_residual is stepped over.
        while( point_is_eliminated || (global_residual < targeted_residual && number_iterations < maximum_iteration) ){
            point_is_eliminated = false;
            global_residual = MomentFitting(rConstantTerms, rElementIntegrationPoints, U0, U1, V0, V1, rIntegrationInfo, clip_area);

            if( number_iterations == 0UL){
                /// In first iteration, revome all points but #number_of_functions
                // Sort integration points according to weight.
                std::sort(rElementIntegrationPoints.begin(), rElementIntegrationPoints.end(), [](const IntegrationPointType& point_a, const IntegrationPointType& point_b) -> bool {
                    return point_a.Weight() > point_b.Weight();
                });
                // Only keep #number_of_functions integration points.
                rElementIntegrationPoints.erase(rElementIntegrationPoints.begin()+number_of_functions, rElementIntegrationPoints.end());

                // Additionally remove all points that are zero.
                rElementIntegrationPoints.erase(std::remove_if(rElementIntegrationPoints.begin(), rElementIntegrationPoints.end(), [](const IntegrationPointType& point) {
                    return point.Weight() < 1e-14; }), rElementIntegrationPoints.end());

                // Stop if no points are left.
                if( rElementIntegrationPoints.size() == 0 )
                    break;

                point_is_eliminated = true;
            }
            else if( global_residual < targeted_residual && number_iterations < maximum_iteration){
                // Store solution, in previous solution
                prev_solution.clear();
                prev_solution.insert(prev_solution.begin(), rElementIntegrationPoints.begin(), rElementIntegrationPoints.end());
                prev_residual = global_residual;

                // Find min and max weights.
                auto min_value_it = rElementIntegrationPoints.begin();
                double min_value = std::numeric_limits<double>::max();
                double max_value = std::numeric_limits<double>::lowest();
                const auto begin_it = rElementIntegrationPoints.begin();
                for(IndexType i = 0; i < rElementIntegrationPoints.size(); i++){
                    auto it = begin_it + i;
                    if( it->Weight() < min_value ) {
                        min_value_it = it;
                        min_value = it->Weight();
                    }
                    if( it->Weight() > max_value ) {
                        max_value = it->Weight();
                    }
                }

                // Remove points that are very small (< EPS1*max_value)
                // However, always keep #min_number_of_points.
                SizeType counter = 0;
                for(IndexType i = 0; i < rElementIntegrationPoints.size(); i++){
                    auto it = begin_it + i;
                    if( it->Weight() < 1e-8*max_value && rElementIntegrationPoints.size() > min_number_of_points){
                        rElementIntegrationPoints.erase(it);
                        point_is_eliminated = true;
                        counter++;
                    }
                }
                // If nothing was removed, remove at least one points.
                if( counter == 0 && rElementIntegrationPoints.size() > min_number_of_points){
                    rElementIntegrationPoints.erase(min_value_it);
                    point_is_eliminated = true;
                }

                // Leave loop in next iteration. Note if point_is_eliminated the moment fitting equation is solved again.
                if( rElementIntegrationPoints.size() <= min_number_of_points ){
                    number_iterations = maximum_iteration + 10;
                }
            }
            number_iterations++;
        }
        if( (global_residual >= targeted_residual && prev_solution.size() > 0) || number_iterations > maximum_iteration ) {
            // Return previous solution.
            rElementNewIntegrationPoints.insert(rElementNewIntegrationPoints.begin(), prev_solution.begin(), prev_solution.end());
            rElementNewIntegrationPoints.erase(std::remove_if(rElementNewIntegrationPoints.begin(), rElementNewIntegrationPoints.end(), [](const IntegrationPointType& point) {
                return point.Weight() < 1e-14; }), rElementNewIntegrationPoints.end());

            return prev_residual;
        }
        else{
            // Return current solution.
            rElementNewIntegrationPoints.insert(rElementNewIntegrationPoints.begin(), rElementIntegrationPoints.begin(), rElementIntegrationPoints.end());
            rElementNewIntegrationPoints.erase(std::remove_if(rElementNewIntegrationPoints.begin(), rElementNewIntegrationPoints.end(), [](const IntegrationPointType& point) {
                return point.Weight() < 1e-14; }), rElementNewIntegrationPoints.end());

            return global_residual;
        }
    }

    template<bool TShiftedBoundary>
    double BrepTrimmingUtilities<TShiftedBoundary>::MomentFitting(
        Vector& rConstantTerms, IntegrationPointsArrayType& rElementIntegrationPoints,
        double U0, double U1, double V0, double V1,
        IntegrationInfo& rIntegrationInfo,
        const double clip_area
        )
    {
        // Initialize variables
        const double jacobian_x = 1.0;
        const double jacobian_y = 1.0;

        const IndexType order_u = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0) - 1;
        const IndexType order_v = rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1) - 1;


        const IndexType number_of_functions = (order_u + 1) * (order_v + 1);
        const IndexType number_reduced_points = rElementIntegrationPoints.size();

        /// Assemble moment fitting matrix.
        Matrix fitting_matrix(number_of_functions, number_reduced_points);
        IndexType row_index = 0;

        for( IndexType i_x = 0; i_x <= order_u; ++i_x){
            for( IndexType i_y = 0; i_y <= order_v; ++i_y ){
                // Loop over all points
                const auto points_it_begin = rElementIntegrationPoints.begin();
                for( IndexType column_index = 0; column_index < number_reduced_points; ++column_index ){
                    auto point_it = points_it_begin + column_index;

                    const double value = Polynomial::f_x((*point_it)[0], i_x, U0, U1)
                                       * Polynomial::f_x((*point_it)[1], i_y, V0, V1);

                    fitting_matrix(row_index,column_index) = value;
                }
                row_index++;
            }
        }

        // Solve non-negative Least-Square-Error problem.
        Vector weights(number_reduced_points);
        auto residual = nnls::nnls(fitting_matrix, rConstantTerms, weights)/number_of_functions;

        // Write computed weights onto integration points
        for( IndexType i = 0; i < number_reduced_points; ++i){
            // Divide by det_jacobian to account for the corresponding multiplication during the element integration within the used external solver.
            double new_weight = weights[i]/(jacobian_x*jacobian_y);
            rElementIntegrationPoints[i].SetWeight(new_weight);
        }

        return residual;    
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::comp_heights_and_correction(std::list<c_vector<double,2> >& _polygon,
                                                 std::vector<c_vector<double,2> >& _eval_point_corr_range, std::vector<double>& _equal_height)
    {

        double Tol = 0.0001;

        std::list<c_vector<double,2> >::iterator start_iter = _polygon.begin();
        std::list<c_vector<double,2> >::iterator last_u_iter = _polygon.end();  //is one higher than the actual one
        last_u_iter--; //needs to be updated
        std::list<c_vector<double,2> >::iterator iter = _polygon.end();
        iter--;
        
        //container for saving polypoints for segment boundaries
        std::vector<std::list<c_vector<double,2> >::iterator> seg_bound_iterators;
        seg_bound_iterators.reserve(_equal_height.size()+1);
            
        //polygon should not be larger
        _eval_point_corr_range[0](1) = (*_polygon.begin())(1);
        seg_bound_iterators.push_back(_polygon.begin());

        bool is_bound_seg = false;
        bool last_found = false;

        //is coming from the left
        for(size_t i=1;i<_eval_point_corr_range.size()-1;i++) //loop over all evaluation points and segment points
        {
            if((i)%2==0)
            is_bound_seg=true;
            else
            is_bound_seg=false;

            double curren_eval_point =  _eval_point_corr_range[i](0);

            for (iter = start_iter; iter != last_u_iter; ++iter) 
            {
                iter++;
                if(iter == _polygon.end())
                {
                    return false;
                }
                    
                if((fabs((*iter)(0) +1.0)< Tol)&& !last_found)
                {
                    last_found = true;
                    iter++;
                    last_u_iter = iter;
                    iter--;
                }

                double next_poly_point = (*iter)(0);
                iter--;
                double current_poly_point = (*iter)(0);

                if((current_poly_point> curren_eval_point) && (curren_eval_point> next_poly_point))
                {
                    double current_h = (*iter)(1);
                    iter++;
                    double next_h = (*iter)(1);
                    //compute range in desired direction
                    double dv = next_h - current_h;
                    double du = next_poly_point - current_poly_point;
                    double u = curren_eval_point - current_poly_point;
                    c_vector<double,2> new_point;
                    new_point(0) = curren_eval_point;
                    new_point(1) = current_h + u/du * dv;
                    _eval_point_corr_range[i](1) = new_point(1);
                    _polygon.insert(iter,new_point);
                    iter--;  //to get to current
                    if(is_bound_seg)
                    seg_bound_iterators.push_back(iter);
                    start_iter = iter;
                    break;
                }
                else if ((next_poly_point == curren_eval_point))
                {
                    iter++;  //to next since tested against next
                    _eval_point_corr_range[i](1) = (*iter)(1);
                    if(is_bound_seg)
                    seg_bound_iterators.push_back(iter);
                    else
                    {
                    iter++;  
                    iter++;
                    last_u_iter = iter;    //test against next of the next run
                    iter--; //back to next
                    iter--;  //back to current
                    }
                    start_iter = iter;
                    break;
                }
            }
        }

        if(!last_found)
        {
            last_u_iter--;
            if(((*last_u_iter)(0) +1.0)< Tol)
            {
            last_u_iter++;
            }
            else
            return false;
        }

        last_u_iter--; //to get the correct one
        _eval_point_corr_range[_eval_point_corr_range.size()-1](1) = (*last_u_iter)(1);
        seg_bound_iterators.push_back(last_u_iter);
        
        if((_equal_height.size()+1) != seg_bound_iterators.size())
            return false;

        double ref_area = 0.0;
        for(size_t i=0;i<_equal_height.size();i++)
        {
            double seg_area = 0.0;
            std::list<c_vector<double,2> >::iterator seg_end = seg_bound_iterators[i+1];
            std::list<c_vector<double,2> >::iterator seg_start = seg_bound_iterators[i];
            seg_end++;
            seg_start++;
            for(iter=seg_start;iter!=seg_end;iter++) //loop over all evaluation points and segment points
            {
            c_vector<double,2> current_poly = (*iter);
            iter--;
            c_vector<double,2> prev_poly = (*iter);
            iter++;
            double du = fabs(prev_poly(0) - current_poly(0));
            double dv = (prev_poly(1) + current_poly(1))/2.0 + 1.0;
            seg_area += du*dv;
            }
            ref_area += seg_area; 
        }

        double tol = 1e-12;
        double num_area = 0.0;
        double total_u = 0.0;
        std::vector<double> seg_us(_equal_height.size());
        for (size_t i = 0; i < _equal_height.size(); i++)
        {
            seg_us[i] = _eval_point_corr_range[2*i](0) - _eval_point_corr_range[2*i+2](0);
            _equal_height[i] = _eval_point_corr_range[2*i+1](1) + 1.0;
            num_area += _equal_height[i]*seg_us[i];
            total_u += seg_us[i];
        }

        //distribute the area error over all heights
        double error = ref_area - num_area;
        for (int runs = 0; runs < 4 && fabs(error) >= tol; runs++)
        {
            const double height_correction = error/total_u;
            num_area = 0.0;
            for (size_t i = 0; i < _equal_height.size(); i++)
            {
                _equal_height[i] += height_correction;
                num_area += _equal_height[i]*seg_us[i];
            }
            error = ref_area - num_area;
        }
        return true;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::check_polygon(std::list<c_vector<double,2> >& _polygon, c_vector<double,4> Borders, orientation& _replaced_border, 
                                                                std::list<c_vector<double,2> >::iterator& _iter)
    {   
        double Tol = 0.00001;

        _iter = _polygon.end();
        _iter--;
        c_vector<double,2> end_point = *_iter;
        c_vector<double,2> start_point = *_polygon.begin();

        ////Check whether the start and end point touch the borders, if not, this is not a valid curve
        orientation touching_start=od_none;
        orientation touching_end=od_none;

        double north = Borders(0);
        double east = Borders(1);
        double south = Borders(2);
        double west = Borders(3);
        double tolerance=0.00001;

        if(fabs(start_point(0)-west)<tolerance)
            touching_start=od_west;
        if(fabs(start_point(0)-east)<tolerance)
            touching_start=od_east;
        if(fabs(start_point(1)-north)<tolerance)
            touching_start=od_north;
        if(fabs(start_point(1)-south)<tolerance)
            touching_start=od_south;

        if(fabs(end_point(0)-west)<tolerance)
            touching_end=od_west;
        if(fabs(end_point(0)-east)<tolerance)
            touching_end=od_east;
        if(fabs(end_point(1)-north)<tolerance)
            touching_end=od_north;
        if(fabs(end_point(1)-south)<tolerance)
            touching_end=od_south;
        
        //trimming polygon is valid
        if(touching_start!=od_none && touching_end!=od_none) 
        {}
        else
            return false;

        //compute direction of trimming curve
        c_vector<double,2> g_trim_curve;
        g_trim_curve = end_point - start_point;

        //assign direction of curve to one of the boundaries such that inner part is on the left
        _replaced_border = od_none; //edge which is replaced by polygon

        std::vector<c_vector<double,2> > edge_dir;
        edge_dir.resize(4);
        for(size_t i=0;i<edge_dir.size();i++)
            edge_dir[i].clear();

        //give directions
        edge_dir[0][0] = -1.0; //Borders[3] - Borders[1]; //north
        edge_dir[1][1] = 1.0; //Borders[0] - Borders[2];  //east
        edge_dir[2][0] = 1.0; //Borders[1] - Borders[3];  //south
        edge_dir[3][1] = -1.0; //Borders[2] - Borders[0]; //west
        

        double  best_value=0;
        std::vector<c_vector<double,2> > curves_dir; //main direction of curves
        std::vector<orientation> tmp_replace_edge;
        tmp_replace_edge.reserve(2);
        curves_dir.reserve(2);
        int best_index=-1;

        for(size_t i=0;i<4;i++) //determines the boundary which is replaced
        {
            double tmp_value = inner_prod(g_trim_curve,edge_dir[i]);
            if(tmp_value>0)
            {
            if(tmp_value>best_value)
            {
                best_index++;
                best_value = inner_prod(g_trim_curve,edge_dir[i])/norm_2(edge_dir[i]);
            }
            tmp_replace_edge.push_back(orientation((i+1)%5));
            curves_dir.push_back(edge_dir[i]);
            }
        }
        
        if(best_index==-1)
            return false;

        bool is_valid_curve = true;
        //check for all semgents of the trimmign curve
        for (_iter = _polygon.begin(); _iter != _polygon.end(); ++_iter) 
        {
            _iter++;
            if(_iter==_polygon.end())
            break;

            c_vector<double,2> seg_end = *_iter;
            _iter--;
            c_vector<double,2> seg_start = *_iter;

            c_vector<double,2> seg_tang = seg_end - seg_start;
            //computer tangent of current segment

            if(norm_2(seg_tang)<Tol)
            {
            _iter = _polygon.erase(_iter);
            continue;
            }

            double tmp = inner_prod(seg_tang,curves_dir[best_index]);
            if(tmp<-Tol)
            {
            is_valid_curve = false;
            break;
            }
        }

        //check other direction
        if(is_valid_curve)
            _replaced_border = tmp_replace_edge[best_index];
        else
        {
            is_valid_curve = true;
            best_index = (best_index+1)%2;
            for (_iter = _polygon.begin(); _iter != _polygon.end(); ++_iter) 
            {
                _iter++;
                if(_iter==_polygon.end())
                    break;

                c_vector<double,2> seg_end = *_iter;
                _iter--;
                c_vector<double,2> seg_start = *_iter;

                c_vector<double,2> seg_tang = seg_end - seg_start;
                //computer tangent of current segment

                if(norm_2(seg_tang)<Tol)
                {
                    _iter = _polygon.erase(_iter);
                    continue;
                }

                double tmp = inner_prod(seg_tang,curves_dir[best_index]);
                if(tmp<Tol)
                {
                    is_valid_curve = false;
                    break;
                }
            }
            if(is_valid_curve)
                _replaced_border = tmp_replace_edge[best_index];
        }
        return is_valid_curve;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::create_trimmed_domain(std::list<c_vector<double,2> >& _polygon, c_vector<double,4> Borders, orientation Replaced_border)
    {
        double tolerance=0.00001;
        //start point
        c_vector<double,2> poly_start = _polygon.front();
        c_vector<double,2> poly_end = _polygon.back();
        orientation touching_start=od_none;
        orientation touching_end=od_none;

        double north = Borders(0);
        double east = Borders(1);
        double south = Borders(2);
        double west = Borders(3);

            
        //  cornerpoints 
        //
        //            NORTH
        //         3 ------- 2
        //         |         |
        //   WEST  |         |  EAST
        //         |         |
        //         0 ------- 1
        //            SOUTH

        //check for start point touching
        if(fabs(poly_start(0)-west)<tolerance)
            touching_start=od_west;
        if(fabs(poly_start(0)-east)<tolerance)
            touching_start=od_east;
        if(fabs(poly_start(1)-north)<tolerance)
            touching_start=od_north;
        if(fabs(poly_start(1)-south)<tolerance)
            touching_start=od_south;

        if(fabs(poly_end(0)-west)<tolerance)
            touching_end=od_west;
        if(fabs(poly_end(0)-east)<tolerance)
            touching_end=od_east;
        if(fabs(poly_end(1)-north)<tolerance)
            touching_end=od_north;
        if(fabs(poly_end(1)-south)<tolerance)
            touching_end=od_south;

        if(touching_start!=od_none && touching_end!=od_none) //trimming polygon is valid
        {}
        else
            return false;

        //polygon needs to be extended
        std::vector<c_vector<double,2> > points;
        points.resize(4);
        //point 0
        points[0](0)=west;
        points[0](1)=south;
        //point 1
        points[1](0)=east;
        points[1](1)=south;
        //point 2
        points[2](0)=east;
        points[2](1)=north;
        //point 3
        points[3](0)=west;
        points[3](1)=north;

        
        //  cornerpoints 
        //
        //            NORTH
        //         3 ------- 2
        //         |         |
        //   WEST  |         |  EAST
        //         |         |
        //         0 ------- 1
        //            SOUTH

        if(Replaced_border==od_north) //
        { 
            if(touching_start==od_north)
            _polygon.push_front(points[2]);
            if(touching_end==od_north)
            _polygon.push_back(points[3]);
        }
        else if(Replaced_border==od_west)
        { 
            //push to upper or lower corner (left and right)
            if(touching_start==od_west)
            _polygon.push_front(points[3]);
            if(touching_end==od_west)
            _polygon.push_back(points[0]);
        }
        else if(Replaced_border==od_south)
        { 
            if(touching_start==od_south)
            _polygon.push_front(points[0]);
            if(touching_end==od_south)
            _polygon.push_back(points[1]);
        }
        else if(Replaced_border==od_east)
        { 
            if(touching_start==od_east)
            _polygon.push_front(points[1]);
            if(touching_end==od_east)
            _polygon.push_back(points[2]);
        }

        //search for possible next point at the end (in Gaussian space it starts always on the most left)
        int bound_vertex_index=0;
        if(touching_end==od_north)
            bound_vertex_index = 3;
        else if(touching_end==od_west)
            bound_vertex_index = 0;
        else if(touching_end==od_south)
            bound_vertex_index = 1;
        else if(touching_end==od_east)
            bound_vertex_index = 2;

        poly_start = _polygon.front();
        poly_end = _polygon.back();

        for(size_t i=0;i<4;i++)
        {
            int index = (i+bound_vertex_index)%4;

            if(is_on_Left(poly_start,poly_end,points[index]))
                _polygon.push_back(points[index]);
        }
        return true;
    }
    
    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::compute_bounding_box(std::list<c_vector<double,2> >& _polygon, c_vector<double,4>& _bounding_box)
    {
        std::list<c_vector<double,2> >::iterator iter = _polygon.begin();
        c_vector<double,2> tmp_point = *iter;

        _bounding_box[0] = tmp_point[1];
        _bounding_box[2] = tmp_point[1];
        _bounding_box[1] = tmp_point[0];
        _bounding_box[3] = tmp_point[0];

        //check for all semgents of the trimmign curve
        for (iter = _polygon.begin(); iter != _polygon.end(); ++iter) 
        {
            c_vector<double,2> tmp_point = *iter;

            if(tmp_point[1]>_bounding_box[0])//north
            _bounding_box[0] = tmp_point[1];

            if(tmp_point[0]>_bounding_box[1])//east
            _bounding_box[1] = tmp_point[0];

            if(tmp_point[1]<_bounding_box[2])//south
            _bounding_box[2] = tmp_point[1];
            
            if(tmp_point[0]<_bounding_box[3])//west
            _bounding_box[3] = tmp_point[0];
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::map_polygon(std::list<c_vector<double,2> >& _polygon,
                                                 c_matrix<double,2,2> _rot, c_vector<double,2> _shifts, c_vector<double,2> _scales)
    {
        std::list<c_vector<double,2> >::iterator iter;
        for (iter = _polygon.begin(); iter != _polygon.end(); ++iter) 
        {
            c_vector<double,2> current_point = (*iter);
            current_point(0) = (current_point(0)-_shifts(0))*_scales(0);
            current_point(1) = (current_point(1)-_shifts(1))*_scales(1);
            axpy_prod(_rot, current_point, (*iter), true);
        }
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::map_quadrature_points(std::vector<std::vector<c_vector<double,2> > >& _quadpoints, 
                             c_matrix<double,2,2> _rot, c_vector<double,2> _shifts, c_vector<double,2> _scales)
    {
        for(size_t i=0;i<_quadpoints.size();i++)
            for(size_t j=0;j<_quadpoints[i].size();j++)
            {
            c_vector<double,2> current_point;
            axpy_prod(_rot, _quadpoints[i][j],current_point, true);
            current_point(0) = (current_point(0)*_scales(0))+_shifts(0);
            current_point(1) = (current_point(1)*_scales(1))+_shifts(1);
            _quadpoints[i][j] = current_point;
            }
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::is_on_Left(c_vector<double,2> a, c_vector<double,2> b, c_vector<double,2> c)
    {
        return ((b(0) - a(0))*(c(1) - a(1)) - (b(1) - a(1))*(c(0) - a(0))) > 0;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::CollectTrimCurveSegmentsForSpan(
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const double u0,
        const double u1,
        const double v0,
        const double v1,
        std::vector<TrimCurveSegment>& rTrimCurves)
    {
        rTrimCurves.clear();

        const double eps = 1e-9 * std::max(u1 - u0, v1 - v0);

        auto collect_from_loops = [&](const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rLoops)
        {
            for (IndexType i_loop = 0; i_loop < rLoops.size(); ++i_loop) {
                for (IndexType i_curve = 0; i_curve < rLoops[i_loop].size(); ++i_curve) {
                    const auto p_curve = rLoops[i_loop][i_curve];
                    const auto p_param_curve = p_curve->pGetCurveOnSurface()->pGetCurve();

                    // Parameters where the curve crosses the knot lines of the surface.
                    std::vector<double> spans;
                    p_curve->SpansLocalSpace(spans);

                    // Add the parameters where the curve crosses the sides of the cell (bisection).
                    auto evaluate = [&](const double t) {
                        CoordinatesArrayType local_t = ZeroVector(3);
                        local_t[0] = t;
                        CoordinatesArrayType position;
                        p_param_curve->GlobalCoordinates(position, local_t);
                        return position;
                    };
                    const SizeType number_of_samples = 64;
                    const double sides[4] = {u0, u1, v0, v1};
                    std::vector<double> crossings;
                    for (IndexType k = 0; k + 1 < spans.size(); ++k) {
                        for (IndexType side = 0; side < 4; ++side) {
                            const IndexType direction = (side < 2) ? 0 : 1;
                            double t_previous = spans[k];
                            double f_previous = evaluate(t_previous)[direction] - sides[side];
                            for (IndexType q = 1; q <= number_of_samples; ++q) {
                                const double t_current = spans[k] + (spans[k + 1] - spans[k]) * q / number_of_samples;
                                const double f_current = evaluate(t_current)[direction] - sides[side];
                                if (f_previous * f_current < 0.0) {
                                    double t_low = t_previous, t_high = t_current;
                                    for (IndexType iteration = 0; iteration < 100; ++iteration) {
                                        const double t_middle = 0.5 * (t_low + t_high);
                                        const double f_middle = evaluate(t_middle)[direction] - sides[side];
                                        if ((f_middle < 0.0) == (f_previous < 0.0)) t_low = t_middle;
                                        else t_high = t_middle;
                                    }
                                    crossings.push_back(0.5 * (t_low + t_high));
                                }
                                t_previous = t_current;
                                f_previous = f_current;
                            }
                        }
                    }
                    if (!crossings.empty()) {
                        spans.insert(spans.end(), crossings.begin(), crossings.end());
                        std::sort(spans.begin(), spans.end());
                        spans.erase(std::unique(spans.begin(), spans.end(),
                            [](const double a, const double b) { return b - a <= 1e-14; }), spans.end());
                    }

                    for (IndexType k = 0; k + 1 < spans.size(); ++k) {
                        const double t_start = spans[k];
                        const double t_end = spans[k + 1];

                        const CoordinatesArrayType middle = evaluate(0.5 * (t_start + t_end));
                        const bool inside_u = (middle[0] > u0 - eps) && (middle[0] < u1 + eps);
                        const bool inside_v = (middle[1] > v0 - eps) && (middle[1] < v1 + eps);

                        if (inside_u && inside_v) {
                            // Segments on a side of the cell do not cut it.
                            const CoordinatesArrayType start = evaluate(t_start);
                            const CoordinatesArrayType end = evaluate(t_end);
                            auto is_on_line = [&](const IndexType Direction, const double Value) {
                                return std::abs(start[Direction] - Value) < eps && std::abs(end[Direction] - Value) < eps
                                    && std::abs(middle[Direction] - Value) < eps;
                            };
                            if (is_on_line(0, u0) || is_on_line(0, u1) || is_on_line(1, v0) || is_on_line(1, v1)) {
                                continue;
                            }
                            rTrimCurves.push_back({p_curve, t_start, t_end});
                        }
                    }
                }
            }
        };

        collect_from_loops(rOuterLoops);
        collect_from_loops(rInnerLoops);

        return true;
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::RawTrimCurve
    BrepTrimmingUtilities<TShiftedBoundary>::ExtractRawCurve(const TrimCurveSegment& rSegment)
    {
        const auto p_curve = rSegment.pCurve->pGetCurveOnSurface()->pGetCurve();

        RawTrimCurve raw;
        raw.Degree = p_curve->PolynomialDegree(0);
        raw.Knots = p_curve->Knots();
        raw.Weights = p_curve->Weights();
        raw.Points.resize(p_curve->size());
        for (IndexType i = 0; i < p_curve->size(); ++i) {
            const auto& point = (*p_curve)[i];
            raw.Points[i][0] = point[0];
            raw.Points[i][1] = point[1];
        }

        return RestrictCurveToRange(raw, rSegment.LocalParameterStart, rSegment.LocalParameterEnd);
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::RawTrimCurve
    BrepTrimmingUtilities<TShiftedBoundary>::RestrictCurveToRange(const RawTrimCurve& rCurve, const double TStart, const double TEnd)
    {
        const SizeType degree = rCurve.Degree;
        const double tol = 1e-9;

        auto count_multiplicity = [&](const Vector& rKnots, const double t) {
            SizeType mult = 0;
            for (IndexType i = 0; i < rKnots.size(); ++i) {
                if (std::abs(rKnots[i] - t) < tol) ++mult;
            }
            return mult;
        };

        const Vector full_knots = NurbsCurveRefinementUtilities::CreateFullKnotVector(rCurve.Knots, degree);

        std::vector<double> knots_to_insert;
        for (SizeType i = count_multiplicity(full_knots, TStart); i < degree + 1; ++i) knots_to_insert.push_back(TStart);
        for (SizeType i = count_multiplicity(full_knots, TEnd); i < degree + 1; ++i) knots_to_insert.push_back(TEnd);

        RawTrimCurve refined = rCurve;

        if (!knots_to_insert.empty()) {
            typename NurbsCurveGeometry<3, PointerVector<Node>>::PointsArrayType lifted_points;
            for (const auto& p : rCurve.Points) {
                lifted_points.push_back(Kratos::make_intrusive<Node>(0, p[0], p[1], 0.0));
            }

            const auto p_geometry_3d = (rCurve.Weights.size() > 0)
                ? Kratos::make_shared<NurbsCurveGeometry<3, PointerVector<Node>>>(lifted_points, degree, rCurve.Knots, rCurve.Weights)
                : Kratos::make_shared<NurbsCurveGeometry<3, PointerVector<Node>>>(lifted_points, degree, rCurve.Knots);

            PointerVector<Node> refined_points_3d;
            Vector refined_knots, refined_weights;
            NurbsCurveRefinementUtilities::KnotRefinement(*p_geometry_3d, knots_to_insert, refined_points_3d, refined_knots, refined_weights);

            refined.Knots = refined_knots;
            refined.Weights = (rCurve.Weights.size() > 0) ? refined_weights : Vector();
            refined.Points.resize(refined_points_3d.size());
            for (IndexType i = 0; i < refined_points_3d.size(); ++i) {
                refined.Points[i][0] = refined_points_3d(i)->X();
                refined.Points[i][1] = refined_points_3d(i)->Y();
            }
        }

        const Vector refined_full_knots = NurbsCurveRefinementUtilities::CreateFullKnotVector(refined.Knots, degree);

        auto first_index_of = [&](const double t) -> SizeType {
            for (IndexType i = 0; i < refined_full_knots.size(); ++i) {
                if (std::abs(refined_full_knots[i] - t) < tol) return i;
            }
            KRATOS_ERROR << "RestrictCurveToRange: parameter " << t << " not found in refined knot vector." << std::endl;
        };

        const SizeType cp_start = first_index_of(TStart);
        const SizeType k1 = first_index_of(TEnd);

        RawTrimCurve result;
        result.Degree = degree;
        result.Points.assign(refined.Points.begin() + cp_start, refined.Points.begin() + k1);

        if (refined.Weights.size() > 0) {
            result.Weights.resize(k1 - cp_start);
            for (IndexType i = 0; i < k1 - cp_start; ++i) result.Weights[i] = refined.Weights[cp_start + i];
        }

        Vector result_full_knots(k1 + degree + 1 - cp_start);
        for (IndexType i = 0; i < result_full_knots.size(); ++i) result_full_knots[i] = refined_full_knots[cp_start + i];
        result.Knots = NurbsCurveRefinementUtilities::CreateReducedKnotVector(result_full_knots, degree);

        return result;
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::RawTrimCurve
    BrepTrimmingUtilities<TShiftedBoundary>::DegreeElevateCurve(const RawTrimCurve& rCurve, const SizeType DegreeIncrease)
    {
        if (DegreeIncrease == 0) return rCurve;

        typename NurbsCurveGeometry<3, PointerVector<Node>>::PointsArrayType lifted_points;
        for (const auto& p : rCurve.Points) {
            lifted_points.push_back(Kratos::make_intrusive<Node>(0, p[0], p[1], 0.0));
        }

        const auto p_geometry_3d = (rCurve.Weights.size() > 0)
            ? Kratos::make_shared<NurbsCurveGeometry<3, PointerVector<Node>>>(lifted_points, rCurve.Degree, rCurve.Knots, rCurve.Weights)
            : Kratos::make_shared<NurbsCurveGeometry<3, PointerVector<Node>>>(lifted_points, rCurve.Degree, rCurve.Knots);

        PointerVector<Node> refined_points_3d;
        Vector refined_knots, refined_weights;
        NurbsCurveRefinementUtilities::DegreeElevation(*p_geometry_3d, DegreeIncrease, refined_points_3d, refined_knots, refined_weights);

        RawTrimCurve result;
        result.Degree = rCurve.Degree + DegreeIncrease;
        result.Knots = refined_knots;
        result.Weights = (rCurve.Weights.size() > 0) ? refined_weights : Vector();
        result.Points.resize(refined_points_3d.size());
        for (IndexType i = 0; i < refined_points_3d.size(); ++i) {
            result.Points[i][0] = refined_points_3d(i)->X();
            result.Points[i][1] = refined_points_3d(i)->Y();
        }
        return result;
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::RawTrimCurve
    BrepTrimmingUtilities<TShiftedBoundary>::ReverseCurve(const RawTrimCurve& rCurve)
    {
        RawTrimCurve reversed;
        reversed.Degree = rCurve.Degree;

        const SizeType n = rCurve.Points.size();
        reversed.Points.resize(n);
        for (IndexType i = 0; i < n; ++i) reversed.Points[i] = rCurve.Points[n - 1 - i];

        if (rCurve.Weights.size() > 0) {
            reversed.Weights.resize(n);
            for (IndexType i = 0; i < n; ++i) reversed.Weights[i] = rCurve.Weights[n - 1 - i];
        }

        const double t0 = rCurve.Knots[rCurve.Degree - 1];
        const double t1 = rCurve.Knots[rCurve.Knots.size() - rCurve.Degree];
        const SizeType m = rCurve.Knots.size();
        reversed.Knots.resize(m);
        for (IndexType i = 0; i < m; ++i) reversed.Knots[i] = t0 + t1 - rCurve.Knots[m - 1 - i];

        return reversed;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::MergeCurves(RawTrimCurve& rMasterCurve, RawTrimCurve CurveToAdd, const double Tolerance)
    {
        if (CurveToAdd.Degree > rMasterCurve.Degree) {
            rMasterCurve = DegreeElevateCurve(rMasterCurve, CurveToAdd.Degree - rMasterCurve.Degree);
        } else if (rMasterCurve.Degree > CurveToAdd.Degree) {
            CurveToAdd = DegreeElevateCurve(CurveToAdd, rMasterCurve.Degree - CurveToAdd.Degree);
        }
        const SizeType degree = rMasterCurve.Degree;

        auto close = [&](const array_1d<double, 2>& a, const array_1d<double, 2>& b) {
            return std::hypot(a[0] - b[0], a[1] - b[1]) < Tolerance;
        };

        if (close(rMasterCurve.Points.front(), CurveToAdd.Points.front()) ||
            close(rMasterCurve.Points.back(), CurveToAdd.Points.back())) {
            CurveToAdd = ReverseCurve(CurveToAdd);
        }

        const bool append_after = close(rMasterCurve.Points.back(), CurveToAdd.Points.front());
        const bool prepend_before = close(rMasterCurve.Points.front(), CurveToAdd.Points.back());

        if (!append_after && !prepend_before) return false;

        const Vector full_master = NurbsCurveRefinementUtilities::CreateFullKnotVector(rMasterCurve.Knots, degree);
        const Vector full_add = NurbsCurveRefinementUtilities::CreateFullKnotVector(CurveToAdd.Knots, degree);

        Vector weights_master;
        if (rMasterCurve.Weights.size() > 0) {
            weights_master = rMasterCurve.Weights;
        } else {
            weights_master.resize(rMasterCurve.Points.size());
            std::fill(weights_master.begin(), weights_master.end(), 1.0);
        }
        Vector weights_add;
        if (CurveToAdd.Weights.size() > 0) {
            weights_add = CurveToAdd.Weights;
        } else {
            weights_add.resize(CurveToAdd.Points.size());
            std::fill(weights_add.begin(), weights_add.end(), 1.0);
        }
        const bool is_rational = (rMasterCurve.Weights.size() > 0) || (CurveToAdd.Weights.size() > 0);
        // Scale the weights of the added curve, such that both curves have the same weight at the shared point.
        if (is_rational) {
            const double scale = append_after ? weights_master[weights_master.size() - 1] / weights_add[0]
                                              : weights_master[0] / weights_add[weights_add.size() - 1];
            weights_add *= scale;
        }

        RawTrimCurve merged;
        merged.Degree = degree;

        if (append_after) {
            const double last_knot = full_master[full_master.size() - 1];
            const double first_knot = full_add[0];

            merged.Points = rMasterCurve.Points;
            for (IndexType i = 1; i < CurveToAdd.Points.size(); ++i) merged.Points.push_back(CurveToAdd.Points[i]);

            std::vector<double> new_full;
            for (IndexType i = 0; i < full_master.size() - 1; ++i) new_full.push_back(full_master[i]);
            for (IndexType i = degree + 1; i < full_add.size(); ++i) new_full.push_back(full_add[i] - first_knot + last_knot);

            Vector new_full_v(new_full.size());
            for (IndexType i = 0; i < new_full.size(); ++i) new_full_v[i] = new_full[i];
            merged.Knots = NurbsCurveRefinementUtilities::CreateReducedKnotVector(new_full_v, degree);

            if (is_rational) {
                merged.Weights.resize(merged.Points.size());
                for (IndexType i = 0; i < weights_master.size(); ++i) merged.Weights[i] = weights_master[i];
                for (IndexType i = 1; i < weights_add.size(); ++i) merged.Weights[weights_master.size() - 1 + i] = weights_add[i];
            }
        } else {
            const double first_knot = full_master[0];
            const double last_knot = full_add[full_add.size() - 1];

            merged.Points = CurveToAdd.Points;
            for (IndexType i = 1; i < rMasterCurve.Points.size(); ++i) merged.Points.push_back(rMasterCurve.Points[i]);

            std::vector<double> new_full;
            for (IndexType i = 0; i < full_add.size() - 1; ++i) new_full.push_back(full_add[i]);
            for (IndexType i = degree + 1; i < full_master.size(); ++i) new_full.push_back(full_master[i] - first_knot + last_knot);

            Vector new_full_v(new_full.size());
            for (IndexType i = 0; i < new_full.size(); ++i) new_full_v[i] = new_full[i];
            merged.Knots = NurbsCurveRefinementUtilities::CreateReducedKnotVector(new_full_v, degree);

            if (is_rational) {
                merged.Weights.resize(merged.Points.size());
                for (IndexType i = 0; i < weights_add.size(); ++i) merged.Weights[i] = weights_add[i];
                for (IndexType i = 1; i < weights_master.size(); ++i) merged.Weights[weights_add.size() - 1 + i] = weights_master[i];
            }
        }

        rMasterCurve = merged;
        return true;
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::RawTrimCurve
    BrepTrimmingUtilities<TShiftedBoundary>::BuildStraightLineCurve(
        const array_1d<double, 2>& rPointA, const array_1d<double, 2>& rPointB,
        const double TStart, const double TEnd)
    {
        RawTrimCurve line;
        line.Degree = 1;
        line.Points = {rPointA, rPointB};
        line.Knots.resize(2);
        line.Knots[0] = TStart;
        line.Knots[1] = TEnd;
        return line;
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::RuledSurfacePatch
    BrepTrimmingUtilities<TShiftedBoundary>::BuildRuledSurfacePatch(
        const array_1d<double, 2>& rOppositeStart, const array_1d<double, 2>& rOppositeEnd,
        const RawTrimCurve& rTrimCurve)
    {
        const double t0 = rTrimCurve.Knots[rTrimCurve.Degree - 1];
        const double t1 = rTrimCurve.Knots[rTrimCurve.Knots.size() - rTrimCurve.Degree];

        RawTrimCurve opposite = BuildStraightLineCurve(rOppositeStart, rOppositeEnd, t0, t1);
        if (rTrimCurve.Degree > 1) {
            opposite = DegreeElevateCurve(opposite, rTrimCurve.Degree - 1);
        }

        const Vector full_trim = NurbsCurveRefinementUtilities::CreateFullKnotVector(rTrimCurve.Knots, rTrimCurve.Degree);
        std::vector<double> interior_knots;
        for (IndexType i = rTrimCurve.Degree + 1; i + rTrimCurve.Degree + 1 < full_trim.size(); ++i) {
            interior_knots.push_back(full_trim[i]);
        }

        if (!interior_knots.empty()) {
            typename NurbsCurveGeometry<3, PointerVector<Node>>::PointsArrayType lifted_points;
            for (const auto& p : opposite.Points) {
                lifted_points.push_back(Kratos::make_intrusive<Node>(0, p[0], p[1], 0.0));
            }
            const auto p_geometry_3d = Kratos::make_shared<NurbsCurveGeometry<3, PointerVector<Node>>>(lifted_points, opposite.Degree, opposite.Knots);

            PointerVector<Node> refined_points_3d;
            Vector refined_knots, refined_weights;
            NurbsCurveRefinementUtilities::KnotRefinement(*p_geometry_3d, interior_knots, refined_points_3d, refined_knots, refined_weights);

            opposite.Knots = refined_knots;
            opposite.Points.resize(refined_points_3d.size());
            for (IndexType i = 0; i < refined_points_3d.size(); ++i) {
                opposite.Points[i][0] = refined_points_3d(i)->X();
                opposite.Points[i][1] = refined_points_3d(i)->Y();
            }
        }

        KRATOS_ERROR_IF(opposite.Points.size() != rTrimCurve.Points.size())
            << "BuildRuledSurfacePatch: opposite (" << opposite.Points.size()
            << ") and trim curve (" << rTrimCurve.Points.size() << ") control point counts do not match." << std::endl;

        const SizeType n = rTrimCurve.Points.size();
        typename ParametrizationPatchType::PointsArrayType surface_points;
        surface_points.resize(2 * n);
        for (IndexType v = 0; v < n; ++v) {
            surface_points(v * 2 + 0) = Kratos::make_shared<Point>(opposite.Points[v][0], opposite.Points[v][1]);
            surface_points(v * 2 + 1) = Kratos::make_shared<Point>(rTrimCurve.Points[v][0], rTrimCurve.Points[v][1]);
        }

        Vector knots_u(2);
        knots_u[0] = t0;
        knots_u[1] = t1;

        RuledSurfacePatch result;
        result.OppositeStart = rOppositeStart;
        result.OppositeEnd = rOppositeEnd;
        result.TrimCurve = rTrimCurve;

        if (rTrimCurve.Weights.size() > 0) {
            Vector weights(2 * n);
            for (IndexType v = 0; v < n; ++v) {
                weights[v * 2 + 0] = 1.0;
                weights[v * 2 + 1] = rTrimCurve.Weights[v];
            }
            result.Surface = Kratos::make_shared<ParametrizationPatchType>(surface_points, 1, rTrimCurve.Degree, knots_u, rTrimCurve.Knots, weights);
        } else {
            result.Surface = Kratos::make_shared<ParametrizationPatchType>(surface_points, 1, rTrimCurve.Degree, knots_u, rTrimCurve.Knots);
        }

        return result;
    }

    template<bool TShiftedBoundary>
    void BrepTrimmingUtilities<TShiftedBoundary>::EvaluateRuledSurface(
        const RuledSurfacePatch& rPatch,
        const double U, const double V,
        array_1d<double, 2>& rPosition,
        double& rDetJacobian)
    {
        const double t0 = rPatch.TrimCurve.Knots[rPatch.TrimCurve.Degree - 1];
        const double t1 = rPatch.TrimCurve.Knots[rPatch.TrimCurve.Knots.size() - rPatch.TrimCurve.Degree];
        const double length = t1 - t0;

        const double alpha = (V - t0) / length;
        array_1d<double, 2> opposite_pos;
        opposite_pos[0] = rPatch.OppositeStart[0] + alpha * (rPatch.OppositeEnd[0] - rPatch.OppositeStart[0]);
        opposite_pos[1] = rPatch.OppositeStart[1] + alpha * (rPatch.OppositeEnd[1] - rPatch.OppositeStart[1]);
        array_1d<double, 2> opposite_deriv;
        opposite_deriv[0] = (rPatch.OppositeEnd[0] - rPatch.OppositeStart[0]) / length;
        opposite_deriv[1] = (rPatch.OppositeEnd[1] - rPatch.OppositeStart[1]) / length;

        typename NurbsCurveGeometry<2, PointerVector<Point>>::PointsArrayType trim_points;
        for (const auto& p : rPatch.TrimCurve.Points) {
            trim_points.push_back(Kratos::make_shared<Point>(p[0], p[1]));
        }
        NurbsCurveGeometry<2, PointerVector<Point>> trim_geometry = (rPatch.TrimCurve.Weights.size() > 0)
            ? NurbsCurveGeometry<2, PointerVector<Point>>(trim_points, rPatch.TrimCurve.Degree, rPatch.TrimCurve.Knots, rPatch.TrimCurve.Weights)
            : NurbsCurveGeometry<2, PointerVector<Point>>(trim_points, rPatch.TrimCurve.Degree, rPatch.TrimCurve.Knots);

        array_1d<double, 3> local_v; local_v[0] = V; local_v[1] = 0.0; local_v[2] = 0.0;
        std::vector<array_1d<double, 3>> trim_derivatives;
        trim_geometry.GlobalSpaceDerivatives(trim_derivatives, local_v, 1);

        const double N0 = (t1 - U) / length;
        const double N1 = (U - t0) / length;

        rPosition[0] = N0 * opposite_pos[0] + N1 * trim_derivatives[0][0];
        rPosition[1] = N0 * opposite_pos[1] + N1 * trim_derivatives[0][1];

        const double dXdU_x = (trim_derivatives[0][0] - opposite_pos[0]) / length;
        const double dXdU_y = (trim_derivatives[0][1] - opposite_pos[1]) / length;

        const double dXdV_x = N0 * opposite_deriv[0] + N1 * trim_derivatives[1][0];
        const double dXdV_y = N0 * opposite_deriv[1] + N1 * trim_derivatives[1][1];

        rDetJacobian = dXdU_x * dXdV_y - dXdU_y * dXdV_x;
    }

    template<bool TShiftedBoundary>
    typename BrepTrimmingUtilities<TShiftedBoundary>::Element_Face
    BrepTrimmingUtilities<TShiftedBoundary>::ClassifyFace(
        array_1d<double, 2>& rPoint,
        const double u0, const double u1, const double v0, const double v1,
        const double Tolerance)
    {
        const double diff_n = std::abs(rPoint[1] - v1);
        const double diff_e = std::abs(rPoint[0] - u1);
        const double diff_s = std::abs(rPoint[1] - v0);
        const double diff_w = std::abs(rPoint[0] - u0);

        Element_Face face = NONE;
        double best = 1e99;

        if (diff_n < Tolerance) { face = NORTH; rPoint[1] = v1; best = diff_n; }
        if (diff_e < Tolerance && diff_e < best) { face = EAST; rPoint[0] = u1; best = diff_e; }
        if (diff_s < Tolerance && diff_s < best) { face = SOUTH; rPoint[1] = v0; best = diff_s; }
        if (diff_w < Tolerance && diff_w < best) { face = WEST; rPoint[0] = u0; best = diff_w; }

        return face;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::calc_nurbs_patch(
        const std::vector<array_1d<double, 2>>& rCornerPoints,
        const double u0, const double u1, const double v0, const double v1,
        RawTrimCurve TrimCurve, Element_Face FaceStart, Element_Face FaceEnd,
        const double Tolerance,
        std::vector<RuledSurfacePatch>& rPatches)
    {
        const array_1d<double, 2>& SW = rCornerPoints[0];
        const array_1d<double, 2>& SE = rCornerPoints[1];
        const array_1d<double, 2>& NW = rCornerPoints[2];
        const array_1d<double, 2>& NE = rCornerPoints[3];

        const array_1d<double, 2> u_start_pt = TrimCurve.Points.front();
        const array_1d<double, 2> u_end_pt = TrimCurve.Points.back();
        const bool right_u_dir = (u_end_pt[0] - u_start_pt[0]) > 0;
        const bool right_v_dir = (u_end_pt[1] - u_start_pt[1]) > 0;

        array_1d<double, 2> opposite_a, opposite_b;

        // 2.1 curve intersects opposite faces
        if (FaceStart == SOUTH && FaceEnd == NORTH) { opposite_a = SW; opposite_b = NW; }
        else if (FaceStart == NORTH && FaceEnd == SOUTH) { opposite_a = NE; opposite_b = SE; }
        else if (FaceStart == WEST && FaceEnd == EAST) { opposite_a = NW; opposite_b = NE; }
        else if (FaceStart == EAST && FaceEnd == WEST) { opposite_a = SE; opposite_b = SW; }

        // 2.2 "triangular" patch -- clockwise adjacent
        else if (FaceStart == NORTH && FaceEnd == EAST) { opposite_a = NE; opposite_b = NE; }
        else if (FaceStart == EAST && FaceEnd == SOUTH) { opposite_a = SE; opposite_b = SE; }
        else if (FaceStart == SOUTH && FaceEnd == WEST) { opposite_a = SW; opposite_b = SW; }
        else if (FaceStart == WEST && FaceEnd == NORTH) { opposite_a = NW; opposite_b = NW; }

        // 2.3 "pentagon" patch -- counterclockwise adjacent, needs one straight extension
        else if (FaceStart == NORTH && FaceEnd == WEST) {
            RawTrimCurve extension = BuildStraightLineCurve(u_end_pt, SW, 0.0, 1.0);
            if (!MergeCurves(TrimCurve, extension, Tolerance)) return false;
            opposite_a = NE; opposite_b = SE;
        }
        else if (FaceStart == WEST && FaceEnd == SOUTH) {
            RawTrimCurve extension = BuildStraightLineCurve(u_end_pt, SE, 0.0, 1.0);
            if (!MergeCurves(TrimCurve, extension, Tolerance)) return false;
            opposite_a = NW; opposite_b = NE;
        }
        else if (FaceStart == SOUTH && FaceEnd == EAST) {
            RawTrimCurve extension = BuildStraightLineCurve(u_end_pt, NE, 0.0, 1.0);
            if (!MergeCurves(TrimCurve, extension, Tolerance)) return false;
            opposite_a = SW; opposite_b = NW;
        }
        else if (FaceStart == EAST && FaceEnd == NORTH) {
            RawTrimCurve extension = BuildStraightLineCurve(u_end_pt, NW, 0.0, 1.0);
            if (!MergeCurves(TrimCurve, extension, Tolerance)) return false;
            opposite_a = SE; opposite_b = SW;
        }

        // 2.4 curve intersects same face twice, needs two straight extensions
        else if (FaceStart == NORTH && FaceEnd == NORTH) {
            if (!right_u_dir) {
                RawTrimCurve front_ext = BuildStraightLineCurve(NE, u_start_pt, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, front_ext, Tolerance)) return false;
                RawTrimCurve back_ext = BuildStraightLineCurve(u_end_pt, NW, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, back_ext, Tolerance)) return false;
                opposite_a = SE; opposite_b = SW;
            } else {
                opposite_a = u_start_pt; opposite_b = u_end_pt;
            }
        }
        else if (FaceStart == EAST && FaceEnd == EAST) {
            if (right_v_dir) {
                RawTrimCurve front_ext = BuildStraightLineCurve(SE, u_start_pt, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, front_ext, Tolerance)) return false;
                RawTrimCurve back_ext = BuildStraightLineCurve(u_end_pt, NE, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, back_ext, Tolerance)) return false;
                opposite_a = SW; opposite_b = NW;
            } else {
                opposite_a = u_start_pt; opposite_b = u_end_pt;
            }
        }
        else if (FaceStart == SOUTH && FaceEnd == SOUTH) {
            if (right_u_dir) {
                RawTrimCurve front_ext = BuildStraightLineCurve(SW, u_start_pt, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, front_ext, Tolerance)) return false;
                RawTrimCurve back_ext = BuildStraightLineCurve(u_end_pt, SE, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, back_ext, Tolerance)) return false;
                opposite_a = NW; opposite_b = NE;
            } else {
                opposite_a = u_start_pt; opposite_b = u_end_pt;
            }
        }
        else if (FaceStart == WEST && FaceEnd == WEST) {
            if (!right_v_dir) {
                RawTrimCurve front_ext = BuildStraightLineCurve(NW, u_start_pt, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, front_ext, Tolerance)) return false;
                RawTrimCurve back_ext = BuildStraightLineCurve(u_end_pt, SW, 0.0, 1.0);
                if (!MergeCurves(TrimCurve, back_ext, Tolerance)) return false;
                opposite_a = NE; opposite_b = SE;
            } else {
                opposite_a = u_start_pt; opposite_b = u_end_pt;
            }
        }
        else {
            return false;
        }

        rPatches.push_back(BuildRuledSurfacePatch(opposite_a, opposite_b, TrimCurve));
        return true;
    }

    template<bool TShiftedBoundary>
    bool BrepTrimmingUtilities<TShiftedBoundary>::parametrize_local_trimmed_domain(
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnSurfacePointerType>>& rInnerLoops,
        const double u0,
        const double u1,
        const double v0,
        const double v1,
        std::vector<RuledSurfacePatch>& rPatches)
    {
        rPatches.clear();

        std::vector<TrimCurveSegment> trim_segments;
        if (!CollectTrimCurveSegmentsForSpan(rOuterLoops, rInnerLoops, u0, u1, v0, v1, trim_segments)) {
            return false;
        }

        if (trim_segments.empty()) {
            return true;
        }

        const double tol = 1e-9 * std::max(u1 - u0, v1 - v0);

        std::vector<RawTrimCurve> raw_curves;
        raw_curves.reserve(trim_segments.size());
        for (const auto& segment : trim_segments) {
            raw_curves.push_back(ExtractRawCurve(segment));
        }

        RawTrimCurve trim_curve = raw_curves[0];
        std::vector<bool> used(raw_curves.size(), false);
        used[0] = true;
        SizeType remaining = raw_curves.size() - 1;

        while (remaining > 0) {
            bool merged_any = false;
            for (IndexType k = 0; k < raw_curves.size(); ++k) {
                if (used[k]) continue;
                if (MergeCurves(trim_curve, raw_curves[k], tol)) {
                    used[k] = true;
                    --remaining;
                    merged_any = true;
                    break;
                }
            }
            if (!merged_any) {
                // More than one separate curve cuts the cell.
                return false;
            }
        }

        array_1d<double, 2> start_point = trim_curve.Points.front();
        array_1d<double, 2> end_point = trim_curve.Points.back();

        const Element_Face face_start = ClassifyFace(start_point, u0, u1, v0, v1, tol);
        const Element_Face face_end = ClassifyFace(end_point, u0, u1, v0, v1, tol);

        if (face_start == NONE || face_end == NONE) {
            return false;
        }

        trim_curve.Points.front() = start_point;
        trim_curve.Points.back() = end_point;

        std::vector<array_1d<double, 2>> corner_points(4);
        corner_points[0][0] = u0; corner_points[0][1] = v0; // SW
        corner_points[1][0] = u1; corner_points[1][1] = v0; // SE
        corner_points[2][0] = u0; corner_points[2][1] = v1; // NW
        corner_points[3][0] = u1; corner_points[3][1] = v1; // NE

        return calc_nurbs_patch(corner_points, u0, u1, v0, v1, trim_curve, face_start, face_end, tol, rPatches);
    }

    ///@} // Kratos Classes

    template class KRATOS_API(KRATOS_CORE) BrepTrimmingUtilities<true>;
    template class KRATOS_API(KRATOS_CORE) BrepTrimmingUtilities<false>;
} // namespace Kratos.
