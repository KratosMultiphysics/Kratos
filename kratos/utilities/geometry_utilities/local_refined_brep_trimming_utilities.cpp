//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Wataru Fukuda
//                   Juan Ignacio Camarotti
//

// header includes
#include "local_refined_brep_trimming_utilities.h"

namespace Kratos
{
    ///@name Kratos Classes
    ///@{
    template<bool TShiftedBoundary>
    void LocalRefinedBrepTrimmingUtilities<TShiftedBoundary>::CreateBrepSurfaceTrimmingIntegrationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const DenseVector<DenseVector<BrepCurveOnLocalRefinedSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnLocalRefinedSurfacePointerType>>& rInnerLoops,
        const std::vector<double>& rSpansU,
        const std::vector<double>& rSpansV,
        IntegrationInfo& rIntegrationInfo)
    {
        // tensor product grid of the spans, all with the rule of rIntegrationInfo
        std::vector<std::array<double, 4>> cells;
        for (IndexType i = 0; i + 1 < rSpansU.size(); ++i)
            for (IndexType j = 0; j + 1 < rSpansV.size(); ++j)
                cells.push_back({rSpansU[i], rSpansU[i + 1], rSpansV[j], rSpansV[j + 1]});
        const std::vector<std::array<SizeType, 2>> cell_degrees(cells.size(), {
            rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(0) - 1,
            rIntegrationInfo.GetNumberOfIntegrationPointsPerSpan(1) - 1});

        CreateBrepSurfaceTrimmingIntegrationPoints(rIntegrationPoints, rOuterLoops, rInnerLoops, cells, cell_degrees);
    }

    template<bool TShiftedBoundary>
    void LocalRefinedBrepTrimmingUtilities<TShiftedBoundary>::CreateBrepSurfaceTrimmingIntegrationPoints(
        IntegrationPointsArrayType& rIntegrationPoints,
        const DenseVector<DenseVector<BrepCurveOnLocalRefinedSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnLocalRefinedSurfacePointerType>>& rInnerLoops,
        const std::vector<std::array<double, 4>>& rCells,
        const std::vector<std::array<SizeType, 2>>& rCellDegrees)
    {
        for (IndexType i_outer_loops = 0; i_outer_loops < rOuterLoops.size(); ++i_outer_loops) {

            Clipper2Lib::Paths64 all_loops(1 + rInnerLoops.size()), solution_outer, solution_inner;
            const double factor = 1e-10;

            Clipper2Lib::Point64 int_point;
            int_point.x = static_cast<cInt>(std::numeric_limits<int>::min());
            int_point.y = static_cast<cInt>(std::numeric_limits<int>::min());
            for (IndexType j = 0; j < rOuterLoops[i_outer_loops].size(); ++j) {
                CurveTessellation<PointerVector<Node>> curve_tesselation;
                auto geometry_outer = *(rOuterLoops[i_outer_loops][j].get());
                curve_tesselation.Tessellate(
                    geometry_outer, 0.001, 1, true);
                auto tesselation = curve_tesselation.GetTessellation();
                for (IndexType u = 0; u < tesselation.size(); ++u) {
                    auto new_int_point = LocalRefinedBrepTrimmingUtilities::ToIntPoint(std::get<1>(tesselation[u])[0], std::get<1>(tesselation[u])[1], factor);
                    if (!(int_point.x == new_int_point.x && int_point.y == new_int_point.y)) {
                        all_loops[i_outer_loops].push_back(new_int_point);
                        int_point.x = new_int_point.x;
                        int_point.y = new_int_point.y;
                    }
                }
            }

            for (IndexType i_inner_loops = 0; i_inner_loops < rInnerLoops.size(); ++i_inner_loops) {

                int_point.x = static_cast<cInt>(std::numeric_limits<int>::min());
                int_point.y = static_cast<cInt>(std::numeric_limits<int>::min());
                for (IndexType j = 0; j < rInnerLoops[i_inner_loops].size(); ++j) {
                    CurveTessellation<PointerVector<Node>> curve_tesselation;
                    auto geometry_inner = *(rInnerLoops[i_inner_loops][j].get());
                    curve_tesselation.Tessellate(
                        geometry_inner, 0.001, 1, true);
                    auto tesselation = curve_tesselation.GetTessellation();
                    for (IndexType u = 0; u < tesselation.size(); ++u) {
                        auto new_int_point = LocalRefinedBrepTrimmingUtilities::ToIntPoint(std::get<1>(tesselation[u])[0], std::get<1>(tesselation[u])[1], factor);
                        if (!(int_point.x == new_int_point.x && int_point.y == new_int_point.y)) {
                            all_loops[i_inner_loops + 1].push_back(new_int_point);
                            int_point.x = new_int_point.x;
                            int_point.y = new_int_point.y;
                        }
                    }
                }
            }

            for (IndexType i_cell = 0; i_cell < rCells.size(); ++i_cell) {
                {
                    const auto& r_cell = rCells[i_cell];
                    const SizeType points_u = rCellDegrees[i_cell][0] + 1;
                    const SizeType points_v = rCellDegrees[i_cell][1] + 1;

                    Clipper2Lib::Clipper64 clipper_operation_outer;
                    clipper_operation_outer.AddSubject(all_loops);

                    Clipper2Lib::Rect64 rectangle = Clipper2Lib::Rect64(
                        static_cast<cInt>(r_cell[0] / factor), static_cast<cInt>(r_cell[2] / factor),
                        static_cast<cInt>(r_cell[1] / factor), static_cast<cInt>(r_cell[3] / factor));

                    solution_outer = Clipper2Lib::RectClip(rectangle, all_loops);

                    const double span_area = std::abs(Clipper2Lib::Area(rectangle.AsPath()));
                    double clip_area = 0.0;
                    if (solution_outer.size() > 0)
                    {
                        clip_area = std::abs(Clipper2Lib::Area(solution_outer[0]));
                        for (IndexType k = 1; k < solution_outer.size(); ++k) {
                            clip_area -= std::abs(Clipper2Lib::Area(solution_outer[k]));
                        }
                    }

                    //operation for inner trimming
                    Clipper2Lib::Clipper64 clipper_operation_inner;
                    clipper_operation_inner.AddSubject(solution_outer);
                    clipper_operation_inner.Execute(Clipper2Lib::ClipType::Difference, Clipper2Lib::FillRule::NonZero, solution_inner);

                    if (solution_outer.size() == 0 || clip_area/span_area < 1e-6) {
                        continue;
                    }
                    else if (std::abs(1-clip_area/span_area) < 1e-6) {
                        const IndexType number_of_integration_points = points_u * points_v;

                        IndexType initial_integration_size = rIntegrationPoints.size();

                        if (rIntegrationPoints.size() != initial_integration_size + number_of_integration_points) {
                            rIntegrationPoints.resize(initial_integration_size + number_of_integration_points);
                        }

                        typename IntegrationPointsArrayType::iterator integration_point_iterator = rIntegrationPoints.begin();
                        advance(integration_point_iterator, initial_integration_size);

                        IntegrationPointUtilities::IntegrationPoints2D(
                            integration_point_iterator,
                            points_u, points_v,
                            r_cell[0], r_cell[1],
                            r_cell[2], r_cell[3]);
                    }
                    else {
                        std::vector<Matrix> triangles;
                        for(IndexType i = 0; i < solution_inner.size(); ++i)
                        {
                            LocalRefinedBrepTrimmingUtilities::Triangulate_OPT(solution_inner[i], triangles, factor, span_area);
                        }

                        const SizeType number_of_points = std::max(points_u, points_v);

                        const IndexType number_of_integration_points = triangles.size() * IntegrationPointUtilities::s_gauss_triangle[number_of_points].size();

                        IndexType initial_integration_size = rIntegrationPoints.size();

                        if (rIntegrationPoints.size() != initial_integration_size + number_of_integration_points) {
                            rIntegrationPoints.resize(initial_integration_size + number_of_integration_points);
                        }

                        typename IntegrationPointsArrayType::iterator integration_point_iterator = rIntegrationPoints.begin();
                        advance(integration_point_iterator, initial_integration_size);

                        for (IndexType i = 0; i < triangles.size(); ++i)
                        {
                            IntegrationPointUtilities::IntegrationPointsTriangle2D(
                                integration_point_iterator,
                                number_of_points,
                                triangles[i](0, 0), triangles[i](1, 0), triangles[i](2, 0),
                                triangles[i](0, 1), triangles[i](1, 1), triangles[i](2, 1));
                        }
                    }
                    clipper_operation_outer.Clear();
                }
            }
        }
    };
    ///@} // Kratos Classes

    template<bool TShiftedBoundary>
    void LocalRefinedBrepTrimmingUtilities<TShiftedBoundary>::ComputeSpanTriangulation(
        const DenseVector<DenseVector<BrepCurveOnLocalRefinedSurfacePointerType>>& rOuterLoops,
        const DenseVector<DenseVector<BrepCurveOnLocalRefinedSurfacePointerType>>& rInnerLoops,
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
                    auto new_int_point = LocalRefinedBrepTrimmingUtilities::ToIntPoint(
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
                        auto new_int_point = LocalRefinedBrepTrimmingUtilities::ToIntPoint(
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
                    LocalRefinedBrepTrimmingUtilities::Triangulate_OPT(
                        solution_inner[i],
                        rTriangles,
                        factor,
                        span_area);
                }
            }
        }
    }

    template class KRATOS_API(KRATOS_CORE) LocalRefinedBrepTrimmingUtilities<true>;
    template class KRATOS_API(KRATOS_CORE) LocalRefinedBrepTrimmingUtilities<false>;
} // namespace Kratos.
