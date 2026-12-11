//     |  /           |
//     ' /   __| _` | __|  _ \   __|
//     . \  |   (   | |   (   |\__ `
//    _|\_\_|  \__,_|\__|\___/ ____/
//                    Multi-Physics
//
//   License:         BSD License
//                    Kratos default license: kratos/license.txt
//
//   Main author:     Nicolò Antonelli
//

#include <array>
#include <vector>
#include "testing/testing.h"
#include "containers/model.h"
#include "geometries/quadrilateral_2d_4.h"
#include "processes/structured_mesh_generator_process.h"
#include "utilities/multipatch_gap_utilities.h"

namespace Kratos::Testing {
namespace {
void Mesh(ModelPart& rPart, double X, double Y, double Size, double Angle,
          int Divisions, int Start)
{
    const double c = std::cos(Angle), s = std::sin(Angle);
    Geometry<Node>::PointsArrayType points;
    for (const auto& p:std::vector<std::array<double, 2>>{{0, 0}, {0, 1}, {1, 1}, {1, 0}}) {
        const double x = Size*(p[0]-0.5), y = Size*(p[1]-0.5);
        points.push_back(Kratos::make_intrusive<Node>(points.size()+1, X+Size/2+c*x-s*y, Y+Size/2+s*x+c*y, 0.0));
    }
    Quadrilateral2D4<Node> domain(points);
    Parameters settings(R"({"element_name":"Element2D4N", "number_of_divisions":[1,1,1],
        "create_skin_sub_model_part":false,"start_node_id":1,"start_element_id":1,
        "elements_properties_id":0})");
    settings["number_of_divisions"][0].SetInt(Divisions);
    settings["number_of_divisions"][1].SetInt(Divisions);
    settings["start_node_id"].SetInt(Start);
    settings["start_element_id"].SetInt(Start);
    // Each generated patch belongs to the same root and needs its own properties.
    settings["elements_properties_id"].SetInt(Start);
    StructuredMeshGeneratorProcess(domain, rPart, settings).Execute();
}
}
KRATOS_TEST_CASE_IN_SUITE(FemMultipatchGapCoverageAndQ1Extension, KratosCoreFastSuite)
{
    for (const double angle:{0.0, 0.4014257279586958, 0.7853981633974483}) {
        Model model;
        auto& root = model.CreateModelPart("Fluid");
        auto& bg = root.CreateSubModelPart("Background");
        auto& inner = root.CreateSubModelPart("Inner");
        Mesh(bg, 0.0, 0.0, 1.0, 0.0, 12, 1);
        Mesh(inner, 0.33, 0.37, 0.32, angle, 5, 1000);
        const auto nodes = root.NumberOfNodes();
        const auto owners = FemMultipatchGapUtilities::UpdateActivation(bg, {&inner}, 1e-10);
        const auto data = FemMultipatchGapUtilities::Build(bg, inner, 1e-10);
        KRATOS_EXPECT_GT(data.Cells.size(), 0);
        double active_area = 0.0, gap_area = 0.0, perimeter = 0.0;
        for (const auto& e:bg.Elements()) if (e.Is(ACTIVE)) active_area+=e.GetGeometry().Area();
        for (const auto& segment:data.Physical) perimeter+=norm_2(segment.End-segment.Start);
        KRATOS_EXPECT_NEAR(perimeter, 4*0.32, 1e-10);
        for (const auto& cell:data.Cells) {
            const auto& g = *cell.pQuadrature;
            const auto method = GeometryData::IntegrationMethod::GI_GAUSS_2;
            const auto& ips = g.IntegrationPoints(method);
            const auto& n = g.ShapeFunctionsValues(method);
            Geometry<Node>::ShapeFunctionsGradientsType gradients;
            Vector determinants;
            g.ShapeFunctionsIntegrationPointsGradients(gradients, determinants, method);
            for (std::size_t k = 0; k<ips.size(); ++k) {
                Geometry<Node>::CoordinatesArrayType p = ZeroVector(3);
                g.GlobalCoordinates(p, ips[k]);
                gap_area+=ips[k].Weight()*determinants[k];
                double one = 0, x = 0, y = 0, xy = 0, gx = 0, gy = 0, xyx = 0, xyy = 0;
                for (std::size_t i = 0; i<4; ++i) {
                    one+=n(k, i); x+=n(k, i)*g[i].X(); y+=n(k, i)*g[i].Y();
                    xy+=n(k, i)*g[i].X()*g[i].Y();
                    gx+=gradients[k](i, 0); gy+=gradients[k](i, 1);
                    xyx+=gradients[k](i, 0)*g[i].X()*g[i].Y();
                    xyy+=gradients[k](i, 1)*g[i].X()*g[i].Y();
                }
                KRATOS_EXPECT_NEAR(one, 1.0, 1e-12);
                KRATOS_EXPECT_NEAR(x, p[0], 1e-12); KRATOS_EXPECT_NEAR(y, p[1], 1e-12);
                KRATOS_EXPECT_NEAR(xy, p[0]*p[1], 1e-12);
                KRATOS_EXPECT_NEAR(gx, 0.0, 1e-12); KRATOS_EXPECT_NEAR(gy, 0.0, 1e-12);
                KRATOS_EXPECT_NEAR(xyx, p[1], 1e-12); KRATOS_EXPECT_NEAR(xyy, p[0], 1e-12);
            }
        }
        KRATOS_EXPECT_NEAR(active_area+gap_area+0.32*0.32, 1.0, 1e-10);
        KRATOS_EXPECT_EQ(nodes, root.NumberOfNodes());
        KRATOS_EXPECT_EQ(bg.NumberOfElements(), 144);
        KRATOS_EXPECT_GT(owners.size(), 0);
    }
}
KRATOS_TEST_CASE_IN_SUITE(FemMultipatchGapFittedLimitAndInvalidOwnership, KratosCoreFastSuite)
{
    Model model;
    auto& root = model.CreateModelPart("Fluid");
    auto& bg = root.CreateSubModelPart("Background");
    auto& inner = root.CreateSubModelPart("Inner");
    Mesh(bg, 0, 0, 1, 0, 8, 1); Mesh(inner, 0.25, 0.25, 0.5, 0, 3, 1000);
    FemMultipatchGapUtilities::UpdateActivation(bg, {&inner}, 1e-10);
    const auto data = FemMultipatchGapUtilities::Build(bg, inner, 1e-10);
    KRATOS_EXPECT_EQ(data.Cells.size(), 0);
    double length = 0.0;
    for (const auto& s:data.Physical) length+=norm_2(s.End-s.Start);
    KRATOS_EXPECT_NEAR(length, 2.0, 1e-10);
    auto& other = root.CreateSubModelPart("Other");
    Mesh(other, 0.4, 0.4, 0.2, 0, 2, 2000);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FemMultipatchGapUtilities::UpdateActivation(bg, {&inner, &other}, 1e-10),"overlap");
}

KRATOS_TEST_CASE_IN_SUITE(FemMultipatchLevelSetGapUsesParentNodeFan, KratosCoreFastSuite)
{
    Model model;
    auto& phase = model.CreateModelPart("Water");
    auto properties = phase.CreateNewProperties(1);
    phase.CreateNewNode(1, 0.0, 0.50, 0.0);
    phase.CreateNewNode(2, 0.05, 0.50, 0.0);
    phase.CreateNewNode(3, 0.05, 0.55, 0.0);
    phase.CreateNewNode(4, 0.0, 0.55, 0.0);
    auto parent = phase.CreateNewElement("Element2D4N", 1, {1, 2, 3, 4}, properties);
    Matrix contour(17, 2);
    for (std::size_t i = 0; i < 17; ++i) {
        const double x = 0.05 * i / 16.0;
        contour(i, 0) = x;
        contour(i, 1) = 0.58 - 0.01 * x - 0.05 * x * x;
    }
    const auto data = FemMultipatchGapUtilities::BuildLevelSetPhase(phase, contour, true, 1e-10);
    KRATOS_EXPECT_EQ(data.Physical.size(), 16);
    KRATOS_EXPECT_EQ(data.Cells.size(), 17);
    double area = 0.0;
    for (const auto& cell : data.Cells) {
        KRATOS_EXPECT_EQ(cell.pParent->Id(), parent->Id());
        bool has_surrogate_node = false;
        for (const auto& vertex : cell.Vertices) {
            has_surrogate_node = has_surrogate_node ||
                norm_2(vertex - parent->GetGeometry()[2].Coordinates()) < 1e-12 ||
                norm_2(vertex - parent->GetGeometry()[3].Coordinates()) < 1e-12;
        }
        KRATOS_EXPECT_TRUE(has_surrogate_node);
        const auto& a = cell.Vertices[0];
        const auto& b = cell.Vertices[1];
        const auto& c = cell.Vertices[2];
        const double determinant = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
        KRATOS_EXPECT_GT(determinant, 0.0);
        const double edge_sum = inner_prod(b-a, b-a) + inner_prod(c-b, c-b) + inner_prod(a-c, a-c);
        KRATOS_EXPECT_GT(2.0 * std::sqrt(3.0) * determinant / edge_sum, 0.01);
        const auto& g = *cell.pQuadrature;
        const auto method = GeometryData::IntegrationMethod::GI_GAUSS_2;
        Geometry<Node>::ShapeFunctionsGradientsType gradients;
        Vector determinants;
        g.ShapeFunctionsIntegrationPointsGradients(gradients, determinants, method);
        double quadrature_area = 0.0, first_moment_x = 0.0, first_moment_y = 0.0;
        double second_moment_x = 0.0, second_moment_y = 0.0, mixed_moment = 0.0;
        const auto& points = g.IntegrationPoints(method);
        KRATOS_EXPECT_EQ(points.size(), 3);
        for (std::size_t i = 0; i < points.size(); ++i) {
            Geometry<Node>::CoordinatesArrayType point = ZeroVector(3);
            g.GlobalCoordinates(point, points[i]);
            const double weight = points[i].Weight() * determinants[i];
            quadrature_area += weight;
            first_moment_x += weight * point[0];
            first_moment_y += weight * point[1];
            second_moment_x += weight * point[0] * point[0];
            second_moment_y += weight * point[1] * point[1];
            mixed_moment += weight * point[0] * point[1];
        }
        KRATOS_EXPECT_NEAR(quadrature_area, 0.5 * determinant, 1e-12);
        KRATOS_EXPECT_NEAR(first_moment_x, quadrature_area * (a[0] + b[0] + c[0]) / 3.0, 1e-12);
        KRATOS_EXPECT_NEAR(first_moment_y, quadrature_area * (a[1] + b[1] + c[1]) / 3.0, 1e-12);
        for (std::size_t d = 0; d < 2; ++d) {
            const double exact = quadrature_area * (a[d] * a[d] + b[d] * b[d] + c[d] * c[d]
                + a[d] * b[d] + b[d] * c[d] + c[d] * a[d]) / 6.0;
            KRATOS_EXPECT_NEAR(d == 0 ? second_moment_x : second_moment_y, exact, 1e-12);
        }
        const double exact_xy = quadrature_area * ((a[0] + b[0] + c[0]) * (a[1] + b[1] + c[1])
            + a[0] * a[1] + b[0] * b[1] + c[0] * c[1]) / 12.0;
        KRATOS_EXPECT_NEAR(mixed_moment, exact_xy, 1e-12);
        area += quadrature_area;
    }
    for (const auto& segment : data.Physical) {
        bool found = false;
        for (const auto& cell : data.Cells) {
            bool has_start = false, has_end = false;
            for (const auto& vertex : cell.Vertices) {
                has_start = has_start || norm_2(vertex - segment.Start) < 1e-12;
                has_end = has_end || norm_2(vertex - segment.End) < 1e-12;
            }
            found = found || (has_start && has_end);
        }
        KRATOS_EXPECT_TRUE(found);
    }
    double expected_area = 0.0;
    for (std::size_t i = 1; i < contour.size1(); ++i) {
        expected_area += 0.5 * (contour(i, 0) - contour(i-1, 0)) *
                         (contour(i, 1) + contour(i-1, 1) - 1.10);
    }
    KRATOS_EXPECT_NEAR(area, expected_area, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FemMultipatchLevelSetTriangularParents, KratosCoreFastSuite)
{
    Model model;
    auto& r_phase = model.CreateModelPart("Water");
    auto p_properties = r_phase.CreateNewProperties(1);
    r_phase.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_phase.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_phase.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_phase.CreateNewNode(4, 2.0, 0.0, 0.0);
    r_phase.CreateNewNode(5, 2.0, 1.0, 0.0);
    r_phase.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);
    r_phase.CreateNewElement("Element2D3N", 2, {2, 4, 5}, p_properties);
    Matrix contour(2, 2);
    contour(0, 0) = 0.0; contour(0, 1) = 1.2;
    contour(1, 0) = 2.0; contour(1, 1) = 1.2;
    const auto data = FemMultipatchGapUtilities::BuildLevelSetPhase(r_phase, contour, true, 1e-10);
    KRATOS_EXPECT_EQ(data.Surrogate.size(), 2);
    KRATOS_EXPECT_EQ(data.Physical.size(), 2);
    KRATOS_EXPECT_EQ(data.Connectors.size(), 2);
    double gap_area = 0.0;
    for (const auto& r_cell : data.Cells) {
        KRATOS_EXPECT_EQ(r_cell.pParent->GetGeometry().size(), 3);
        const auto& r_geometry = *r_cell.pQuadrature;
        const auto method = GeometryData::IntegrationMethod::GI_GAUSS_1;
        const auto& r_points = r_geometry.IntegrationPoints(method);
        const auto& r_shape = r_geometry.ShapeFunctionsValues(method);
        Vector determinants;
        Geometry<Node>::ShapeFunctionsGradientsType gradients;
        r_geometry.ShapeFunctionsIntegrationPointsGradients(gradients, determinants, method);
        for (std::size_t g = 0; g < r_points.size(); ++g) {
            gap_area += r_points[g].Weight() * determinants[g];
            Geometry<Node>::CoordinatesArrayType point = ZeroVector(3);
            r_geometry.GlobalCoordinates(point, r_points[g]);
            double x = 0.0, y = 0.0, sum = 0.0;
            for (std::size_t i = 0; i < 3; ++i) {
                sum += r_shape(g, i);
                x += r_shape(g, i) * r_geometry[i].X();
                y += r_shape(g, i) * r_geometry[i].Y();
            }
            KRATOS_EXPECT_NEAR(sum, 1.0, 1e-12);
            KRATOS_EXPECT_NEAR(x, point[0], 1e-12);
            KRATOS_EXPECT_NEAR(y, point[1], 1e-12);
        }
    }
    KRATOS_EXPECT_NEAR(gap_area + 1.0, 2.4, 1e-10);
}

KRATOS_TEST_CASE_IN_SUITE(FemMultipatchLevelSetTriangularAirPhase, KratosCoreFastSuite)
{
    Model model;
    auto& r_phase = model.CreateModelPart("Air");
    auto p_properties = r_phase.CreateNewProperties(1);
    r_phase.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_phase.CreateNewNode(2, 1.0, 1.0, 0.0);
    r_phase.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_phase.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);
    Matrix contour(2, 2);
    contour(0, 0) = 0.0; contour(0, 1) = -0.2;
    contour(1, 0) = 1.0; contour(1, 1) = -0.2;
    const auto data = FemMultipatchGapUtilities::BuildLevelSetPhase(r_phase, contour, false, 1e-10);
    KRATOS_EXPECT_EQ(data.Surrogate.size(), 1);
    KRATOS_EXPECT_EQ(data.Physical.size(), 1);
    double area = 0.0;
    for (const auto& r_cell : data.Cells) {
        const auto& a = r_cell.Vertices[0];
        const auto& b = r_cell.Vertices[1];
        const auto& c = r_cell.Vertices[2];
        area += 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
    }
    KRATOS_EXPECT_NEAR(area + 0.5, 1.2, 1e-10);
}

KRATOS_TEST_CASE_IN_SUITE(FemMultipatchLevelSetGapNonStarShapedFallback, KratosCoreFastSuite)
{
    Model model;
    auto& phase = model.CreateModelPart("Water");
    auto properties = phase.CreateNewProperties(1);
    phase.CreateNewNode(1, 0.0, -1.0, 0.0);
    phase.CreateNewNode(2, 1.0, -1.0, 0.0);
    phase.CreateNewNode(3, 1.0, 0.0, 0.0);
    phase.CreateNewNode(4, 0.0, 0.0, 0.0);
    phase.CreateNewElement("Element2D4N", 1, {1, 2, 3, 4}, properties);
    Matrix contour(5, 2);
    for (std::size_t i = 0; i < 5; ++i) {
        contour(i, 0) = 0.25 * i;
        contour(i, 1) = i % 2 == 0 ? 0.4 : 0.1;
    }
    const auto data = FemMultipatchGapUtilities::BuildLevelSetPhase(phase, contour, true, 1e-10);
    KRATOS_EXPECT_EQ(data.Physical.size(), 4);
    double total_area = 0.0;
    bool has_triangle_without_surrogate_endpoint = false;
    for (const auto& cell : data.Cells) {
        const auto& a = cell.Vertices[0];
        const auto& b = cell.Vertices[1];
        const auto& c = cell.Vertices[2];
        const double determinant = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
        KRATOS_EXPECT_GT(determinant, 0.0);
        total_area += 0.5 * determinant;
        bool has_endpoint = false;
        for (const auto& vertex : cell.Vertices) {
            has_endpoint = has_endpoint || (std::abs(vertex[1]) < 1e-12 &&
                (std::abs(vertex[0]) < 1e-12 || std::abs(vertex[0]-1.0) < 1e-12));
        }
        has_triangle_without_surrogate_endpoint = has_triangle_without_surrogate_endpoint || !has_endpoint;
    }
    KRATOS_EXPECT_TRUE(has_triangle_without_surrogate_endpoint);
    KRATOS_EXPECT_NEAR(total_area, 0.25, 1e-12);
}
} // namespace Kratos::Testing
