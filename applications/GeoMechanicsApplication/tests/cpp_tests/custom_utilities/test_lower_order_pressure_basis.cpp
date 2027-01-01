// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Gennady Markelov
//

#include "custom_utilities/lower_order_pressure_basis.h"
#include "custom_utilities/ublas_utilities.h"
#include "geometries/hexahedra_3d_20.h"
#include "geometries/hexahedra_3d_27.h"
#include "geometries/line_2d_3.h"
#include "geometries/line_2d_4.h"
#include "geometries/line_2d_5.h"
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/tetrahedra_3d_10.h"
#include "geometries/triangle_2d_10.h"
#include "geometries/triangle_2d_15.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/triangle_3d_6.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <algorithm>
#include <utility>
#include <vector>

namespace
{

using namespace Kratos;

// The basis only depends on local coordinates, so the nodal positions are irrelevant here
template <typename TGeometry>
Geometry<Node>::Pointer CreateGeometryWithNodesAtOrigin(std::size_t NumberOfNodes)
{
    return Kratos::make_shared<TGeometry>(
        Testing::ElementSetupUtilities::GenerateNodes(std::vector<Point>(NumberOfNodes)));
}

// Bends the edges by moving all nodes, except the three corner nodes, proportionally to their position
PointerVector<Node> CreateNodesOfCurvedTriangle(std::vector<Point> Points)
{
    for (std::size_t i = 3; i < Points.size(); ++i) {
        Points[i] = Point{Points[i].X() + 0.03 * Points[i].Y(), Points[i].Y() - 0.05 * Points[i].X(), 0.0};
    }
    return Testing::ElementSetupUtilities::GenerateNodes(Points);
}

} // namespace

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T6InterpolatesLinearlyBetweenCornerNodes,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto geometry = Triangle2D6<Node>{
        ElementSetupUtilities::GenerateNodes(ElementSetupUtilities::CreatePointsFor2D6NElement())};

    // Act
    const auto basis = LowerOrderPressureBasis{geometry};

    // Assert
    KRATOS_EXPECT_EQ(basis.GetNumberOfPressureNodes(), std::size_t{3});
    KRATOS_EXPECT_EQ(basis.GetPressureNodes()[0].Id(), 1);
    KRATOS_EXPECT_EQ(basis.GetPressureNodes()[1].Id(), 2);
    KRATOS_EXPECT_EQ(basis.GetPressureNodes()[2].Id(), 3);
    KRATOS_EXPECT_EQ(basis.GetNonPressureNodeIndices(), (std::vector<std::size_t>{3, 4, 5}));

    const auto expected_transformation_matrix = UblasUtilities::CreateMatrix(
        {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {0.5, 0.5, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}});
    KRATOS_EXPECT_MATRIX_NEAR(basis.GetTransformationMatrix(), expected_transformation_matrix, 1e-12)
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_IsInterpolatoryAndPartitionOfUnityForAllSupportedGeometries,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto geometries_and_numbers_of_pressure_nodes =
        std::vector<std::pair<Geometry<Node>::Pointer, std::size_t>>{
            {CreateGeometryWithNodesAtOrigin<Line2D3<Node>>(3), 2},
            {CreateGeometryWithNodesAtOrigin<Line2D4<Node>>(4), 3},
            {CreateGeometryWithNodesAtOrigin<Line2D5<Node>>(5), 4},
            {CreateGeometryWithNodesAtOrigin<Triangle2D6<Node>>(6), 3},
            {CreateGeometryWithNodesAtOrigin<Triangle2D10<Node>>(10), 6},
            {CreateGeometryWithNodesAtOrigin<Triangle2D15<Node>>(15), 10},
            {CreateGeometryWithNodesAtOrigin<Triangle3D6<Node>>(6), 3},
            {CreateGeometryWithNodesAtOrigin<Quadrilateral2D8<Node>>(8), 4},
            {CreateGeometryWithNodesAtOrigin<Quadrilateral2D9<Node>>(9), 4},
            {CreateGeometryWithNodesAtOrigin<Quadrilateral3D8<Node>>(8), 4},
            {CreateGeometryWithNodesAtOrigin<Quadrilateral3D9<Node>>(9), 4},
            {CreateGeometryWithNodesAtOrigin<Tetrahedra3D10<Node>>(10), 4},
            {CreateGeometryWithNodesAtOrigin<Hexahedra3D20<Node>>(20), 8},
            {CreateGeometryWithNodesAtOrigin<Hexahedra3D27<Node>>(27), 8}};

    for (const auto& [p_geometry, number_of_pressure_nodes] : geometries_and_numbers_of_pressure_nodes) {
        // Act
        const auto basis = LowerOrderPressureBasis{*p_geometry};

        // Assert
        KRATOS_EXPECT_EQ(basis.GetNumberOfPressureNodes(), number_of_pressure_nodes);
        KRATOS_EXPECT_EQ(basis.GetNonPressureNodeIndices().size(),
                         p_geometry->PointsNumber() - number_of_pressure_nodes);

        const auto& r_transformation_matrix = basis.GetTransformationMatrix();
        const auto& r_non_pressure_indices  = basis.GetNonPressureNodeIndices();
        for (std::size_t i = 0, k = 0; i < p_geometry->PointsNumber(); ++i) {
            if (std::ranges::find(r_non_pressure_indices, i) != r_non_pressure_indices.end())
                continue;
            KRATOS_EXPECT_VECTOR_NEAR(Vector{row(r_transformation_matrix, i)},
                                      Vector{row(IdentityMatrix{number_of_pressure_nodes}, k)}, 1e-12)
            ++k;
        }
        for (std::size_t i = 0; i < p_geometry->PointsNumber(); ++i) {
            KRATOS_EXPECT_NEAR(sum(row(r_transformation_matrix, i)), 1.0, 1e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_Q9ReproducesBilinearFieldAtAllNodes, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_geometry        = CreateGeometryWithNodesAtOrigin<Quadrilateral2D9<Node>>(9);
    auto       local_coordinates = Matrix{};
    p_geometry->PointsLocalCoordinates(local_coordinates);
    const auto bilinear_field = [](double Xi, double Eta) {
        return 1.0 + 2.0 * Xi - 3.0 * Eta + 4.0 * Xi * Eta;
    };

    const auto basis            = LowerOrderPressureBasis{*p_geometry};
    auto       corner_pressures = Vector{4};
    for (std::size_t i = 0; i < 4; ++i) {
        corner_pressures[i] = bilinear_field(local_coordinates(i, 0), local_coordinates(i, 1));
    }

    // Act
    const Vector nodal_pressures = prod(basis.GetTransformationMatrix(), corner_pressures);

    // Assert
    auto expected_nodal_pressures = Vector{9};
    for (std::size_t i = 0; i < 9; ++i) {
        expected_nodal_pressures[i] = bilinear_field(local_coordinates(i, 0), local_coordinates(i, 1));
    }
    KRATOS_EXPECT_VECTOR_NEAR(nodal_pressures, expected_nodal_pressures, 1e-12)
}

// The gradients are mapped with the Jacobian of the corner geometry, not with that of the curved
// displacement geometry
KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T6ShapeFunctionsAndGradientsEqualThoseOfT3ForCurvedElement,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto nodes = CreateNodesOfCurvedTriangle(ElementSetupUtilities::CreatePointsFor2D6NElement());
    // Use the base class interface, since the derived geometries hide the integration-method overloads
    const Geometry<Node>::Pointer p_displacement_geometry = Kratos::make_shared<Triangle2D6<Node>>(nodes);
    const Geometry<Node>::Pointer p_corner_geometry =
        Kratos::make_shared<Triangle2D3<Node>>(nodes(0), nodes(1), nodes(2));
    const auto integration_method = GeometryData::IntegrationMethod::GI_GAUSS_2;

    const auto& r_displacement_local_gradients =
        p_displacement_geometry->ShapeFunctionsLocalGradients(integration_method);
    auto corner_gradients = Geometry<Node>::ShapeFunctionsGradientsType{};
    auto corner_det_j     = Vector{};
    p_corner_geometry->ShapeFunctionsIntegrationPointsGradients(corner_gradients, corner_det_j, integration_method);

    // Act
    const auto basis                           = LowerOrderPressureBasis{*p_displacement_geometry};
    const auto pressure_shape_functions_values = basis.CalculateShapeFunctionsValues(
        p_displacement_geometry->ShapeFunctionsValues(integration_method));

    // Assert
    KRATOS_EXPECT_MATRIX_NEAR(pressure_shape_functions_values,
                              p_corner_geometry->ShapeFunctionsValues(integration_method), 1e-12)
    for (std::size_t g = 0; g < r_displacement_local_gradients.size(); ++g) {
        KRATOS_EXPECT_MATRIX_NEAR(basis.CalculateShapeFunctionsGradients(r_displacement_local_gradients[g]),
                                  corner_gradients[g], 1e-10)
    }
}

// Exactness only holds for a field that is linear in the pressure node coordinates, as the gradients
// are mapped with the Jacobian of the pressure geometry instead of that of the displacement geometry
KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_PressureGeometryJacobianReproducesLinearGradientOnCurvedT10AndT15,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto expected_gradient = UblasUtilities::CreateVector({2.0, -3.0});
    const auto check_geometry    = [&expected_gradient](const Geometry<Node>& rGeometry) {
        const auto integration_method = GeometryData::IntegrationMethod::GI_GAUSS_2;
        const auto basis              = LowerOrderPressureBasis{rGeometry};
        auto       pressures          = Vector{basis.GetNumberOfPressureNodes()};
        for (std::size_t i = 0; i < pressures.size(); ++i) {
            const auto& r_node = basis.GetPressureNodes()[i];
            pressures[i] = 1.0 + expected_gradient[0] * r_node.X() + expected_gradient[1] * r_node.Y();
        }

        for (const auto& r_local_gradients : rGeometry.ShapeFunctionsLocalGradients(integration_method)) {
            // Act
            const Vector gradient =
                prod(trans(basis.CalculateShapeFunctionsGradients(r_local_gradients)), pressures);

            // Assert
            KRATOS_EXPECT_VECTOR_NEAR(gradient, expected_gradient, 1e-10)
        }
    };

    check_geometry(Triangle2D10<Node>{
        CreateNodesOfCurvedTriangle(ElementSetupUtilities::CreatePointsFor2D10NElement())});
    check_geometry(Triangle2D15<Node>{
        CreateNodesOfCurvedTriangle(ElementSetupUtilities::CreatePointsFor2D15NElement())});
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T10UsesQuadraticPressureOnCornersAndOneEdgeNodePerEdge,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_geometry        = CreateGeometryWithNodesAtOrigin<Triangle2D10<Node>>(10);
    auto       local_coordinates = Matrix{};
    p_geometry->PointsLocalCoordinates(local_coordinates);
    const auto quadratic_field = [](double Xi, double Eta) {
        return 1.0 + 2.0 * Xi - 3.0 * Eta + 4.0 * Xi * Xi - 5.0 * Xi * Eta + 6.0 * Eta * Eta;
    };

    // Act
    const auto basis = LowerOrderPressureBasis{*p_geometry};

    // Assert: node Ids are ascending, so per edge the node next to the first corner is chosen,
    // except for edge 2-0, where corner 0 has the lowest Id
    KRATOS_EXPECT_EQ(basis.GetNonPressureNodeIndices(), (std::vector<std::size_t>{4, 6, 7, 9}));

    auto pressures_at_pressure_nodes = Vector{basis.GetNumberOfPressureNodes()};
    for (std::size_t k = 0; const auto& r_node : basis.GetPressureNodes()) {
        const auto index = r_node.Id() - 1;
        pressures_at_pressure_nodes[k++] =
            quadratic_field(local_coordinates(index, 0), local_coordinates(index, 1));
    }
    const Vector nodal_pressures = prod(basis.GetTransformationMatrix(), pressures_at_pressure_nodes);
    auto expected_nodal_pressures = Vector{10};
    for (std::size_t i = 0; i < 10; ++i) {
        expected_nodal_pressures[i] = quadratic_field(local_coordinates(i, 0), local_coordinates(i, 1));
    }
    KRATOS_EXPECT_VECTOR_NEAR(nodal_pressures, expected_nodal_pressures, 1e-10)
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T10ChoosesEdgeNodesNextToCornersWithLowestId,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange: corner Ids in descending order
    auto nodes = ElementSetupUtilities::GenerateNodes(std::vector<Point>(10));
    nodes[0].SetId(300);
    nodes[1].SetId(200);
    nodes[2].SetId(100);

    // Act
    const auto basis = LowerOrderPressureBasis{Triangle2D10<Node>{nodes}};

    // Assert: the edge nodes next to corners 1 (edge 0-1) and 2 (edges 1-2 and 2-0) are chosen
    KRATOS_EXPECT_EQ(basis.GetNonPressureNodeIndices(), (std::vector<std::size_t>{3, 5, 8, 9}));
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T10NeighboursShareThePressureNodeOfTheirCommonEdge,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange: element B runs along the first edge of element A in the opposite direction
    const auto nodes_a = ElementSetupUtilities::GenerateNodes(std::vector<Point>(10));
    auto       nodes_b = ElementSetupUtilities::GenerateNodes(std::vector<Point>(10));
    for (auto& r_node : nodes_b) {
        r_node.SetId(r_node.Id() + 10);
    }
    nodes_b(0) = nodes_a(1);
    nodes_b(1) = nodes_a(0);
    nodes_b(3) = nodes_a(4);
    nodes_b(4) = nodes_a(3);

    // Act
    const auto basis_a = LowerOrderPressureBasis{Triangle2D10<Node>{nodes_a}};
    const auto basis_b = LowerOrderPressureBasis{Triangle2D10<Node>{nodes_b}};

    // Assert
    const auto common_edge_ids    = std::vector<std::size_t>{1, 2, 4, 5};
    const auto ids_on_common_edge = [&common_edge_ids](const LowerOrderPressureBasis& rBasis) {
        auto result = std::vector<std::size_t>{};
        for (const auto& r_node : rBasis.GetPressureNodes()) {
            if (std::ranges::find(common_edge_ids, r_node.Id()) != common_edge_ids.end())
                result.push_back(r_node.Id());
        }
        std::ranges::sort(result);
        return result;
    };
    KRATOS_EXPECT_EQ(ids_on_common_edge(basis_a), (std::vector<std::size_t>{1, 2, 4}));
    KRATOS_EXPECT_EQ(ids_on_common_edge(basis_b), ids_on_common_edge(basis_a));
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T15UsesCubicPressureOnTenOfItsNodes, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_geometry        = CreateGeometryWithNodesAtOrigin<Triangle2D15<Node>>(15);
    auto       local_coordinates = Matrix{};
    p_geometry->PointsLocalCoordinates(local_coordinates);
    const auto cubic_field = [](double Xi, double Eta) {
        return 1.0 + 2.0 * Xi - 3.0 * Eta + 4.0 * Xi * Xi - 5.0 * Xi * Eta + 6.0 * Eta * Eta +
               7.0 * Xi * Xi * Xi - 8.0 * Xi * Xi * Eta + 9.0 * Xi * Eta * Eta - 10.0 * Eta * Eta * Eta;
    };

    // Act
    const auto basis = LowerOrderPressureBasis{*p_geometry};

    // Assert
    auto pressure_node_ids = std::vector<std::size_t>{};
    for (const auto& r_node : basis.GetPressureNodes()) {
        pressure_node_ids.push_back(r_node.Id());
    }
    KRATOS_EXPECT_EQ(pressure_node_ids, (std::vector<std::size_t>{1, 2, 3, 4, 6, 7, 9, 10, 12, 13}));
    KRATOS_EXPECT_EQ(basis.GetNonPressureNodeIndices(), (std::vector<std::size_t>{4, 7, 10, 13, 14}));

    auto pressures_at_pressure_nodes = Vector{basis.GetNumberOfPressureNodes()};
    for (std::size_t k = 0; k < basis.GetNumberOfPressureNodes(); ++k) {
        const auto index = pressure_node_ids[k] - 1;
        pressures_at_pressure_nodes[k] =
            cubic_field(local_coordinates(index, 0), local_coordinates(index, 1));
    }
    const Vector nodal_pressures = prod(basis.GetTransformationMatrix(), pressures_at_pressure_nodes);
    auto expected_nodal_pressures = Vector{15};
    for (std::size_t i = 0; i < 15; ++i) {
        expected_nodal_pressures[i] = cubic_field(local_coordinates(i, 0), local_coordinates(i, 1));
    }
    KRATOS_EXPECT_VECTOR_NEAR(nodal_pressures, expected_nodal_pressures, 1e-10)
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T15NeighboursShareThePressureNodesOfTheirCommonEdge,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange: element B runs along the first edge of element A in the opposite direction
    const auto nodes_a = ElementSetupUtilities::GenerateNodes(std::vector<Point>(15));
    auto       nodes_b = ElementSetupUtilities::GenerateNodes(std::vector<Point>(15));
    for (auto& r_node : nodes_b) {
        r_node.SetId(r_node.Id() + 15);
    }
    nodes_b(0) = nodes_a(1);
    nodes_b(1) = nodes_a(0);
    nodes_b(3) = nodes_a(5);
    nodes_b(4) = nodes_a(4);
    nodes_b(5) = nodes_a(3);

    // Act
    const auto basis_a = LowerOrderPressureBasis{Triangle2D15<Node>{nodes_a}};
    const auto basis_b = LowerOrderPressureBasis{Triangle2D15<Node>{nodes_b}};

    // Assert
    const auto common_edge_ids    = std::vector<std::size_t>{1, 2, 4, 5, 6};
    const auto ids_on_common_edge = [&common_edge_ids](const LowerOrderPressureBasis& rBasis) {
        auto result = std::vector<std::size_t>{};
        for (const auto& r_node : rBasis.GetPressureNodes()) {
            if (std::ranges::find(common_edge_ids, r_node.Id()) != common_edge_ids.end())
                result.push_back(r_node.Id());
        }
        std::ranges::sort(result);
        return result;
    };
    KRATOS_EXPECT_EQ(ids_on_common_edge(basis_a), (std::vector<std::size_t>{1, 2, 4, 6}));
    KRATOS_EXPECT_EQ(ids_on_common_edge(basis_b), ids_on_common_edge(basis_a));
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_ThrowsForUnsupportedGeometry, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto p_geometry = CreateGeometryWithNodesAtOrigin<Triangle2D3<Node>>(3);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        LowerOrderPressureBasis{*p_geometry},
        "Lower-order pressure basis is not available for geometry type")
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_GradientsThrowWhenLocalAndWorkingSpaceDimensionsDiffer,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto p_geometry = CreateGeometryWithNodesAtOrigin<Line2D3<Node>>(3);
    const auto basis      = LowerOrderPressureBasis{*p_geometry};

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        (void)basis.CalculateShapeFunctionsGradients(p_geometry->ShapeFunctionsLocalGradients(GeometryData::IntegrationMethod::GI_GAUSS_2)[0]), "Pressure shape function gradients require equal local (1) and working space (2) dimensions")
}

} // namespace Kratos::Testing
