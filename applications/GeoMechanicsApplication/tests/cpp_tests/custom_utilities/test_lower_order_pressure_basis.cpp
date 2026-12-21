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
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/tetrahedra_3d_10.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/triangle_3d_6.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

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

} // namespace

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T6InterpolatesLinearlyBetweenCornerNodes,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto geometry =
        Triangle2D6<Node>{ElementSetupUtilities::GenerateNodes(ElementSetupUtilities::CreatePointsFor2D6NElement())};

    // Act
    const auto basis = LowerOrderPressureBasis{geometry};

    // Assert
    KRATOS_EXPECT_EQ(basis.GetNumberOfPressureNodes(), std::size_t{3});
    KRATOS_EXPECT_EQ(basis.GetPressureNodes()[0].Id(), 1);
    KRATOS_EXPECT_EQ(basis.GetPressureNodes()[1].Id(), 2);
    KRATOS_EXPECT_EQ(basis.GetPressureNodes()[2].Id(), 3);
    KRATOS_EXPECT_EQ(basis.GetNonPressureNodeIndices(), (std::vector<std::size_t>{3, 4, 5}));

    const auto expected_transformation_matrix = UblasUtilities::CreateMatrix({{1.0, 0.0, 0.0},
                                                                              {0.0, 1.0, 0.0},
                                                                              {0.0, 0.0, 1.0},
                                                                              {0.5, 0.5, 0.0},
                                                                              {0.0, 0.5, 0.5},
                                                                              {0.5, 0.0, 0.5}});
    KRATOS_EXPECT_MATRIX_NEAR(basis.GetTransformationMatrix(), expected_transformation_matrix, 1e-12)
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_IsInterpolatoryAndPartitionOfUnityForAllSupportedGeometries,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto geometries_and_numbers_of_pressure_nodes = std::vector<std::pair<Geometry<Node>::Pointer, std::size_t>>{
        {CreateGeometryWithNodesAtOrigin<Line2D3<Node>>(3), 2},
        {CreateGeometryWithNodesAtOrigin<Triangle2D6<Node>>(6), 3},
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
        for (std::size_t i = 0; i < number_of_pressure_nodes; ++i) {
            KRATOS_EXPECT_VECTOR_NEAR(Vector{row(r_transformation_matrix, i)},
                                      Vector{row(IdentityMatrix{number_of_pressure_nodes}, i)}, 1e-12)
        }
        for (std::size_t i = 0; i < p_geometry->PointsNumber(); ++i) {
            KRATOS_EXPECT_NEAR(sum(row(r_transformation_matrix, i)), 1.0, 1e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_Q9ReproducesBilinearFieldAtAllNodes,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_geometry = CreateGeometryWithNodesAtOrigin<Quadrilateral2D9<Node>>(9);
    auto       local_coordinates = Matrix{};
    p_geometry->PointsLocalCoordinates(local_coordinates);
    const auto bilinear_field = [](double Xi, double Eta) {
        return 1.0 + 2.0 * Xi - 3.0 * Eta + 4.0 * Xi * Eta;
    };

    const auto basis           = LowerOrderPressureBasis{*p_geometry};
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

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_T6ShapeFunctionsAndGradientsEqualThoseOfT3ForStraightElement,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto nodes = ElementSetupUtilities::GenerateNodes(ElementSetupUtilities::CreatePointsFor2D6NElement());
    // Use the base class interface, since the derived geometries hide the integration-method overloads
    const Geometry<Node>::Pointer p_displacement_geometry = Kratos::make_shared<Triangle2D6<Node>>(nodes);
    const Geometry<Node>::Pointer p_corner_geometry =
        Kratos::make_shared<Triangle2D3<Node>>(nodes(0), nodes(1), nodes(2));
    const auto integration_method = GeometryData::IntegrationMethod::GI_GAUSS_2;

    auto displacement_gradients = Geometry<Node>::ShapeFunctionsGradientsType{};
    auto displacement_det_j     = Vector{};
    p_displacement_geometry->ShapeFunctionsIntegrationPointsGradients(
        displacement_gradients, displacement_det_j, integration_method);
    auto corner_gradients = Geometry<Node>::ShapeFunctionsGradientsType{};
    auto corner_det_j     = Vector{};
    p_corner_geometry->ShapeFunctionsIntegrationPointsGradients(corner_gradients, corner_det_j, integration_method);

    // Act
    const auto basis = LowerOrderPressureBasis{*p_displacement_geometry};
    const auto pressure_shape_functions_values =
        basis.CalculateShapeFunctionsValues(p_displacement_geometry->ShapeFunctionsValues(integration_method));

    // Assert
    KRATOS_EXPECT_MATRIX_NEAR(pressure_shape_functions_values,
                              p_corner_geometry->ShapeFunctionsValues(integration_method), 1e-12)
    for (std::size_t g = 0; g < displacement_gradients.size(); ++g) {
        KRATOS_EXPECT_MATRIX_NEAR(basis.CalculateShapeFunctionsGradients(displacement_gradients[g]),
                                  corner_gradients[g], 1e-10)
    }
}

KRATOS_TEST_CASE_IN_SUITE(LowerOrderPressureBasis_ThrowsForUnsupportedGeometry, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto p_geometry = CreateGeometryWithNodesAtOrigin<Triangle2D3<Node>>(3);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(LowerOrderPressureBasis{*p_geometry},
                                      "Lower-order pressure basis is not available for geometry type")
}

} // namespace Kratos::Testing
