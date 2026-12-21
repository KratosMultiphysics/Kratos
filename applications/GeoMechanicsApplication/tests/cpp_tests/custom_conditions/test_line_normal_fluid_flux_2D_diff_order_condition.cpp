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

#include "custom_conditions/line_normal_fluid_flux_2D_diff_order_condition.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_aliases.h"
#include "geometries/line_2d_4.h"
#include "geometries/line_2d_5.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <vector>

namespace
{

using namespace Kratos;

// Straight horizontal line of length 2 with a uniform normal fluid flux of 3 on all nodes
template <typename TGeometry>
Condition::Pointer CreateFluidFluxConditionWithUniformFlux(const std::vector<double>& rNodalXCoordinates)
{
    auto points = std::vector<Point>{};
    for (const auto x : rNodalXCoordinates) {
        points.emplace_back(x, 0.0, 0.0);
    }
    auto nodes = Testing::ElementSetupUtilities::GenerateNodes(points);
    Testing::ElementSetupUtilities::AddVariablesToNodes(
        nodes,
        Geo::ConstVariableDataRefs{std::cref(NORMAL_FLUID_FLUX), std::cref(WATER_PRESSURE),
                                   std::cref(DISPLACEMENT)},
        Geo::ConstVariableRefs{std::cref(WATER_PRESSURE), std::cref(DISPLACEMENT_X),
                               std::cref(DISPLACEMENT_Y)});
    for (auto& r_node : nodes) {
        r_node.FastGetSolutionStepValue(NORMAL_FLUID_FLUX) = 3.0;
    }

    auto p_condition = make_intrusive<LineNormalFluidFlux2DDiffOrderCondition>(
        1, Kratos::make_shared<TGeometry>(nodes), std::make_shared<Properties>(0));
    p_condition->Initialize(ProcessInfo{});
    return p_condition;
}

std::vector<std::size_t> GetIdsOfWaterPressureDofs(const Condition& rCondition)
{
    auto dofs = Condition::DofsVectorType{};
    rCondition.GetDofList(dofs, ProcessInfo{});
    auto result = std::vector<std::size_t>{};
    for (const auto* p_dof : dofs) {
        if (p_dof->GetVariable() == WATER_PRESSURE) result.push_back(p_dof->Id());
    }
    return result;
}

} // namespace

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(LineNormalFluidFlux2DDiffOrderCondition_DistributesUniformFluxWithCubicPressureFor5Nodes,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_condition = CreateFluidFluxConditionWithUniformFlux<Line2D5<Node>>({0.0, 2.0, 0.5, 1.0, 1.5});

    // Act
    auto rhs = Vector{};
    p_condition->CalculateRightHandSide(rhs, ProcessInfo{});

    // Assert: the pressure nodes are the end nodes and the nodes at 1/4 and 3/4 of the line
    KRATOS_EXPECT_EQ(GetIdsOfWaterPressureDofs(*p_condition), (std::vector<std::size_t>{1, 2, 3, 5}));
    auto expected_rhs = Vector{ZeroVector{14}};
    expected_rhs[10]  = -1.0 / 3.0;
    expected_rhs[11]  = -1.0 / 3.0;
    expected_rhs[12]  = -8.0 / 3.0;
    expected_rhs[13]  = -8.0 / 3.0;
    KRATOS_EXPECT_VECTOR_NEAR(rhs, expected_rhs, 1e-12)
}

KRATOS_TEST_CASE_IN_SUITE(LineNormalFluidFlux2DDiffOrderCondition_DistributesUniformFluxWithQuadraticPressureFor4Nodes,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_condition =
        CreateFluidFluxConditionWithUniformFlux<Line2D4<Node>>({0.0, 2.0, 2.0 / 3.0, 4.0 / 3.0});

    // Act
    auto rhs = Vector{};
    p_condition->CalculateRightHandSide(rhs, ProcessInfo{});

    // Assert: the end nodes and the inner node next to the end node with the lowest Id
    KRATOS_EXPECT_EQ(GetIdsOfWaterPressureDofs(*p_condition), (std::vector<std::size_t>{1, 2, 3}));
    auto expected_rhs = Vector{ZeroVector{11}};
    expected_rhs[8]   = 0.0;
    expected_rhs[9]   = -1.5;
    expected_rhs[10]  = -4.5;
    KRATOS_EXPECT_VECTOR_NEAR(rhs, expected_rhs, 1e-12)
}

} // namespace Kratos::Testing
