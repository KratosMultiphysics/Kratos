// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Richard Faasse
//                   Marjan Fathian
//                   Gennady Markelov
//

#include "custom_elements/U_Pw_small_strain_FIC_element.h"
#include "custom_elements/integration_coefficient_modifier_for_axisymmetric_element.h"
#include "includes/global_variables.h"
#include "includes/stream_serializer.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/test_utilities.h"

using namespace Kratos;

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(AxisymmetricIntegrationCoefficientsCalculator_ReturnsCorrectValue,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Set
    const auto axisymmetric_integration_coefficient_calculator = IntegrationCoefficientsCalculator{
        std::make_unique<IntegrationCoefficientModifierForAxisymmetricElement>()};
    // The shape function values for this integration point are 0.2, 0.5 and 0.3 for nodes 1, 2 and 3 respectively
    const Geometry<Node>::IntegrationPointType       integration_point(0.5, 0.3, 0.0, 0.5);
    const Geometry<Node>::IntegrationPointsArrayType integration_points{integration_point};
    const auto                                       detJs = Vector{ScalarVector{1, 2.0}};
    const auto p_element = ElementSetupUtilities::Create2D3NElement();

    // Act
    const auto calculated_coefficients = axisymmetric_integration_coefficient_calculator.Run<>(
        integration_points, detJs, p_element.get());

    // Assert
    // The expected number is calculated as follows:
    // 2.0 * pi * 0.8 (radius) * 2.0 (detJ) * 0.5 (weight) = 5.02655
    KRATOS_EXPECT_EQ(calculated_coefficients.size(), 1);
    KRATOS_EXPECT_RELATIVE_NEAR(calculated_coefficients[0], 5.02655, Defaults::relative_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(AxisymmetricFICElement_SaveLoadPreservesIntegrationCoefficients, KratosGeoMechanicsFastSuite)
{
    struct TestElement : UPwSmallStrainFICElement<2, 3> {
        using UPwBaseElement::CalculateIntegrationCoefficients;
    };

    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    const auto p_element = r_model_part.CreateNewElement(
        "UPwSmallStrainAxisymmetricFICElement2D3N", 1, std::vector<ModelPart::IndexType>{1, 2, 3},
        r_model_part.CreateNewProperties(0));
    auto serializer = StreamSerializer{};
    serializer.save("Element", *p_element);
    TestElement loaded;
    serializer.load("Element", loaded);

    const auto coefficients = loaded.CalculateIntegrationCoefficients({{0.5, 0.3, 0.0, 0.5}},
                                                                      Vector{ScalarVector{1, 2.0}});
    // At this point the radius is 0.8 and the weight times the Jacobian is 1.
    KRATOS_EXPECT_NEAR(coefficients[0], 2.0 * Globals::Pi * 0.8, Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(AxisymmetricIntegrationCoefficientsCalculator_CloneReturnsNotNullptr,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Set
    const auto axisymmetric_integration_coefficient_calculator = IntegrationCoefficientsCalculator{
        std::make_unique<IntegrationCoefficientModifierForAxisymmetricElement>()};

    // Act
    const auto clone_modifier = axisymmetric_integration_coefficient_calculator.CloneModifier();

    // Assert
    KRATOS_EXPECT_NE(clone_modifier, nullptr);
}
} // namespace Kratos::Testing
