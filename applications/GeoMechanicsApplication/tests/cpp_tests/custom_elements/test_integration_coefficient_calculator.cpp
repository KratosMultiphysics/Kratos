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
//                   Gennady Markelov
//

#include "custom_elements/integration_coefficient_modifier_for_axisymmetric_element.h"
#include "custom_elements/integration_coefficient_modifier_for_interface_element.h"
#include "custom_elements/integration_coefficients_calculator.hpp"
#include "geo_mechanics_application_variables.h"
#include "includes/stream_serializer.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/test_utilities.h"

#include <array>

using namespace Kratos;

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(IntegrationCoefficientsCalculatorWithoutModifier_ReturnsCorrectValue,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Set
    const auto integration_coefficient_calculator = IntegrationCoefficientsCalculator{};
    const Geometry<Node>::IntegrationPointType       integration_point(0.0, 0.0, 0.0, 0.5);
    const Geometry<Node>::IntegrationPointsArrayType integration_points{integration_point};
    const auto                                       detJs = Vector{ScalarVector{1, 2.0}};

    // Act
    const auto calculated_coefficients = integration_coefficient_calculator.Run<>(integration_points, detJs);

    // Assert
    // The expected number is calculated as follows:
    // 2.0 (detJ) * 0.5 (weight) = 1.0
    KRATOS_EXPECT_EQ(calculated_coefficients.size(), 1);
    KRATOS_EXPECT_NEAR(calculated_coefficients[0], 1.0, Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(IntegrationCoefficientsCalculatorWithoutModifier_CloneReturnsNullptr,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Set
    const auto integration_coefficient_calculator = IntegrationCoefficientsCalculator{};

    // Act
    const auto clone_modifier = integration_coefficient_calculator.CloneModifier();

    // Assert
    KRATOS_EXPECT_EQ(clone_modifier, nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(IntegrationCoefficientsCalculator_SaveLoadPreservesModifiers, KratosGeoMechanicsFastSuite)
{
    const auto p_element = ElementSetupUtilities::Create2D3NElement();
    p_element->GetProperties().SetValue(GEO_CONTACT_SURFACE_PERIMETER, 3.0);
    const Geo::IntegrationPointVectorType integration_points{{0.5, 0.3, 0.0, 0.5}};
    const auto                            det_js = Vector{ScalarVector{1, 2.0}};

    const auto calculators = std::array{
        IntegrationCoefficientsCalculator{std::make_unique<IntegrationCoefficientModifierForAxisymmetricElement>()},
        IntegrationCoefficientsCalculator{std::make_unique<IntegrationCoefficientModifierForInterfaceElement>()},
        IntegrationCoefficientsCalculator{}};
    auto loaded = IntegrationCoefficientsCalculator{};
    for (const auto& r_calculator : calculators) {
        auto serializer = StreamSerializer{};
        serializer.save("Calculator", r_calculator);
        serializer.load("Calculator", loaded);

        const auto expected = r_calculator.Run(integration_points, det_js, p_element.get());
        const auto actual   = loaded.Run(integration_points, det_js, p_element.get());
        KRATOS_EXPECT_VECTOR_NEAR(actual, expected, Defaults::absolute_tolerance);
    }
}
} // namespace Kratos::Testing
