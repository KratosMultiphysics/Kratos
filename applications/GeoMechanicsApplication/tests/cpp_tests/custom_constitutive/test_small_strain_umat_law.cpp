// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Wijtze Pieter Kikstra
//

#include "custom_constitutive/small_strain_umat_2D_plane_strain_law.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_constitutive/umat_function.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <string_view>

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(UMATFindsSupportedEntryPoints, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    for (const auto* exported_name : {"umat", "Umat", "UMAT", "umat_", "Umat_", "UMAT_"}) {
        const auto lookup = [exported_name](const char* name) {
            return std::string_view{name} == exported_name ? name : nullptr;
        };
        KRATOS_EXPECT_STREQ(Geo::find_umat_function(lookup, false), exported_name);
        KRATOS_EXPECT_STREQ(Geo::find_umat_function(lookup, true), exported_name);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UMATPrefersOriginalEntryPoint, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto lookup = [](const char* name) { return name; };
    KRATOS_EXPECT_STREQ(Geo::find_umat_function(lookup, false), "umat");
    KRATOS_EXPECT_STREQ(Geo::find_umat_function(lookup, true), "umat_");
}

KRATOS_TEST_CASE_IN_SUITE(UMATRejectsUnknownEntryPoints, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto lookup = [](const char* name) {
        return std::string_view{name} == "uMaT" ? name : nullptr;
    };
    KRATOS_EXPECT_EQ(Geo::find_umat_function(lookup, false), nullptr);
    KRATOS_EXPECT_EQ(Geo::find_umat_function(lookup, true), nullptr);
}

class ParametrizedUMATLawTests : public ::testing::TestWithParam<std::tuple<Variable<Vector>, bool>>
{
};

TEST_P(ParametrizedUMATLawTests, SmallStrainUMATLaw_HasReturnsCorrectBoolValueForVectorVariables)
{
    // Arrange
    const auto& [vector_variable, expected_state] = GetParam();
    auto umat_law = SmallStrainUMAT2DPlaneStrainLaw{std::make_unique<ThreeDimensional>()};

    // Act & Assert
    KRATOS_EXPECT_EQ(umat_law.Has(vector_variable), expected_state);
}

INSTANTIATE_TEST_SUITE_P(KratosGeoMechanicsFastSuiteWithoutKernel,
                         ParametrizedUMATLawTests,
                         ::testing::Values(std::make_tuple(STATE_VARIABLES, true),
                                           std::make_tuple(CAUCHY_STRESS_VECTOR, true),
                                           std::make_tuple(TOTAL_STRESS_VECTOR, false)));
} // namespace Kratos::Testing