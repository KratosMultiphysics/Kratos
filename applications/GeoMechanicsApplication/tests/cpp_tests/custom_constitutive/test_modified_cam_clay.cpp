// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/modified_cam_clay.h"
#include "custom_utilities/ublas_utilities.h"
#include "includes/mat_variables.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <cmath>
#include <limits>

namespace Kratos::Testing
{
namespace
{

Properties cam_clay_properties()
{
    auto properties = Properties{1};
    properties.SetValue(CRITICAL_STATE_LINE, 1.2);
    properties.SetValue(NORMAL_COMPRESSION_SLOPE, 0.04);
    properties.SetValue(SWELLING_SLOPE, 0.01);
    properties.SetValue(SHEAR_MODULUS, 5000.0);
    return properties;
}

Vector isotropic_vector(double Value)
{
    return UblasUtilities::CreateVector({Value, Value, Value, 0.0, 0.0, 0.0});
}

void check_cam_clay_tangent(const Geo::ModifiedCamClay&        rModel,
                            const Geo::ModifiedCamClay::State& rState,
                            const Vector&                     rIncrement)
{
    const auto     response = rModel.Integrate(rState, rIncrement);
    constexpr auto step     = 1.e-7;
    for (std::size_t j = 0; j < 6; ++j) {
        auto plus  = rIncrement;
        auto minus = rIncrement;
        plus[j] += step;
        minus[j] -= step;
        const auto forward  = rModel.Integrate(rState, plus);
        const auto backward = rModel.Integrate(rState, minus);
        const Vector column = (forward.UpdatedState.Stress - backward.UpdatedState.Stress) / (2.0 * step);
        for (std::size_t i = 0; i < 6; ++i) {
            KRATOS_EXPECT_NEAR(response.Tangent(i, j), column[i], 1.e-5);
        }
    }
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(ModifiedCamClay_IsotropicCompressionUnloadingAndReloading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto model = Geo::ModifiedCamClay{cam_clay_properties()};
    auto       state = Geo::ModifiedCamClay::State{isotropic_vector(-100.0), 120.0};

    // Integrate the swelling and virgin compression lines independently in log pressure.
    const auto compression = 0.01 * std::log(120.0 / 100.0) + 0.04 * std::log(150.0 / 120.0);
    const auto increment   = isotropic_vector(-compression / 3.0);
    const auto loaded      = model.Integrate(state, increment);
    KRATOS_EXPECT_VECTOR_NEAR(loaded.UpdatedState.Stress, isotropic_vector(-150.0), 1.e-10);
    KRATOS_EXPECT_NEAR(loaded.UpdatedState.PreconsolidationPressure, 150.0, 1.e-10);
    KRATOS_EXPECT_NEAR(loaded.Tangent(0, 0) + 2.0 * loaded.Tangent(0, 1), 3.0 * 150.0 / 0.04, 1.e-9);
    check_cam_clay_tangent(model, state, increment);

    const auto unloading = isotropic_vector(0.01 * std::log(150.0 / 110.0) / 3.0);
    state                = model.Integrate(loaded.UpdatedState, unloading).UpdatedState;
    KRATOS_EXPECT_VECTOR_NEAR(state.Stress, isotropic_vector(-110.0), 1.e-10);
    KRATOS_EXPECT_NEAR(state.PreconsolidationPressure, 150.0, 1.e-10);

    const auto reloading = isotropic_vector(-0.01 * std::log(140.0 / 110.0) / 3.0);
    const auto reloaded  = model.Integrate(state, reloading);
    KRATOS_EXPECT_VECTOR_NEAR(reloaded.UpdatedState.Stress, isotropic_vector(-140.0), 1.e-10);
    KRATOS_EXPECT_NEAR(reloaded.UpdatedState.PreconsolidationPressure, 150.0, 1.e-10);
    KRATOS_EXPECT_NEAR(reloaded.Tangent(3, 3), 5000.0, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(ModifiedCamClay_DrainedTriaxialCompression, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto model = Geo::ModifiedCamClay{cam_clay_properties()};
    const auto state = Geo::ModifiedCamClay::State{isotropic_vector(-100.0), 120.0};

    // Prescribe axial compression of 175 at constant confinement 100. The ellipse
    // gives pc = 156.25 at (p,q) = (125,75). Invert the associated flow at this endpoint.
    const auto plastic_volume = 0.03 * std::log(156.25 / 120.0);
    const auto volume         = 0.01 * std::log(125.0 / 100.0) + plastic_volume;
    const auto shear          = 75.0 / 15000.0 + (10.0 / 9.0) * plastic_volume;
    auto       increment      = isotropic_vector(-volume / 3.0 + shear / 2.0);
    increment[0] -= 1.5 * shear;

    const auto result   = model.Integrate(state, increment).UpdatedState;
    const auto expected = UblasUtilities::CreateVector({-175.0, -100.0, -100.0, 0.0, 0.0, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(result.Stress, expected, 1.e-10);
    KRATOS_EXPECT_NEAR(result.PreconsolidationPressure, 156.25, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(ModifiedCamClay_UndrainedTriaxialPaths, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Wood (1990), Soil Behaviour and Critical State Soil Mechanics. The undrained
    // stress path depends on the ratio kappa/lambda and the initial overconsolidation.
    auto properties = cam_clay_properties();
    properties.SetValue(CRITICAL_STATE_LINE, 1.02);
    properties.SetValue(SHEAR_MODULUS, 250.0);
    const auto model     = Geo::ModifiedCamClay{properties};
    const auto increment = UblasUtilities::CreateVector({-0.001, 0.0005, 0.0005, 0.0, 0.0, 0.0});

    for (const auto ocr : {1.6, 2.0, 8.0}) {
        auto       state   = Geo::ModifiedCamClay::State{isotropic_vector(-5.0), 5.0 * ocr};
        const auto yield_q = 1.02 * 5.0 * std::sqrt(ocr - 1.0);
        for (int step = 1; step <= 200; ++step) {
            state                = model.Integrate(state, increment).UpdatedState;
            const auto& r_stress = state.Stress;
            const auto  p        = -(r_stress[0] + r_stress[1] + r_stress[2]) / 3.0;
            const auto  q        = r_stress[1] - r_stress[0];
            KRATOS_EXPECT_NEAR(r_stress[1], r_stress[2], 1.e-12);
            if (0.75 * step <= yield_q) {
                KRATOS_EXPECT_NEAR(p, 5.0, 1.e-11);
                KRATOS_EXPECT_NEAR(q, 0.75 * step, 1.e-11);
            } else {
                const auto ratio = q / (1.02 * p);
                KRATOS_EXPECT_NEAR(p, 5.0 * std::pow(ocr / (1.0 + ratio * ratio), 0.75), 1.e-10);
                KRATOS_EXPECT_NEAR(state.PreconsolidationPressure, p * (1.0 + ratio * ratio), 1.e-10);
            }
        }
        const auto critical_p = 5.0 * std::pow(ocr / 2.0, 0.75);
        KRATOS_EXPECT_NEAR(state.Stress[1] - state.Stress[0], 1.02 * critical_p, 1.e-7);
        KRATOS_EXPECT_NEAR(state.PreconsolidationPressure, 2.0 * critical_p, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(ModifiedCamClay_ConsistentTangentForMixedStrainIncrements, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto model   = Geo::ModifiedCamClay{cam_clay_properties()};
    const auto initial = Geo::ModifiedCamClay::State{isotropic_vector(-100.0), 150.0};
    const auto elastic = UblasUtilities::CreateVector({-0.001, 0.0001, 0.0002, 0.001, -0.002, 0.001});
    const auto plastic = UblasUtilities::CreateVector({-0.012, 0.004, 0.003, 0.032, -0.005, 0.007});
    check_cam_clay_tangent(model, initial, elastic);
    check_cam_clay_tangent(model, initial, plastic);
    check_cam_clay_tangent(model, {initial.Stress, 500.0}, plastic);

    const auto sheared = model.Integrate(initial, plastic).UpdatedState;
    const auto rotated = UblasUtilities::CreateVector({0.002, -0.006, 0.003, 0.0, 0.005, 0.016});
    check_cam_clay_tangent(model, sheared, rotated);
}

KRATOS_TEST_CASE_IN_SUITE(ModifiedCamClay_RejectsInvalidParametersAndStates, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = cam_clay_properties();
    properties.SetValue(SWELLING_SLOPE, 0.04);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(Geo::ModifiedCamClay{properties}, "SWELLING_SLOPE");
    const auto model = Geo::ModifiedCamClay{cam_clay_properties()};
    const auto zero  = isotropic_vector(0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate({zero, 100.0}, zero), "positive mean");
    const auto infinity = std::numeric_limits<double>::infinity();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate({isotropic_vector(-100.0), infinity}, zero),
                                      "positive mean");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate({isotropic_vector(-100.0), 50.0}, zero),
                                      "outside the Modified Cam Clay yield surface");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN((void)model.Integrate({isotropic_vector(-100.0), 150.0}, ZeroVector(4)),
                                      "six stress and strain components");
}

} // namespace Kratos::Testing
