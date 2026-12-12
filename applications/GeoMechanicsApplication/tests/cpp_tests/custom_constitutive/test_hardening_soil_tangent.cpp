// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/hardening_soil/hardening_soil_integrator.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "testing/testing.h"
#include "tests/cpp_tests/custom_constitutive/hardening_soil_test_utilities.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.h"

namespace Kratos::Testing
{
namespace
{
// The two 3D cases prescribe the final principal stresses and frame U. Add the elastic
// compliance integral to U diag(n * slip + cap_normal * cap_volume) U^T to get the increment.
// Invert its stress derivative to get the expected rate. Each off-diagonal stress perturbation
// in the final frame multiplies the difference of principal plastic strains divided by the
// corresponding stress difference. At peak, include the strength equality and unknown slip.
auto CheckTangent(const Vector& rStress, const Vector& rIncrement, const Vector& rExpectedRate)
{
    const auto   integrator = HardeningSoilIntegrator{MakeHostunProperties(), ThreeDimensional{}};
    const auto   initial    = integrator.Initialize(rStress);
    auto         tangent    = Matrix{};
    const auto   state      = integrator.Integrate(initial, rIncrement, &tangent);
    const auto   direction  = UblasUtilities::CreateVector({0.3, -0.2, 0.1, 0.7, -0.35, 0.25});
    const Vector rate       = prod(tangent, direction);
    // Relative norm criterion of #15130. The largest centered perturbation on either
    // smooth branch gives less than 1.4e-5 truncation error in the inverse calculation.
    constexpr double tolerance = 1.e-4;
    KRATOS_EXPECT_NEAR(norm_2(rate - rExpectedRate), 0., tolerance * norm_2(rExpectedRate));

    const auto check_direction = [&](const Vector& rDirection) {
        const Vector predicted = prod(tangent, rDirection);
        for (const double h : {1.e-5, 3.e-6, 1.e-6}) {
            const auto   plus     = integrator.Integrate(initial, rIncrement + h * rDirection);
            const auto   minus    = integrator.Integrate(initial, rIncrement - h * rDirection);
            const Vector measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
            KRATOS_EXPECT_NEAR(norm_2(predicted - measured), 0., tolerance * norm_2(measured))
                << " for direction " << rDirection << " and strain perturbation " << h;
        }
    };
    check_direction(direction);
    for (std::size_t i = 0; i < rIncrement.size(); ++i) {
        check_direction(UnitVector(rIncrement.size(), i));
    }
    return state;
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NoncoaxialTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Scale the principal stresses by 1.02 and rotate by 0.07 rad about z. Both mechanisms
    // harden. Stress and history tolerances are below 1e-8 of their respective scales.
    const auto stress    = UblasUtilities::CreateVector({-250., -140., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-1.867421582904e-4, -8.998474178886e-5, 9.31262703526182e-5, -3.216701019110e-4, 0., 0.});
    const auto expected_rate = UblasUtilities::CreateVector(
        {15441.575664, -10245.113696, 7853.474411, 17319.196305, -7350.185039, 5786.882025});
    const auto state    = CheckTangent(stress, increment, expected_rate);
    const auto expected = UblasUtilities::CreateVector(
        {-254.4511173875289, -143.3488826124711, -102., -7.828368731541665, 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, 0.012719708931352184, 1.e-10);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, 217.12620527295098, 1.e-7);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakAndCapTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Scale the peak stresses by 1.01 and rotate by 0.04 rad about z. Add 0.0004 slip
    // beyond that needed to increase the shear history to the new peak value.
    const auto start = UblasUtilities::CreateVector({-353.7132037454109, -150., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-5.322783191809e-4, -5.364741183126e-5, 4.768986050540e-4, -3.639548462871e-4, 0., 0.});
    const auto expected_rate = UblasUtilities::CreateVector(
        {17504.283774, -11658.228048, 5301.574854, 16201.296242, -5771.768905, 5208.764113});
    const auto state    = CheckTangent(start, increment, expected_rate);
    const auto expected = UblasUtilities::CreateVector(
        {-356.9213107817808, -151.8290250010841, -101., -8.221237559071087, 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, 0.13154247036533745, 1.e-10);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, 304.3834889550428, 1.e-7);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OneSidedPeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Suppress cap loading. At peak with zero dilatancy the slip direction gives zero
    // stress rate. In the reverse direction the initial elastic rate is 2G times strain.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 450.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto stress     = UblasUtilities::CreateVector({-353.7132037454109, -150., -100., 0.});
    const auto initial    = integrator.Initialize(stress);
    const auto direction  = UblasUtilities::CreateVector({-0.5, 0., 0.5, 0.});
    const auto elastic    = UblasUtilities::CreateVector({25000., 0., -25000., 0.});
    // The first-order secant error from varying confinement is about 1.63e-5 at h=2e-7.
    for (const double h : {2.e-7, 1.e-7}) {
        const auto   slip   = integrator.Integrate(initial, h * direction);
        const auto   unload = integrator.Integrate(initial, -h * direction);
        const Vector rate   = (unload.mStressVector - stress) / h;
        KRATOS_EXPECT_VECTOR_NEAR(slip.mStressVector, stress, 1.e-7);
        KRATOS_EXPECT_NEAR(norm_2(rate - elastic), 0., 1.e-4 * norm_2(elastic));
        const double peak_ratio = stress[0] / stress[2];
        KRATOS_EXPECT_TRUE(unload.mStressVector[0] > peak_ratio * unload.mStressVector[2]);
        KRATOS_EXPECT_NEAR(slip.mPlasticShearStrain, initial.mPlasticShearStrain, 1.e-10);
        KRATOS_EXPECT_NEAR(unload.mPlasticShearStrain, initial.mPlasticShearStrain, 1.e-10);
        KRATOS_EXPECT_NEAR(slip.mPreconsolidationStress, 450., 1.e-7);
        KRATOS_EXPECT_NEAR(unload.mPreconsolidationStress, 450., 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SubsteppedTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Cross the discontinuous onset of contractive or dilative flow. Slight
    // rotation exercises the propagation of the previous eigenspace and histories.
    const auto stress    = UblasUtilities::CreateVector({-100., -100., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({-0.007, 0.0035, 0.0035, 0.0003, 0., 0.});
    for (const double angle : {-10., 20.}) {
        auto properties = MakeHostunProperties();
        properties.SetValue(GEO_DILATANCY_ANGLE, angle);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(stress);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_TRUE(end.mPreconsolidationStress > initial.mPreconsolidationStress);
        KRATOS_EXPECT_TRUE(end.mPlasticShearStrain > 0.);
        // Remain within one bisection interval of the activation point.
        for (const double h : {1.e-7, 1.e-8}) {
            for (std::size_t i = 0; i < increment.size(); ++i) {
                const Vector change   = h * UnitVector(6, i);
                const auto   plus     = integrator.Integrate(initial, increment + change);
                const auto   minus    = integrator.Integrate(initial, increment - change);
                const Vector measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
                KRATOS_EXPECT_NEAR(norm_2(column(tangent, i) - measured), 0., 1.e-4 * norm_2(measured));
            }
        }
    }
}

} // namespace Kratos::Testing
