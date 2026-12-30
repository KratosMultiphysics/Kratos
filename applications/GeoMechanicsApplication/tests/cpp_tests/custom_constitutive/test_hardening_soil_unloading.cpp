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
#include "utilities/math_utils.h"

#include <array>
#include <cmath>

namespace Kratos::Testing
{
KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DeepUnloading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload from the dilatancy switch to b = 0.005 kPa within the old
    // yield surfaces. At m = 1 the integrated compliance includes a
    // logarithmic part and 0.005 kPa below the stiffness floor.
    constexpr double nu     = 0.49;
    constexpr double b      = 0.005;
    constexpr double floor  = 0.01;
    const double compliance = (std::log(100. / floor) + (floor - b) / floor) / (600. * (100. - b));
    const auto   start      = UblasUtilities::CreateVector({
        -244.46807889106276,
        -172.23403944553138,
        -100.,
        0.,
    });
    const auto   target     = UblasUtilities::CreateVector({-1.25 * b, -1.125 * b, -b, 0.});
    Vector       increment  = ZeroVector(4);
    const Vector change     = target - start;
    for (std::size_t i = 0; i < 3; ++i) {
        increment[i] = compliance * ((1. + nu) * change[i] - nu * sum(change));
    }
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, nu);
        const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        // A second, plastic solution reverses the extreme directions.
        // Proportional unloading must follow the elastic branch.
        const auto   half     = integrator.Integrate(initial, 0.5 * increment);
        const auto   split    = integrator.Integrate(half, 0.5 * increment);
        const Vector expected = scale * target;
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-8 * scale);
        KRATOS_EXPECT_VECTOR_NEAR(split.mStressVector, expected, 1.e-8 * scale);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        // On this coaxial path the minor stress row differentiates
        // the compliance integral at its endpoint.
        const double constrained = 600. * floor * (1. - nu) / ((1. + nu) * (1. - 2. * nu));
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, constrained, 1.e-9 * constrained);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At m = 1 above the stiffness floor, B is constant along the
    // activation ray. The unloading endpoint has zero slip. Use its
    // one-sided elastic tangent, also for high unloading stiffness.
    const auto start =
        UblasUtilities::CreateVector({-244.46807889106276, -172.23403944553138, -100., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto check_rate = [&](double Nu, double Eur, double Minor, const Vector& rIncrement) {
            auto properties = MakeHostunProperties(scale);
            properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
            properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
            properties.SetValue(POISSON_UNLOADING_RELOADING, Nu);
            properties.SetValue(GEO_HS_EUR_REF, Eur * scale);
            const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
            const auto   initial    = integrator.Initialize(scale * start);
            auto         tangent    = Matrix{};
            const auto   end        = integrator.Integrate(initial, rIncrement, &tangent);
            const Vector expected   = (Minor / 100. * scale) * start;
            KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-8 * scale);
            KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
            const double modulus     = Eur * Minor / 100.;
            const double constrained = modulus * (1. - Nu) / ((1. + Nu) * (1. - 2. * Nu));
            KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, constrained, 1.e-9 * constrained);
        };
        // Multiply [(1+nu) s0 - nu tr(s0) I] by log(100/b)/Eur.
        check_rate(0.49, 600000., 1.,
                   UblasUtilities::CreateVector({0.0008525198468712166, 2.643890211556192e-5,
                                                 -0.0007996420426400928, 0., 0., 0.}));
        check_rate(0.499, 60000., 80.,
                   UblasUtilities::CreateVector({0.0004039764566970063, 1.2810971739689677e-6,
                                                 -0.00040141426234906836, 0., 0., 0.}));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CompressiveTrial, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A trial at the initial stiffness reverses the principal directions
    // but all three trial pressures remain positive. The exact elastic
    // chord preserves ordering and reduces q/b from 2 to 1.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    properties.SetValue(GEO_DILATANCY_ANGLE, -3.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
    const auto   integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto   start      = UblasUtilities::CreateVector({-30., -20., -10., 0.});
    const auto   target     = UblasUtilities::CreateVector({-10., -6.25, -5., 0.});
    const auto   initial    = integrator.Initialize(start);
    const Vector change     = target - start;
    Vector       increment  = ZeroVector(4);
    const double compliance = std::log(2.) / 3000.;
    for (std::size_t i = 0; i < 3; ++i)
        increment[i] = compliance * (1.49 * change[i] - 0.49 * sum(change));
    const auto end = integrator.Integrate(initial, increment);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, target, 1.e-8);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
    KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload on the activation ray from b = 100 to 1 kPa at m=1 and
    // rotate by 0.17 radians about (2,-3,5). The endpoint is shear
    // neutral. B remains inside the old surface along the chord.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto start =
        UblasUtilities::CreateVector({-244.46807889106276, -172.23403944553138, -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({
        0.008321011537860407,
        1.4224700803012892e-6,
        -0.008314502337306042,
        -2.1578863939039062e-5,
        -1.207950174350062e-5,
        -2.7411863541614652e-5,
    });
    const auto initial   = integrator.Initialize(start);
    auto       tangent   = Matrix{};
    const auto end       = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
    // Differentiate the elastic chord with the final rotated minor
    // projector. The one-sided elastic rate is in kPa per unit strain.
    constexpr double rate = 1228714.1818875074;
    KRATOS_EXPECT_NEAR(tangent(2, 2), rate, 1.e-9 * rate);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NeutralUnloading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Along s1/b = 1.5, B is also constant away from the activation
    // switch at m = 1. Multiply (1.05, 0.75, 0.45) by log(100)/600.
    const auto start     = UblasUtilities::CreateVector({-150., -125., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.00805904782547916, 0.005756462732485115, 0.0034538776394910688, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   initial    = integrator.Initialize(scale * start);
        auto         tangent    = Matrix{};
        const auto   end        = integrator.Integrate(initial, increment, &tangent);
        const Vector expected   = 0.01 * scale * start;
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-9 * scale);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        // Constrained modulus at b = 1 kPa on the zero-slip side.
        constexpr double rate = 600. * 0.8 / (1.2 * 0.6);
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_UnloadToApex, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload the initial stresses proportionally. Integrate 1/Eur over
    // b = 50 to 0 kPa with the last 0.01 kPa at the stiffness floor.
    const auto start     = UblasUtilities::CreateVector({-125., -87.5, -50., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.0069897861161113545, 2.1692973980394378e-5, -0.006946400168150566, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.8);
        properties.SetValue(GEO_DILATANCY_ANGLE, 15.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.499);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        // Preserve both surfaces and follow the incoming elastic ray.
        KRATOS_EXPECT_NEAR(norm_inf(end.mStressVector), 0., 1.e-9 * scale);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
        const double     eur         = 60000. * std::pow(0.01 / 100., 0.8);
        constexpr double nu          = 0.499;
        const double     constrained = eur * (1. - nu) / ((1. + nu) * (1. - 2. * nu));
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, constrained, 1.e-9 * constrained);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DeepNeutral, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload on the ray s1/b = 2.5 to b = 0.015 kPa at m = 1. Near
    // incompressibility, separate rounding of each normal strain can
    // activate shear. Compare the two one-sided limits at this kink.
    const auto start   = UblasUtilities::CreateVector({-250., -175., -100., 0., 0., 0.});
    const auto neutral = UblasUtilities::CreateVector(
        {0.01651317668758181, 5.1361772372529515e-6, -0.016502904333107294, 0., 0., 0.});
    const auto active = UblasUtilities::CreateVector(
        {0.016513176687581812, 5.136177237257789e-6, -0.016502904333107294, 0., 0., 0.});
    constexpr double nu = 0.4999;
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, nu);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   initial    = integrator.Initialize(scale * start);
        const Vector expected   = (0.015 / 100. * scale) * start;
        auto         tangent    = Matrix{};
        const auto   unloaded   = integrator.Integrate(initial, neutral, &tangent);
        KRATOS_EXPECT_VECTOR_NEAR(unloaded.mStressVector, expected, 1.e-9 * scale);
        KRATOS_EXPECT_EQ(unloaded.mPlasticShearStrain, initial.mPlasticShearStrain);
        const double constrained = 600. * 0.015 * (1. - nu) / ((1. + nu) * (1. - 2. * nu));
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, constrained, 1.e-9 * constrained);

        // Solving the scalar logarithmic compliance and shear consistency
        // equations at 70 digits gives slip 4.58e-17 and the rate below.
        // Allow rounding in subtraction of the two shear histories.
        const auto loaded = integrator.Integrate(initial, active, &tangent);
        KRATOS_EXPECT_VECTOR_NEAR(loaded.mStressVector, expected, 1.e-9 * scale);
        KRATOS_EXPECT_TRUE(loaded.mPlasticShearStrain > initial.mPlasticShearStrain);
        KRATOS_EXPECT_NEAR(loaded.mPlasticShearStrain - initial.mPlasticShearStrain, 4.58e-17,
                           1.e-14 * initial.mPlasticShearStrain);
        constexpr double rate = 18.07516597390889;
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ReleaseLimit, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Chord to the origin with m = 1. Rounding each strain separately
    // leaves 1.49e-10 kPa in the volumetric trial stress at b = 0,
    // but less than 1.e-17 in the elastic strain residual.
    const auto start     = UblasUtilities::CreateVector({-1005., -652.5, -300., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.03322603276142553, 8.19899067896621e-6, -0.0332096347800676, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(scale * start);
        const auto end        = integrator.Integrate(initial, increment);
        KRATOS_EXPECT_NEAR(norm_inf(end.mStressVector), 0., 1.e-9 * scale);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ReleaseAtFloor, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // All the way from b0 = 0.005 kPa to the origin, the unloading
    // modulus is fixed at the floor. Retain its elastic derivative.
    const auto start     = UblasUtilities::CreateVector({-0.0125, -0.00875, -0.005, 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {6.46924152149433e-5, 3.4834377423431015e-5, 4.976339631918709e-6, 0., 0., 0.});
    const double rate        = 60000. * std::pow(0.01 / 100., 0.65) / 0.6;
    const auto   hydrostatic = UblasUtilities::CreateVector({1., 1., 1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto properties = MakeHostunProperties(scale);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_NEAR(norm_inf(end.mStressVector), 0., 1.e-12 * scale);
        const Vector measured = prod(tangent, hydrostatic) / scale;
        const Vector expected = rate * hydrostatic;
        KRATOS_EXPECT_VECTOR_NEAR(measured, expected, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakUnloading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Halve all three stresses along the failure ray. The minor
    // stress falls from 0.007 to 0.0035 kPa at constant stiffness.
    // B decreases and no slip is needed, including at peak.
    const auto start     = UblasUtilities::CreateVector({
        -0.02475992426217876,
        -0.01587996213108938,
        -0.007,
        0.,
        0.,
        0.,
    });
    const auto increment = UblasUtilities::CreateVector(
        {6.696139994882536e-5, 3.1609633962523396e-5, -3.742132023778582e-6, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto   properties = MakeHostunProperties(scale);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   initial    = integrator.Initialize(scale * start);
        auto         tangent    = Matrix{};
        const auto   end        = integrator.Integrate(initial, increment, &tangent);
        const Vector expected   = 0.5 * scale * start;
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-12 * scale);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        const auto material = HardeningSoilMaterial{properties};
        const auto elastic  = material.ElasticMatrix(0., ThreeDimensional{});
        KRATOS_EXPECT_MATRIX_NEAR(tangent, elastic, 1.e-9 * material.Eur(0.));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ReleaseDirection, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Weakly deviatoric stresses, released on the incoming ray. The
    // normal strains are small but resolved at nu = 0.4999.
    const auto start     = UblasUtilities::CreateVector({
        -100.01,
        -100.00500000000001,
        -100.,
        0.,
        0.,
        0.,
    });
    const auto increment = UblasUtilities::CreateVector(
        {1.2756604997214625e-6, 9.27782609586626e-7, 5.799047194508007e-7, 0., 0., 0.});
    const double factor = std::pow(1.e-4, 0.65);
    // E_floor/E* follows by integrating the reciprocal stiffness.
    const double ratio = 1.e-4 + (factor - 1.e-4) / 0.35;
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_NEAR(norm_inf(end.mStressVector), 0., 1.e-9 * scale);
        const Vector measured = prod(tangent, increment) / scale;
        const Vector expected = -ratio * start;
        KRATOS_EXPECT_VECTOR_NEAR(measured, expected, 1.e-9 * norm_inf(expected));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesiveRelease, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload proportionally to zero with 1 kPa cohesion. The shifted
    // pressure stays positive, but the final principal frame is free.
    const auto start     = UblasUtilities::CreateVector({-250., -175., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.007276408731781557, 0.003918066240190069, 0.0005597237485985814, 0., 0., 0.});
    const double shift    = 1. / std::tan(MathUtils<>::DegreesToRadians(34.));
    const double ratio    = (0.01 + shift) / (100. + shift);
    const double factor   = (0.01 + (100. + shift) * (std::pow(ratio, 0.65) - ratio) / 0.35) / 100.;
    const Vector expected = -factor * start;
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_COHESION, scale);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_NEAR(norm_inf(end.mStressVector), 0., 1.e-9 * scale);
        const Vector measured = prod(tangent, increment) / scale;
        KRATOS_EXPECT_VECTOR_NEAR(measured, expected, 1.e-9 * norm_inf(expected));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticUnits, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload to (0.00625, 0.005625, 0.005) kPa, rotating the principal
    // frame by 0.17 radians about (2,-3,5). The chord compliance includes
    // the last 0.005 kPa below the stiffness floor. Near incompressibility
    // cancellation in the elastic trial can change the minor direction.
    const auto start =
        UblasUtilities::CreateVector({-244.46807889106276, -172.23403944553138, -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({
        0.0001754056350147981,
        5.5727276130707324e-8,
        -0.00017529411427592894,
        -3.8977355558697083e-10,
        -2.181889814767008e-10,
        -4.951335504994032e-10,
    });
    const auto rate      = [&](double Scale) {
        auto properties = MakeHostunProperties(Scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        properties.SetValue(GEO_HS_EUR_REF, 6000000. * Scale);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(Scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
        tangent /= Scale;
        return tangent;
    };
    const auto kpa = rate(1.);
    const auto pa  = rate(1000.);
    KRATOS_EXPECT_NEAR(norm_frobenius(pa - kpa), 0., 1.e-9 * norm_frobenius(kpa));
}

namespace
{
Matrix CheckElasticRate(const Properties& rProperties,
                        const Vector&     rStart,
                        const Vector&     rIncrement,
                        const Vector&     rExpectedRate,
                        double            Scale)
{
    const auto integrator = HardeningSoilIntegrator{rProperties, ThreeDimensional{}};
    const auto initial    = integrator.Initialize(Scale * rStart);
    auto       tangent    = Matrix{};
    const auto state      = integrator.Integrate(initial, rIncrement, &tangent);
    KRATOS_EXPECT_EQ(state.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(state.mPreconsolidationStress, initial.mPreconsolidationStress);
    tangent /= Scale;
    const double tolerance = 1.e-4 * norm_inf(rExpectedRate);
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 0), rExpectedRate, tolerance);
    return tangent;
}

void CheckElasticUnits(const Vector& rStart, const Vector& rIncrement, const Vector& rRate)
{
    // The initial stresses convert exactly from kPa to Pa. The floor is inactive.
    const auto kpa = CheckElasticRate(MakeHostunProperties(), rStart, rIncrement, rRate, 1.);
    const auto pa = CheckElasticRate(MakeHostunProperties(1000.), rStart, rIncrement, rRate, 1000.);
    KRATOS_EXPECT_NEAR(norm_frobenius(pa - kpa), 0., 1.e-9 * norm_frobenius(kpa));
}

void CheckAxisCycle(const Vector& rStart, const Vector& rIncrement, double Pressure, double Eur)
{
    constexpr auto cycle = std::array<std::size_t, 6>{2, 0, 1, 5, 3, 4};
    Vector         rotated_start(6);
    Vector         rotated_increment(6);
    for (std::size_t i = 0; i < cycle.size(); ++i) {
        rotated_start[i]     = rStart[cycle[i]];
        rotated_increment[i] = rIncrement[cycle[i]];
    }
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), ThreeDimensional{}};
    auto       tangent    = Matrix{};
    auto       rotated    = Matrix{};
    const auto state   = integrator.Integrate(integrator.Initialize(rStart), rIncrement, &tangent);
    const auto initial = integrator.Initialize(rotated_start);
    const auto other   = integrator.Integrate(initial, rotated_increment, &rotated);
    for (std::size_t i = 0; i < cycle.size(); ++i) {
        KRATOS_EXPECT_NEAR(other.mStressVector[i], state.mStressVector[cycle[i]], 1.e-9 * Pressure);
        for (std::size_t j = 0; j < cycle.size(); ++j) {
            KRATOS_EXPECT_NEAR(rotated(i, j), tangent(cycle[i], cycle[j]), 1.e-9 * Eur);
        }
    }
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CyclicPermutation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At constant b = 0.1 kPa, unload the first two directions by
    // b and b/10. A shear bh and equal normal changes bh give the
    // yz block a principal gap 2bh. Relabel the axes exactly.
    constexpr double b       = 0.1;
    constexpr double h       = 5.e-11;
    const double     eur     = 60000. * std::pow(b / 100., 0.65);
    const Vector     start   = -b * UblasUtilities::CreateVector({2.78, 1.1, 1., 0., 0., 0.});
    const auto       factors = UblasUtilities::CreateVector(
        {-1. + 0.2 * 0.1 - 0.4 * h, 0.2 - 0.1 + 0.8 * h, 0.2 * 1.1 + 0.8 * h, 0., 2.4 * h, 0.});
    const Vector increment = -b * factors / eur;
    CheckAxisCycle(start, increment, b, eur);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedPair, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Raise the minor stress from 100 to 120 kPa during unloading.
    // The final principal stresses are 120 times (1.5, 1+h, 1).
    // Major and middle directions are parallel to (1,1,1) and (1,-1,0).
    // A cyclic permutation introduces no rounding in the input components.
    constexpr double b       = 100.;
    constexpr double ratio   = 1.2;
    constexpr double h       = 1.e-10;
    constexpr double major   = (1.5 - 1.) / 3.;
    constexpr double middle  = 0.5 * h;
    constexpr double xx      = (1. + major + middle) * ratio - 2.78;
    constexpr double yy      = (1. + major + middle) * ratio - 1.1;
    constexpr double zz      = (1. + major) * ratio - 1.;
    const double     modulus = 60000. * (ratio - 1.) * 0.35 / std::expm1(0.35 * std::log(ratio));
    const Vector     start   = -b * UblasUtilities::CreateVector({2.78, 1.1, 1., 0., 0., 0.});
    const auto       factors = UblasUtilities::CreateVector(
        {xx - 0.2 * (yy + zz), yy - 0.2 * (xx + zz), zz - 0.2 * (xx + yy),
         2.4 * ratio * (major - middle), 2.4 * ratio * major, 2.4 * ratio * major});
    CheckAxisCycle(start, -b * factors / modulus, b, modulus);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CloseTriple, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start at (2.5, 1.25, 1) kPa. Unload towards 1.2 I with principal
    // differences 2e-10 and 1e-10 kPa in the frame 2/3 ones - I.
    // For the supplied binary strains solve b = min_eig(S0 + E*(b) K de)
    // independently at 68 digits. For unit axial strain use
    // db = E* (v^T K_xx v) / (1 - E*' v^T (K de) v) with minor axis v.
    const auto start     = UblasUtilities::CreateVector({-2.5, -1.25, -1., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.00041633106458225153, -5.3215248886127675e-05, -0.00014712451158731626,
         6.67798922962866e-14, -8.347489039281242e-14, 1.6694956392435547e-14});
    const auto reference =
        UblasUtilities::CreateVector({2896.936074162056, 862.281805948127, 987.779794460192,
                                      -4.46214884196e-8, 5.57768772442e-8, -1.11553609584e-8});
    CheckElasticUnits(start, increment, reference);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_UnloadingGap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The gap of 9.43e-13 kPa exceeds the final tie tolerance but is below
    // one ulp of the initial major stress. Evaluate the same implicit rate
    // as in CloseTriple for the supplied strain, retaining all input digits.
    const auto start     = UblasUtilities::CreateVector({-10240., -5120., -4096., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({
        0.03521927453720732,
        0.00944897007567342,
        0.004294919669309035,
        6.990628264064283e-8,
        -1.3981256527457464e-7,
        6.990628263393184e-8,
    });
    const auto reference =
        UblasUtilities::CreateVector({37766.5494601827, -47342.3402195010, -24628.4257046406,
                                      -0.154038591279, 0.308077182543, -0.154038591264});
    CheckElasticUnits(start, increment, reference);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ObliqueUnloading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Rotate diag(1280, 512, 512) kPa with the quaternion (2,2,3,2) / sqrt(21).
    // The supplied components have a 4.54e-14 kPa minor gap. Retain it
    // in the initial pressure for the 88-digit elastic reference solution.
    // After unloading the minor gap is only 2e-12 kPa at about 0.03125 kPa.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.15);
    const auto start     = UblasUtilities::CreateVector({
        -555.5374149659864,
        -1208.5986394557824,
        -539.8639455782313,
        174.14965986394557,
        139.31972789115645,
        -34.82993197278912,
    });
    const auto increment = UblasUtilities::CreateVector({
        0.0031583240433189774,
        0.015183213529936072,
        0.0028695499272271214,
        -0.006413136292539734,
        -0.0051311535022043496,
        0.0012829034591533028,
    });
    const auto reference =
        UblasUtilities::CreateVector({47165.2207240644, -36822.3243840181, -6430.38740967398,
                                      7914.28287710684, 6332.22162291214, -1583.19742737562});
    CheckElasticRate(properties, start, increment, reference, 1.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_FloorCrossing, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The old major axis becomes the minor one. Move b between f(1 +/- 1e-9)
    // across the floor f = 0.01 kPa. The fraction of this interval above f
    // enters both pressure derivatives. Use the implicit elastic derivative
    // at 88 digits for the actual binary inputs, with a 1e-4 relative limit.
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto start      = UblasUtilities::CreateVector(
        {-0.024999999975000003, -0.012499999987500001, -0.009999999990000001, 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.00010947947172186094, -6.170661156045769e-05, -1.791482272308665e-05, 0.});
    const auto expected = UblasUtilities::CreateVector(
        {-0.010000000010000001, -0.019000000019000002, -0.011000000011000002, 0.});
    const auto initial = integrator.Initialize(start);
    auto       tangent = Matrix{};
    const auto state   = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, expected, 1.e-9 * norm_inf(expected));
    KRATOS_EXPECT_EQ(state.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(state.mPreconsolidationStress, initial.mPreconsolidationStress);
    KRATOS_EXPECT_NEAR(tangent(0, 0), 122.62450831402207, 1.e-4 * 122.62450831402207);
    KRATOS_EXPECT_NEAR(tangent(1, 0), 61.293095101884944, 1.e-4 * 61.293095101884944);
    KRATOS_EXPECT_NEAR(tangent(3, 3), 62.79716079794403, 1.e-4 * 62.79716079794403);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RateInputSize, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto   material  = HardeningSoilMaterial{MakeHostunProperties()};
    const Matrix axes      = IdentityMatrix(3);
    const Vector start     = ZeroVector(4);
    const auto   principal = material.PrincipalStresses(start);
    const auto refine = [&](const Matrix& rOldAxes, const Vector& rIncrement, const Matrix& rAxes) {
        return material.RefineElasticRate(start, rOldAxes, rIncrement, principal, rAxes, 0.);
    };
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(refine(IdentityMatrix(2), start, axes),
                                      "Invalid Hardening Soil elastic rate dimensions");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(refine(axes, ZeroVector(6), axes),
                                      "Invalid Hardening Soil elastic rate dimensions");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(refine(axes, start, IdentityMatrix(4)),
                                      "Invalid Hardening Soil elastic rate dimensions");
    KRATOS_EXPECT_FALSE(refine(axes, start, axes).has_value());
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedGap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Rotate the initial (40,20,16) kPa by cos(theta) = 3/5 and sin(theta) = 4/5.
    // The final minor gap is 5.424e-7 kPa, below sqrt(epsilon) times 40 kPa
    // but above sqrt(epsilon) times the largest rotated component. Check the
    // implicit derivative for the represented inputs at the rotation tolerance.
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), ThreeDimensional{}};
    const auto start      = UblasUtilities::CreateVector({
        -27.2,
        -32.800000000000004,
        -16.,
        -9.600000000000003,
        0.,
        0.,
    });
    const auto increment  = UblasUtilities::CreateVector({
        0.0024255520812503048,
        0.003364292805858398,
        0.0005534000528028073,
        0.0032110753932089527,
        -8.360183933799802e-7,
        4.597798872649602e-6,
    });
    const auto reference =
        UblasUtilities::CreateVector({-367.08495881675594, -123.60448351930472, -994.6281248355799,
                                      836.7242201896895, 2091.8105553826813, -298.8300780882478});
    const auto initial = integrator.Initialize(start);
    auto       tangent = Matrix{};
    const auto state   = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_EQ(state.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(state.mPreconsolidationStress, initial.mPreconsolidationStress);
    KRATOS_EXPECT_VECTOR_NEAR(row(tangent, 1), reference, 1.e-9 * norm_inf(reference));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ReleaseUnits, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Release the principal stresses (100.000001, 100.0000005, 100) kPa
    // rotated by 0.17 rad about (2,-3,5). After removing the hydrostatic
    // part, the two represented minor projectors give a 4.60e-10 relative
    // difference in the incoming derivative, below the unit tolerance.
    const auto initial   = UblasUtilities::CreateVector({
        -100.00000098410096,
        -100.00000050727063,
        -100.00000000862843,
        -6.422515631744788e-8,
        -3.595221290039534e-8,
        -8.158590027436199e-8,
    });
    const auto increment = UblasUtilities::CreateVector({
        0.002783208709188902,
        0.0027832086826465358,
        0.0027832086548900303,
        7.150080471491965e-12,
        4.002500423594969e-12,
        9.082823394270675e-12,
    });
    const auto release   = [&](double Scale) {
        const auto properties = MakeHostunProperties(Scale);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto start      = integrator.Initialize(Scale * initial);
        auto       tangent    = Matrix{};
        const auto state      = integrator.Integrate(start, increment, &tangent);
        KRATOS_EXPECT_EQ(norm_inf(state.mStressVector), 0.);
        KRATOS_EXPECT_EQ(state.mPlasticShearStrain, start.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(state.mPreconsolidationStress, start.mPreconsolidationStress);
        tangent /= Scale;
        return tangent;
    };
    const auto kpa = release(1.);
    const auto pa  = release(1000.);
    KRATOS_EXPECT_NEAR(norm_frobenius(pa - kpa), 0., 1.e-9 * norm_frobenius(kpa));
}

} // namespace Kratos::Testing
