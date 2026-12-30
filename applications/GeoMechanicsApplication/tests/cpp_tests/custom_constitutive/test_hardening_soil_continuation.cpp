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
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "testing/testing.h"
#include "tests/cpp_tests/custom_constitutive/hardening_soil_test_utilities.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.h"

#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

namespace Kratos::Testing
{
namespace
{
// The inverse tests use large unloading stiffnesses to separate the
// cap, shear and elastic scales. Pressure inputs are in kPa before scaling.
Properties MakeSandProperties(double Scale, double Exponent, double Phi = 30., double Eur = 6.e6)
{
    auto result = MakeHostunProperties(Scale);
    result.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, Exponent);
    result.SetValue(GEO_HS_EUR_REF, Eur * Scale);
    result.SetValue(GEO_FRICTION_ANGLE, Phi);
    result.SetValue(K0_NC, 1. - std::sin(MathUtils<>::DegreesToRadians(Phi)));
    return result;
}

auto Integrate(const Properties& rProperties, const Vector& rStart, const Vector& rIncrement, bool ErrorControl = true)
{
    const auto integrator = HardeningSoilIntegrator{
        rProperties, ThreeDimensional{}, HardeningSoilMaterial::Model::Standard, ErrorControl};
    auto       initial    = integrator.Initialize(rStart);
    auto       tangent    = Matrix{};
    auto       result     = integrator.Integrate(initial, rIncrement, &tangent);
    return std::tuple{std::move(initial), std::move(result), std::move(tangent)};
}

// The inverse of one implicit step does not apply to a subdivided increment.
auto IntegrateStep(const Properties& rProperties, const Vector& rStart, const Vector& rIncrement)
{
    return Integrate(rProperties, rStart, rIncrement, false);
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapContinuation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // On b(1+x,1,1), elasticity and shear together are parallel to
    // the symmetric cap flow for x = xf/Rf [1 - (Eur/Ei) /
    // ((1-2 nu)(1/3 + 3/M^2))]. Below the floor this gives a fixed
    // strain direction. Integrate the cap volume from 1e-10 to 1e-3 kPa.
    const auto ray = UblasUtilities::CreateVector({-1.8766765355842893, -1., -1., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.016309854707352234, 0.001128018694279536, 0.001128018694279536, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.95);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(1.e-10 * scale * ray);
        for (const int steps : {1, 2, 4}) {
            auto state   = initial;
            auto tangent = Matrix{};
            for (int i = 0; i < steps; ++i) {
                state = integrator.Integrate(state, increment / steps, &tangent);
            }
            // Every subdivision must give the same stress, shear
            // history and cap to within 1.e-9 of their scales.
            const Vector stress = 1.e-3 * scale * ray;
            KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, stress, 1.e-12 * scale);
            KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, 0.00025716128098327256, 1.e-13);
            const double pressure = state.mPreconsolidationStress / scale;
            KRATOS_EXPECT_NEAR(pressure, 0.0016146040240253468, 1.e-12);
            // Differentiate the analytical elastic plus cap volume
            // along the ray. D times the full strain gives db times ray.
            const Vector measured = prod(tangent, increment) / scale;
            const Vector expected = 0.00941654153907886 * ray;
            KRATOS_EXPECT_VECTOR_NEAR(measured, expected, 1.e-4 * norm_inf(expected));
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_EdgeRelease, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Rotate both principal states about z by cos=0.8, sin=0.6. A lower tie at
    // (3,1,1) * 1.e-5 kPa and full strength releases to (2.92,1.96,1) * 1.e-3 kPa.
    // Invert one coupled shear and cap step with the final flow directions.
    constexpr double shear     = -0.013799904264354788;
    const auto       increment = UblasUtilities::CreateVector(
        {-0.024140169628677301, -0.020115197551573819, 0.025628402544247073, shear, 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.97);
        properties.SetValue(GEO_DILATANCY_ANGLE, 17.);
        const Vector stress =
            scale * UblasUtilities::CreateVector({-2.28e-5, -1.72e-5, -1.e-5, -9.6e-6, 0., 0.});
        const auto [initial, result, tangent] = IntegrateStep(properties, stress, increment);
        const auto target = UblasUtilities::CreateVector({-2.5744, -2.3056, -1., -0.4608, 0., 0.});
        const Vector expected = 1.e-3 * scale * target;
        // Stress and history tolerances are at most 1.e-9 of the final scales.
        KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-12 * scale);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.005885276862569944, 1.e-12);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 0.002899691225827979, 1.e-12);
        // Differentiate the inverse, including spin of the trial axes.
        KRATOS_EXPECT_NEAR(tangent(3, 3), 7.272578113009127 * scale, 1.e-8 * scale);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesiveReload, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // For c cot(phi) = 1 kPa prescribe a minor pressure increase from
    // zero to 0.001 kPa and a rise in q/q_f from 0.5 to 0.7. Integrate
    // the cap volume in shifted pressure and add elastic and shear strains.
    const auto increment = UblasUtilities::CreateVector(
        {-0.0013982335929648773, -0.00019493734803722318, 0.0012544262923107738, 0., 0., 0.});
    const auto start = UblasUtilities::CreateVector({-1., -0.5, 0., 0., 0., 0.});
    const auto end   = UblasUtilities::CreateVector({-1.4024, -0.7017, -0.001, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        properties.SetValue(GEO_COHESION, scale / std::sqrt(3.0));
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        // Allow 1.e-9 of the shifted pressure and hardening scales.
        const Vector stress = result.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(stress, end, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 1.151301803672928, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.004147134422770594, 4.e-12);
        // The xy perturbation rotates the principal stresses with the trial.
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 290.55636098619595, 2.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakContinuation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Continue on the peak face from 1.e-10*(3,1.8,1) to 1.e-3*(3,2,1)
    // kPa. Add 0.0005 slip beyond the change in shear history. The cap
    // grows with the stress trace, while slip reduces the total volume.
    const auto increment = UblasUtilities::CreateVector(
        {-0.0009429931935959993, -0.00030404113333256218, 0.00083844695508001037, 0., 0., 0.});
    const auto start = UblasUtilities::CreateVector({-3., -1.8, -1., 0., 0., 0.});
    const auto end   = UblasUtilities::CreateVector({-3., -2., -1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65);
        properties.SetValue(GEO_DILATANCY_ANGLE, 5.);
        const Vector scaled                   = 1.e-10 * scale * start;
        const auto [initial, result, tangent] = IntegrateStep(properties, scaled, increment);
        // Use the final minor pressure as the stress scale.
        const Vector stress = result.mStressVector / (1.e-3 * scale);
        KRATOS_EXPECT_VECTOR_NEAR(stress, end, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 0.002728165598274553, 1.e-12);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.0004376524828284777, 4.e-13);
        // Elastic shear stiffness times the ratio of returned and trial gaps.
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 0.7825313213425984, 1.e-9);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_UpperEdgeRelease, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The initial upper edge at 96% strength releases into the open
    // sector at 87%. The cap advances while the stress ratio decreases.
    const auto increment = UblasUtilities::CreateVector(
        {-0.053078383064071463, -0.028807478060035051, 0.041224092144103448, 0., 0., 0.});
    const auto start = UblasUtilities::CreateVector({-2.92, -2.92, -1., 0., 0., 0.});
    const auto end   = UblasUtilities::CreateVector({-2.74, -1.87, -1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto   properties               = MakeSandProperties(scale, 0.95);
        const Vector scaled                   = 1.e-10 * scale * start;
        const auto [initial, result, tangent] = IntegrateStep(properties, scaled, increment);
        // Compare to the one-step inverse within 1.e-9 of the final scales.
        const Vector stress = result.mStressVector / (1.e-3 * scale);
        KRATOS_EXPECT_VECTOR_NEAR(stress, end, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 0.0026756378948117735, 1.e-12);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.002778949565685627, 2.e-12);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 0.017922693856189397, 1.e-10);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DilatingCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // On the peak ray (3,2,1), add 0.003 slip to the shear hardening
    // increment. The volume increases by 0.000293458 while the cap
    // pressure increases by 20%. The elastic trial is tensile.
    const auto increment = UblasUtilities::CreateVector(
        {-0.0017606232872615227, -0.00035600664135031028, 0.0024100878984949937, 0., 0., 0.});
    const auto ray = UblasUtilities::CreateVector({-3., -2., -1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.95);
        properties.SetValue(GEO_DILATANCY_ANGLE, 15.);
        const Vector scaled                   = 1.e-6 * scale * ray;
        const auto [initial, result, tangent] = Integrate(properties, scaled, increment);
        // Compare the normalized stresses and history to the inverse.
        const Vector stress = result.mStressVector / (1.2e-6 * scale);
        KRATOS_EXPECT_VECTOR_NEAR(stress, ray, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 3.5675211187868024e-6, 3.e-15);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 8.323589288382719e-6, 8.e-15);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 0.0004271624309052796, 4.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesiveShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start from 1 kPa isotropic compression. Hold the minor stress,
    // set q = 0.98 q_f and place the middle stress at midrange. For
    // c = 1 kPa, phi = 30 degrees this gives q = 1.96 (1 + sqrt(3)).
    const auto increment = UblasUtilities::CreateVector(
        {-0.015541894574223348, -0.0014515166016274587, 0.014664138490022682, 0., 0., 0.});
    const auto   start    = UblasUtilities::CreateVector({-1., -1., -1., 0., 0., 0.});
    const double q        = 1.96 * (1.0 + std::sqrt(3.0));
    const auto   expected = UblasUtilities::CreateVector({-1. - q, -1. - 0.5 * q, -1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65, 30., 6.e5);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
        properties.SetValue(GEO_COHESION, scale);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        // The inverse return fixes stress and both histories in kPa and Pa.
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 5.648932247337014, 5.e-9);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.02601587101142538, 2.e-11);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 95.00844465012733, 9.e-8);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesivePeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // From 1.e-8 kPa isotropic compression, double the minor stress and
    // reach peak with s2 at midrange and 0.001 additional slip. Use the
    // logarithmic cap law in shifted pressure with c = 0.0001 kPa.
    const auto increment = UblasUtilities::CreateVector(
        {-0.013144400992543681, -0.0074566930264745764, 0.012015516436664916, 0., 0., 0.});
    const auto       start    = UblasUtilities::CreateVector({-1., -1., -1., 0., 0., 0.});
    constexpr double major    = -0.00041014484323271508;
    constexpr double middle   = -0.00020508242161635753;
    const auto       expected = UblasUtilities::CreateVector({major, middle, -2.e-8, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1., 38.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
        properties.SetValue(GEO_COHESION, 1.e-4 * scale);
        properties.SetValue(GEO_DILATANCY_ANGLE, 5.);
        const Vector scaled                   = 1.e-8 * scale * start;
        const auto [initial, result, tangent] = Integrate(properties, scaled, increment);
        const Vector stress                   = result.mStressVector / scale;
        // Resolve the recovered stresses within 1.e-9 of the major stress.
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 4.e-13);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 0.0004010555486836201, 4.e-13);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.0022258330761616915, 2.e-12);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 0.01802680647808299, 1.e-10);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesiveEdge, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // With c = 1 kPa and m = 1, start on the lower edge at 25% strength
    // and b = 100 kPa. End at 90%, b = 120 kPa, s2 = b + 0.85 q.
    constexpr double major     = -164.36866416902586;
    const auto       start     = UblasUtilities::CreateVector({major, -100., -100., 0., 0., 0.});
    const auto       increment = UblasUtilities::CreateVector(
        {-0.041376803286430251, -0.0060287265588260018, 0.039831486945209472, 0., 0., 0.});
    const auto expected =
        UblasUtilities::CreateVector({-397.39556768266715, -355.78623253026706, -120., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1., 34.);
        properties.SetValue(GEO_COHESION, scale);
        const auto [initial, result, tangent] = IntegrateStep(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        // An upper tie would erase the xy rate. Check all results to 1.e-9.
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-7);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 445.3026593011597, 4.e-7);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.0670016813159821, 6.e-11);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 588.3701698644597, 5.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SoftCapShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // From 1.e-8 kPa isotropic compression, increase b by 10% and
    // mobilize one quarter of peak. The initial stress gives no spread
    // and the final stress stays below the Rowe activation threshold.
    const auto increment = UblasUtilities::CreateVector(
        {-0.00058000215026881143, -0.00038696101119111505, 0.00019215998954318932, 0., 0., 0.});
    const auto start    = UblasUtilities::CreateVector({-1., -1., -1., 0., 0., 0.});
    const auto expected = UblasUtilities::CreateVector({-1.5, -1.25, -1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.95, 30., 6.e5);
        properties.SetValue(GEO_DILATANCY_ANGLE, 5.);
        const Vector scaled                   = 1.e-8 * scale * start;
        const auto [initial, result, tangent] = Integrate(properties, scaled, increment);
        // Allow 1.e-15 kPa for resolving a 1.e-8 kPa state.
        const Vector stress = result.mStressVector / (1.1e-8 * scale);
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 9.e-8);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 1.5058087394419942e-8, 1.e-15);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 2.3470934765905677e-9, 2.e-16);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 7.122834057908149e-6, 7.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ChangeEdges, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Cross from the upper edge at 70% strength to the lower edge at 79%.
    // The lower pair carries 10% of the available plastic strain difference.
    const auto start     = UblasUtilities::CreateVector({-2.4, -2.4, -1., 0., 0., 0.});
    const auto expected  = UblasUtilities::CreateVector({-3.483, -1.35, -1.35, 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.0014136527445038241, 0.00060097142400156883, 0.00067686248360823524, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65, 30., 6.e5);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        // Use 1.e-9 relative to final state and 1.e-6 for the shear rate.
        const Vector stress = result.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-9);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 2.6223530571154976, 2.e-9);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.006547335779379692, 6.e-12);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 529.3791351620754, 5.e-4);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NeutralCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At m=1 above the stiffness floor, B is constant along a ray.
    // Increase every stress and the cap pressure by 10%. The inverse
    // strain is log(1.1) times the elastic and cap rates at the start.
    constexpr double middle    = -252.99999999999997;
    const auto       start     = UblasUtilities::CreateVector({-280., middle, -100., 0., 0., 0.});
    const auto       increment = UblasUtilities::CreateVector(
        {-0.00080396887560658806, -0.00044144391375376565, 0.0006475034383938836, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto properties                 = MakeSandProperties(scale, 1.);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        const Vector expected                 = 1.1 * start;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-7);
        KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
        const double ratio = result.mPreconsolidationStress / initial.mPreconsolidationStress;
        KRATOS_EXPECT_NEAR(ratio, 1.1, 1.e-9);
        // Differentiate with zero shear slip. The other one-sided
        // derivative is 2605016.85 kPa. Pressure units must not select it.
        constexpr double rate = 1956237.1904256733;
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapRate, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Increase b from 100 to 110 kPa at fixed shifted stress ratios.
    // Check the inactive shear limit as the elastic bulk modulus grows.
    const auto start =
        UblasUtilities::CreateVector({-283.11769145362393, -191.55884572681197, -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.0008165601856342166, -0.0004449970940668776, 0.0006653998474127591, 0., 0., 0.});
    const auto rate = [&](double Scale) -> Matrix {
        auto properties = MakeSandProperties(Scale, 1.);
        properties.SetValue(GEO_COHESION, Scale);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = Integrate(properties, Scale * start, increment);
        KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
        return tangent / Scale;
    };
    const auto       kpa      = rate(1.);
    const auto       pa       = rate(1000.);
    constexpr double expected = 1593601.991823297;
    KRATOS_EXPECT_NEAR(kpa(0, 0), expected, 1.e-9 * expected);
    // The full matrix must agree to the unit conversion tolerance.
    KRATOS_EXPECT_TRUE(norm_frobenius(kpa - pa) <= 1.e-9 * norm_frobenius(kpa));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SoftCapRate, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // From an upper edge at 25% strength to three distinct stresses at
    // 98%. Cap compliance is much larger than compliance along the surface.
    constexpr double major     = -1.6342830093635272e-8;
    const auto       start     = UblasUtilities::CreateVector({major, major, -1.e-8, 0., 0., 0.});
    const auto       increment = UblasUtilities::CreateVector(
        {-0.007196123122902949, -0.00426313261352593, 0.006111060262264517, 0., 0., 0.});
    const auto rate = [&](double Scale) -> Matrix {
        auto properties = MakeSandProperties(Scale, 1., 34.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = IntegrateStep(properties, Scale * start, increment);
        // One part per million for the inverse at very low pressures.
        KRATOS_EXPECT_NEAR(result.mStressVector[0] / Scale, -4.443986632009922e-8, 4.e-14);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 1.4761686628525508e-7, 1.e-13);
        return tangent / Scale;
    };
    const auto kpa = rate(1.);
    const auto pa  = rate(1000.);
    KRATOS_EXPECT_NEAR(kpa(0, 0), 0.7226031758636225, 7.e-7);
    KRATOS_EXPECT_TRUE(norm_frobenius(kpa - pa) <= 1.e-9 * norm_frobenius(kpa));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_MiddleRatio, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start on the hydrostatic axis. Rotate the target frame by 0.2 rad
    // about (2,-3,5). At 98% strength s2 is halfway between the extremes.
    const auto start     = UblasUtilities::CreateVector({-1.e-8, -1.e-8, -1.e-8, 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({
        -0.02535889860291953,
        -0.01667050858290268,
        0.02214286266286904,
        -0.0023889194340185197,
        -0.005965092088499541,
        -0.009037296091594017,
    });
    const auto expected  = UblasUtilities::CreateVector({
        -2.414276002439889e-7,
        -1.5423729562966025e-7,
        -6.153620396510562e-8,
        -1.3830785415973064e-8,
        -8.18662056994464e-9,
        -1.7774883490507854e-8,
    });
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1., 38.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = IntegrateStep(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        // Use one part per million of the very low confinement and rate.
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 5.e-14);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 8.672310321527718e-7, 8.e-13);
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, 0.5580746272915955, 5.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotateToPeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start on the upper pair at 70% of peak. Rotate by 0.2 rad to reach
    // the lower peak edge, with 10% of the available lateral strain split.
    const auto start =
        UblasUtilities::CreateVector({-239.99999999999997, -239.99999999999997, -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({
        -0.05011980278127689,
        0.02131688416342354,
        0.027583306317150218,
        -0.023529159408520253,
        -0.0032094378709298585,
        -0.01618628630962457,
    });
    const auto expected  = UblasUtilities::CreateVector({
        -349.25835629270574,
        -125.1819629052787,
        -121.70703806656105,
        -37.003310268231374,
        -3.8402726583459503,
        -23.87282734103082,
    });
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.3);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        // Use 1.e-9 of the state scales and 1.e-6 for the shear rate.
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 3.e-7);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.12433629719592747, 1.e-10);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 252.70462827184195, 2.e-7);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, 1399.927945203376, 1.e-3);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_UndrainedPeakRate, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The peak edge rotates by 0.001 rad while the cap unloads. Solve
    // (5 b - 700)(1 - 2 nu) = E* trace(de) for the minor stress b in kPa.
    // The trace is only -6.79e-13. Differentiate before rotating back.
    const auto start     = UblasUtilities::CreateVector({-300., -300., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.0008663013866188013, 0.0004126373145773106, 0.00045366407272051575,
         -2.0744859723752247e-6, -5.5664333482167965e-8, -1.3270749742188068e-6});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.95);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = IntegrateStep(properties, scale * start, increment);
        // Require 1.e-9 relative accuracy for both pressure units.
        KRATOS_EXPECT_NEAR(result.mStressVector[0] / scale, -405.837260421341, 4.e-7);
        KRATOS_EXPECT_EQ(result.mPreconsolidationStress, initial.mPreconsolidationStress);
        constexpr double rate = 2.0499354431013402e13;
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_IsochoricSlip, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Solve the trace and the major strain on the lower shear edge
    // with zero dilatancy. The high precision reference uses the exact
    // binary64 normal strains because the bulk modulus is 1.e11 kPa.
    const auto start =
        UblasUtilities::CreateVector({-2.6999999999999997, -2.6999999999999997, -1., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.02579978423967369, 0.006475569818339887, 0.01932421442511297, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = IntegrateStep(properties, scale * start, increment);
        // Require 1.e-9 relative accuracy for both pressure units.
        KRATOS_EXPECT_NEAR(result.mStressVector[0] / scale, -3.124168431730117, 3.e-9);
        KRATOS_EXPECT_EQ(result.mPreconsolidationStress, initial.mPreconsolidationStress);
        constexpr double rate = 1.653829794367779e11;
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NeutralSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload along the jump in dilation. At m=1, B cannot change on
    // this ray. Roundoff in B - gamma must not create a sliding state.
    const auto start =
        UblasUtilities::CreateVector({-244.46807889106276, -172.23403944553138, -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.012477510892757, 3.965835317331716e-6, -0.012469579222122329, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1., 34., 6.e4);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        const Vector expected                 = 0.001 * start;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-10);
        // These binary64 strains select the active, suppressed side.
        // Differentiate the logarithmic elastic and zero-dilation rates.
        constexpr double rate = 58085.65461595899;
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NeutralPeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Double the stress along a peak ray with no additional slip.
    // At m=1 and constant s1/b the shear history remains unchanged.
    const auto start     = UblasUtilities::CreateVector({-300., -270., -100., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.006272981984067505, -0.003971733344608486, 0.004041048062664481, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto properties                 = MakeSandProperties(scale, 1., 30., 6.e4);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        const Vector stress                   = result.mStressVector / scale;
        const Vector expected                 = 2. * start;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 2.e-7);
        KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
        // Resolve the cap-only limit in both units to 1.e-9 relative.
        constexpr double rate = 110997.62562962636;
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, rate, 1.e-9 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_UpperPeakToApex, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Constrained extension on (3b,3b,b). The axial extension to zero is
    // G times the integral of 1/Eur from 0 to b, where G = -0.2 + 4.4 *
    // (1+sin psi)/(1-sin psi). Perturb the last few bits as in a global solve.
    const auto start = UblasUtilities::CreateVector({-0.041625, -0.041625, -0.013875, 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector({0., 0., 0.000650025618203445, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65, 30., 60000.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 15.);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        // The compressive limit d b/d epsilon is Eur(0)/G. Resolve the
        // stress and this one-sided rate to 1.e-9 of their respective scales.
        KRATOS_EXPECT_NEAR(norm_inf(end.mStressVector), 0., 1.e-11 * scale);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
        constexpr double rate = 20.722445420995705;
        KRATOS_EXPECT_NEAR(tangent(2, 2) / scale, rate, 1.e-9 * rate);
        KRATOS_EXPECT_NEAR(tangent(0, 2) / scale, 3. * rate, 3.e-9 * rate);
        // A resolved expansion lies strictly inside the zero-stress cone.
        const auto released = integrator.Integrate(initial, 1.000001 * increment, &tangent);
        KRATOS_EXPECT_EQ(norm_inf(released.mStressVector), 0.);
        KRATOS_EXPECT_EQ(norm_inf(tangent), 0.);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_LowerPeakToApex, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Release (3b,b,b) below the floor with 0.003 slip, split 30:70
    // between the faces. The rate denominator on this edge is
    // 2.6 * (1+sin psi)/(1-sin psi) + 0.4. Check both stress units.
    const auto start     = UblasUtilities::CreateVector({-0.015, -0.005, -0.005, 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.0010255148787262944, 0.0005731036898053593, 0.001328395116866874, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65, 30., 60000.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 15.);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        KRATOS_EXPECT_NEAR(norm_inf(result.mStressVector), 0., 1.e-11 * scale);
        KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(result.mPreconsolidationStress, initial.mPreconsolidationStress);
        // Differentiate the projected flow at b = 0 from the compression side.
        constexpr double rate = 31.2953671757317;
        KRATOS_EXPECT_NEAR(tangent(2, 1) / scale, rate, 1.e-9 * rate);
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, 159.45581425417168, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_FaceToApex, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Release (3b,2b,b) below and across the stiffness floor with
    // 0.003 or 0.005 slip on one face. The derivative on the compressive
    // side maps the unit compliance times the ray to Eur(0) times the ray.
    const auto ray       = UblasUtilities::CreateVector({3., 2., 1., 0., 0., 0.});
    const auto direction = UblasUtilities::CreateVector({2.4, 1.2, 0., 0., 0., 0.});
    const auto below     = UblasUtilities::CreateVector(
        {-0.0010321499982355194, 3.981071705534972e-5, 0.0018882285676537812, 0., 0., 0.});
    const auto across = UblasUtilities::CreateVector(
        {-0.00035960218998944897, 0.0007466750986271246, 0.003147047612756302, 0., 0., 0.});
    const double eur      = 60000. * std::pow(0.01 / 100., 0.65);
    const Vector expected = eur * ray;
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 0.65, 30., 60000.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 15.);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        for (const auto& [b, increment] : {std::pair{0.005, below}, std::pair{0.5, across}}) {
            const auto initial = integrator.Initialize(-b * scale * ray);
            auto       tangent = Matrix{};
            const auto result  = integrator.Integrate(initial, increment, &tangent);
            KRATOS_EXPECT_NEAR(norm_inf(result.mStressVector), 0., 1.e-9 * b * scale);
            KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
            const Vector measured = prod(tangent, direction) / scale;
            KRATOS_EXPECT_VECTOR_NEAR(measured, expected, 1.e-9 * eur);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NearlyHydrostatic, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Invert one combined shear and cap step ending at the prescribed
    // principal stresses. The trial mean is about 3.1e8 kPa. The final
    // gap is small on that scale, but resolved in the imposed strain.
    const auto increment = UblasUtilities::CreateVector(
        {-0.0010335986366181802, -0.0010335894998336284, -0.0010335766818217768, 0., 0., 0.});
    const auto start  = UblasUtilities::CreateVector({-100., -100., -100., 0., 0., 0.});
    const auto target = UblasUtilities::CreateVector({-150.0004, -150.0002, -150., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
        const auto [initial, result, tangent] = Integrate(properties, scale * start, increment);
        const Vector expected                 = scale * target;
        // Resolve each principal gap to 1.e-5 and the analytical
        // derivative of the inverse to the smooth-path tolerance.
        KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-9 * scale);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress / scale, 150.00020000021232, 1.e-9);
        const double slip = result.mPlasticShearStrain - initial.mPlasticShearStrain;
        KRATOS_EXPECT_NEAR(slip, 6.658766987320073e-9, 1.e-13);
        constexpr double rate = 37283.220964092805;
        KRATOS_EXPECT_NEAR(tangent(0, 0) / scale, rate, 1.e-4 * rate);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SmallEdgeGap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A 5.e-10 kPa initial gap lies inside the hydrostatic tolerance.
    // Distribute slip and cap flow in a 3:1 ratio between the two minor faces.
    auto properties = MakeHostunProperties();
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
    const auto start     = UblasUtilities::CreateVector({
        -100.0000000005,
        -100.00000000025,
        -100.,
        0.,
        0.,
        0.,
    });
    const auto increment = UblasUtilities::CreateVector(
        {-0.0010335983743382058, -0.0010335832753268499, -0.0010335795228729053, 0., 0., 0.});
    const auto [initial, result, tangent] = Integrate(properties, start, increment);
    const auto target = UblasUtilities::CreateVector({-150.0004, -150., -150., 0., 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, target, 1.e-9);
    KRATOS_EXPECT_TRUE(result.mPlasticShearStrain > initial.mPlasticShearStrain);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 150.00013333347388, 1.e-9);
    // The derivative on the edge differs from that inside the sector.
    constexpr double rate = 33995.420718394;
    KRATOS_EXPECT_NEAR(tangent(0, 0), rate, 1.e-4 * rate);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexReversal, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Reverse the extreme axes, distributing 0.005 slip in ratio 3:1
    // on the upper edge. The compliance projected onto its normal has
    // negative slope (-1.585886 in units of 1/E*). Positive pressures
    // on this branch lie inside the apex cone. Select the zero-stress
    // limit there, including at contact, instead of a negative stiffness.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_FRICTION_ANGLE, 30.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 15.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
    const auto start     = UblasUtilities::CreateVector({-2.9, -2.5, -1., 0., 0., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {0.004126925610432155, 2.380674760348717e-5, -0.00275079377074877, 0., 0., 0.});
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial    = integrator.Initialize(start);
    const auto expansion  = UblasUtilities::CreateVector({1.e-10, 1.e-10, 1.e-10, 0., 0., 0.});
    auto       tangent    = Matrix{};
    for (const double step : {0., 1.}) {
        const auto end = integrator.Integrate(initial, increment + step * expansion, &tangent);
        KRATOS_EXPECT_EQ(norm_inf(end.mStressVector), 0.);
        KRATOS_EXPECT_EQ(norm_inf(tangent), 0.);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ContractiveCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // A receding shear-only solution competes with the continuation of the
    // virgin compression path. Integrating Eq. 37 fixes every stress on the path.
    for (const auto& [psi, m, nu, k] :
         {std::tuple{-5., 0.9, 0.49, 3. / 7.}, std::tuple{-10., 0.65, 0.49, 3. / 7.},
          std::tuple{-15., 0.9, 0.45, 0.55 / 1.45}}) {
        auto properties = MakeSandProperties(1., m, 30., 60000.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, nu);
        properties.SetValue(GEO_DILATANCY_ANGLE, psi);
        properties.SetValue(K0_NC, k);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   stress  = UblasUtilities::CreateVector({-80., -80. * k, -80. * k, 0., 0., 0.});
        const auto   initial = integrator.Initialize(stress);
        const double power   = 1. - m;
        const double integral = (1. - std::pow(0.8, power)) / power;
        for (const int count : {1, 4, 16, 64}) {
            auto         state   = initial;
            auto         tangent = Matrix{};
            const Vector step    = (-100. * integral / (16000. * count)) * UnitVector(6, 0);
            for (int i = 1; i <= count; ++i) {
                state                  = integrator.Integrate(state, step, &tangent);
                const double remaining = integral * (count - i) / count;
                const double target    = 100. * std::pow(1. - power * remaining, 1. / power);
                // Bound accumulated local return error by 1e-8 of reference stress.
                KRATOS_EXPECT_NEAR(state.mStressVector[0], -target, 1.e-6);
                KRATOS_EXPECT_NEAR(state.mStressVector[1], -k * target, 1.e-6);
            }
            KRATOS_EXPECT_NEAR(tangent(0, 0), 16000., 1.e-3);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ShearRay, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeSandProperties(1., 0.9, 30., 60000.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
    properties.SetValue(GEO_DILATANCY_ANGLE, -5.);
    properties.SetValue(K0_NC, 3. / 7.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 150.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto stress     = UblasUtilities::CreateVector({-280. / 3., -40., -40., 0., 0., 0.});
    const auto initial    = integrator.Initialize(stress);
    // Scale all stresses by t = 1.25. The cap remains inactive. Integrate
    // elastic compliance plus 0.1 B times the averaged shear normal against
    // t^(-0.9) dt. The resulting strain direction stays fixed throughout.
    const double axial   = -0.0006198506527940431;
    const double lateral = 0.0002825934336211538;
    const auto   step    = UblasUtilities::CreateVector({axial, lateral, lateral, 0., 0., 0.});
    auto         tangent = Matrix{};
    const auto   end     = integrator.Integrate(initial, step, &tangent);
    const Vector expected_stress = 1.25 * stress;
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected_stress, 1.e-7);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.012958791549122323, 1.e-11);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, 150.);
    // Directional derivative dt/dF = t^0.9 for F = integral of t^(-0.9).
    const double factor        = std::pow(1.25, 0.9) * (std::pow(1.25, 0.1) - 1.) / 0.1;
    const Vector expected_rate = factor * stress;
    KRATOS_EXPECT_VECTOR_NEAR(prod(tangent, step), expected_rate, 1.e-7);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RisingPressure, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeSandProperties(1., 0.65, 30., 60000.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
    properties.SetValue(GEO_DILATANCY_ANGLE, -5.);
    properties.SetValue(K0_NC, 3. / 7.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 89.39328948073943);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    // Initial mobilization is 0.775 sin(phi). Adding 10 kPa isotropically
    // unloads the shear surface and stays inside the overconsolidated cap.
    const double major    = 40. * 111. / 49.;
    const auto   stress   = UblasUtilities::CreateVector({-major, -40., -40., 0., 0., 0.});
    const auto   initial  = integrator.Initialize(stress);
    const double integral = (std::pow(0.5, 0.35) - std::pow(0.4, 0.35)) / 0.35;
    const double h        = -0.02 * 100. / 60000. * integral;
    const auto   step     = UblasUtilities::CreateVector({h, h, h, 0., 0., 0.});
    const auto   end      = integrator.Integrate(initial, step);
    const auto   target   = UblasUtilities::CreateVector({-major - 10., -50., -50., 0., 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, target, 1.e-7);
    KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DelayedShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeSandProperties(1., 0.9, 30., 60000.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
    properties.SetValue(GEO_DILATANCY_ANGLE, -5.);
    properties.SetValue(K0_NC, 3. / 7.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 150.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto stress     = UblasUtilities::CreateVector({-280. / 3., -40., -40., 0., 0., 0.});
    auto       initial    = integrator.Initialize(stress);
    // Restore the shear history at 1.1 times the initial stress. The
    // elastic part integrates to t = 1.25 but shear only contributes
    // B0 (1.25^0.1 - 1.1^0.1) times the normal on the two lower faces.
    initial.mPlasticShearStrain *= std::pow(1.1, 0.1);
    const double axial    = -0.0005538807508958917;
    const double lateral  = 0.00025489719667398544;
    const auto   step     = UblasUtilities::CreateVector({axial, lateral, lateral, 0., 0., 0.});
    const auto   end      = integrator.Integrate(initial, step);
    const Vector expected = 1.25 * stress;
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.012958791549122326, 1.e-11);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, 150.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NeutralRay, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The elastic path raises b from 40 to 50 kPa and q by 10%. For
    // m = 1 the shifted ray is neutral and q/b decreases on unloading.
    // A second, plastic solution has b = 41.54617 kPa. Roundoff in the
    // initial estimate must not choose between the two solutions.
    const double axial   = -0.0001315870760174098;
    const double lateral = 0.0002311226237551422;
    const auto   step    = UblasUtilities::CreateVector({axial, axial, lateral, 0., 0., 0.});
    // At 384 eps below unity the ray rate is resolved, but the
    // predicted slip is close to 64 eps times the current history.
    const auto   expected = UblasUtilities::CreateVector({-122., -122., -50., 0., 0., 0.});
    const double resolved = 1. - 384. * std::numeric_limits<double>::epsilon();
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1., 30., 60000.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
        properties.SetValue(GEO_DILATANCY_ANGLE, -5.);
        properties.SetValue(K0_NC, 3. / 7.);
        properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 149.355458934883 * scale);
        const double major  = 105.45454545454544;
        const auto   stress = UblasUtilities::CreateVector({-major, -major, -40., 0., 0., 0.});
        for (const double exponent : {1., std::nextafter(1., 0.), resolved}) {
            properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, exponent);
            const auto [initial, end, tangent] = Integrate(properties, scale * stress, step);
            const Vector stress_in_kpa         = end.mStressVector / scale;
            if (exponent == resolved) {
                // Bisect B(s(lambda)) - B0 - lambda with the elastic
                // compliance inverted after subtracting upper-edge slip.
                KRATOS_EXPECT_NEAR(stress_in_kpa[0], -109.6800247031217, 1.e-7);
                KRATOS_EXPECT_NEAR(stress_in_kpa[2], -41.54617393068585, 1.e-7);
                const double slip = end.mPlasticShearStrain - initial.mPlasticShearStrain;
                KRATOS_EXPECT_NEAR(slip, 0.00027396434098401546, 1.e-11);
            } else {
                KRATOS_EXPECT_VECTOR_NEAR(stress_in_kpa, expected, 1.e-7);
                KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
                // For logarithmic compliance db/dF = b, with F = log(b/b0).
                const Vector rate        = (5. * std::log(1.25)) * (expected - stress);
                const Vector rate_in_kpa = prod(tangent, step) / scale;
                KRATOS_EXPECT_VECTOR_NEAR(rate_in_kpa, rate, 1.e-7);
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_WeakShearGradient, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Synthetic high-friction material with Eur*dB/dq = 0.39057.
    // A slip of twice the history tolerance alone is insufficient
    // to start the iteration on the active branch.
    const double exponent = 1. - 65. * std::numeric_limits<double>::epsilon();
    const auto   start =
        UblasUtilities::CreateVector({-451.0584096769475, -245.52920483847376, -40., 0., 0., 0.});
    const auto step = UblasUtilities::CreateVector(
        {-0.0017337981907700525, -3.39188416904792e-05, 0.0016659605073890942, 0., 0., 0.});
    // Invert elastic compliance at fixed slip and bisect the
    // consistency equation, as in HardeningSoil_NeutralRay.
    const auto expected = UblasUtilities::CreateVector(
        {-485.4704330037224, -263.69679567330064, -41.53044012598954, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, exponent, 80., 40200.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.49);
        properties.SetValue(GEO_HS_FAILURE_RATIO, 0.99);
        properties.SetValue(GEO_DILATANCY_ANGLE, -5.);
        properties.SetValue(K0_NC, 0.6);
        properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 881.4857598611122 * scale);
        const auto [initial, end, tangent] = Integrate(properties, scale * start, step);
        const Vector stress_in_kpa         = end.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(stress_in_kpa, expected, 1.e-7);
        const double slip = end.mPlasticShearStrain - initial.mPlasticShearStrain;
        KRATOS_EXPECT_NEAR(slip, 0.0004097382242943475, 1.e-11);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_LowFrictionRay, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Synthetic low friction and near incompressibility. When m = 1,
    // B is constant on the ray although q loses digits in s1 - s3.
    // An elastic increment of 10 kPa in b and 0.1 q in the principal
    // range is admissible and must give the same branch in Pa and kPa.
    const auto start =
        UblasUtilities::CreateVector({-40.54472924016394, -40.272364620081966, -40., 0., 0., 0.});
    const auto step = UblasUtilities::CreateVector(
        {-1.5938926922215898e-6, -7.458377179996835e-8, 1.444725148621653e-6, 0., 0., 0.});
    const auto expected =
        UblasUtilities::CreateVector({-50.59920216418033, -50.29960108209016, -50., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeSandProperties(scale, 1., 0.5, 60000.);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
        properties.SetValue(GEO_DILATANCY_ANGLE, -5.);
        properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 60.827834429202284 * scale);
        const auto [initial, end, tangent] = Integrate(properties, scale * start, step);
        const Vector stress_in_kpa         = end.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(stress_in_kpa, expected, 1.e-7);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, initial.mPlasticShearStrain);
    }
}
} // namespace Kratos::Testing
