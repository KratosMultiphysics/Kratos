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

#include <cmath>
#include <utility>

namespace Kratos::Testing
{
namespace
{
std::pair<Vector, Vector> NoncoaxialLoading()
{
    return {UblasUtilities::CreateVector({-250., -140., -100., 0., 0., 0.}),
            UblasUtilities::CreateVector({-1.867421582904e-4, -8.998474178886e-5,
                                          9.31262703526182e-5, -3.216701019110e-4, 0., 0.})};
}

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
    const auto [stress, increment] = NoncoaxialLoading();
    const auto expected_rate       = UblasUtilities::CreateVector(
        {15441.575664, -10245.113696, 7853.474411, 17319.196305, -7350.185039, 5786.882025});
    const auto state    = CheckTangent(stress, increment, expected_rate);
    const auto expected = UblasUtilities::CreateVector(
        {-254.4511173875289, -143.3488826124711, -102., -7.828368731541665, 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, 0.012719708931352184, 1.e-10);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, 217.12620527295098, 1.e-7);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotationWork, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto [stress, increment] = NoncoaxialLoading();
    const auto properties          = MakeHostunProperties();
    const auto material            = HardeningSoilMaterial{properties};
    const auto integrator          = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto nu                  = material.PoissonRatio();
    // Independent RK4 integration of the differential compliance in the rotating frame.
    const auto       reference      = UblasUtilities::CreateVector({
        -254.437290136,
        -143.360800129,
        -102.001592170,
        -7.953640320,
        0.,
        0.,
    });
    constexpr double reference_work = 0.0308177752871; // kPa
    for (const unsigned int steps : {8u, 16u, 32u}) {
        auto         state = integrator.Initialize(stress);
        const Vector step  = increment / static_cast<double>(steps);
        double       work  = 0.;
        for (unsigned int i = 0; i < steps; ++i) {
            auto next = integrator.Integrate(state, step);
            // The minor principal direction remains z throughout this rotation about z.
            const auto   eur = material.MeanEur(-state.mStressVector[2], -next.mStressVector[2]);
            const Vector stress_increment = next.mStressVector - state.mStressVector;
            const auto   change           = MathUtils<>::StressVectorToTensor(stress_increment);
            const auto   trace            = change(0, 0) + change(1, 1) + change(2, 2);
            const Matrix elastic     = ((1. + nu) * change - nu * trace * IdentityMatrix(3)) / eur;
            const Vector plastic     = step - MathUtils<>::StrainTensorToVector(elastic);
            const auto   dissipation = inner_prod(next.mStressVector, plastic);
            KRATOS_EXPECT_TRUE(dissipation > 0.);
            work += dissipation;
            state = std::move(next);
        }

        // First-order bounds. At 8 increments these are 0.25% of the
        // limiting shear stress and plastic work, respectively.
        const double tolerance = 0.0025 * 8. / steps;
        KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, reference, -reference[3] * tolerance);
        KRATOS_EXPECT_NEAR(work, reference_work, reference_work * tolerance);
    }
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

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_HeldDilatancy, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // On u = 0.75 sin(phi), s1 = 2.44468078891 s3. Prescribe proportional
    // loading from s3 = 100 to 105 kPa with half the jump in flow (d+ / 2).
    // The difference of the extreme strains fixes s3 independently of d.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 500.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto start =
        UblasUtilities::CreateVector({-244.46807889106276, -172.23403944553138, -100., 0., 0., 0.});
    const auto initial   = integrator.Initialize(start);
    const auto increment = UblasUtilities::CreateVector(
        {-2.46323244299034e-4, -8.47548717239632e-5, 9.36245689461664e-5, 0., 0., 0.});
    auto       tangent = Matrix{};
    const auto end     = integrator.Integrate(initial, increment, &tangent);

    // Differentiate the strain difference and the elastic middle strain.
    // The shear rates are G times the returned to trial stress gap ratios.
    const auto expected = UblasUtilities::CreateMatrix({
        {36528.23060069, 0., -36528.23060069, 0., 0., 0.},
        {10535.62239349, 60964.29713438, -10535.62239349, 0., 0., 0.},
        {14941.92238364, 0., -14941.92238364, 0., 0., 0.},
        {0., 0., 0., 23950.30772556, 0., 0.},
        {0., 0., 0., 0., 23698.69670307, 0.},
        {0., 0., 0., 0., 0., 23823.83789711},
    });
    // Absolute bounds below 1.e-8 of the respective stress and modulus scales.
    const Vector stress = 1.05 * start;
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, stress, 1.e-7);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.011680236048074688, 1.e-10);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, 500.);
    KRATOS_EXPECT_MATRIX_NEAR(tangent, expected, 1.e-5);

    // An equal perturbation of both extreme strains changes only the
    // fraction of mobilized slip for |h| < d+ * delta_gamma / 4 = 8.406e-6.
    const auto direction = UblasUtilities::CreateVector({1., 0., 1., 0., 0., 0.});
    for (const double h : {-8.e-6, 8.e-6}) {
        const auto perturbed = integrator.Integrate(initial, increment + h * direction);
        KRATOS_EXPECT_VECTOR_NEAR(perturbed.mStressVector, stress, 1.e-7);
        KRATOS_EXPECT_NEAR(perturbed.mPlasticShearStrain, end.mPlasticShearStrain, 1.e-10);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexAtSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The stiffness is constant on this ray from the origin. Add slip
    // B(s) at half the jump (d = 0.08500534111) to the elastic strain.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto origin     = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-1.710733107055103e-4, -1.695484834979641e-5, 1.150031735012513e-4, 0.});
    const auto expected = UblasUtilities::CreateVector({-0.01222340394455314, -0.006, -0.005, 0.});
    auto       tangent  = Matrix{};
    const auto end      = integrator.Integrate(origin, increment, &tangent);
    // Check stress to 1.e-9 of the floor and the tangent to 1.e-8 of Eur.
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.00022856270608414119, 1.e-13);
    const auto axial = UblasUtilities::CreateVector({42.727748065, 12.041118299, 17.47784343, 0.});
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 0), axial, 1.e-6);
    const Vector lateral = -axial;
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 2), lateral, 1.e-6);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApproachSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start below u* and reach it after 0.26314 of the imposed increment.
    // The stiffness stays constant, so the strain difference integrates
    // exactly to (1+nu) delta_q / Eur + delta_B even during the approach.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto start      = UblasUtilities::CreateVector({-0.0046, -0.0033, -0.002, 0.});
    const auto initial    = integrator.Initialize(start);
    const auto increment  = UblasUtilities::CreateVector(
        {-1.676075197638037e-4, -3.428380305832997e-5, 1.184689644429581e-4, 0.});
    const auto expected =
        UblasUtilities::CreateVector({-0.0161478939111, -0.0116976635567, -0.0066053179558, 0.});
    auto       tangent = Matrix{};
    const auto end     = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.0003019458693030335, 1.e-13);

    // The normal stress rates include the sensitivity of the approach
    // history. Check against the full increment using the #15130 criterion.
    for (std::size_t i = 0; i < 3; ++i) {
        constexpr double h        = 1.e-8;
        const Vector     change   = h * UnitVector(4, i);
        const auto       plus     = integrator.Integrate(initial, increment + change);
        const auto       minus    = integrator.Integrate(initial, increment - change);
        const Vector     measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
        const double     error    = norm_2(column(tangent, i) - measured);
        KRATOS_EXPECT_NEAR(error, 0., 1.e-4 * norm_2(measured));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_HeldEdgeAndCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe the upper tie s1+a = s2+a = 2.44468078891 (s3+a).
    // For s3 = 100 to 105 kPa add the associated cap strain and the shear
    // strain at half the jump. Split the two faces in shares 0.725 and 0.275.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 4.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto       integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    constexpr double major      = 253.0353882894591;
    const auto       start      = UblasUtilities::CreateVector({-major, -major, -100., 0.});
    const auto       initial    = integrator.Initialize(start);
    const auto       increment  = UblasUtilities::CreateVector(
        {-4.699116149175868e-4, -3.769106491953647e-4, 3.403184839380181e-4, 0.});
    const auto expected = UblasUtilities::CreateVector({-265.258792234, -265.258792234, -105., 0.});
    auto       tangent  = Matrix{};
    const auto end      = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.012361348072658014, 1.e-10);
    KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 300.9553132237863, 1.e-7);

    // On the tie, the sum of the upper strains minus the lower strain
    // is independent of both the dilative part and the face partition.
    const auto rate = UblasUtilities::CreateVector({10451.194369, 10451.194369, 4275.075264, 0.});
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 0), rate, 1.e-5);
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 1), rate, 1.e-5);
    const Vector lateral = -rate;
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 2), lateral, 1.e-5);
    KRATOS_EXPECT_NEAR(tangent(3, 3), 0., 1.e-5);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SwitchAtUnitM, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At m = 1 above the floor, B on the switch is independent of
    // confinement. Prescribe s3 = 100 to 100.1 kPa at fixed stress
    // ratios by adding the cap volume integral to elastic compression.
    constexpr double major = 244.46807889106276;
    const auto start     = UblasUtilities::CreateVector({-major, -0.5 * (major + 100.), -100., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-6.686400365097761e-6, -3.692461964059669e-6, 3.2339790110689464e-6, 0.});
    const auto direction = UblasUtilities::CreateVector({-1., 0., -1., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        const auto   integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto   initial    = integrator.Initialize(scale * start);
        auto         tangent    = Matrix{};
        const auto   end        = integrator.Integrate(initial, increment, &tangent);
        const Vector expected   = 1.001 * scale * start;
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-7 * scale);
        KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, initial.mPlasticShearStrain, 1.e-13);
        KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 272.011558433045 * scale, 1.e-7 * scale);

        // Use the shear-inactive derivative at zero slip. The perturbation
        // reduces mobilization while remaining on the loading cap.
        constexpr double h         = 3.e-10;
        const auto       plus      = integrator.Integrate(initial, increment + h * direction);
        const Vector     measured  = (plus.mStressVector - end.mStressVector) / h;
        const Vector     predicted = prod(tangent, direction);
        KRATOS_EXPECT_NEAR(norm_2(predicted - measured), 0., 1.e-4 * norm_2(measured));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SwitchEndpoint, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Lower endpoint v_s = 0. Increase s3 from 1 to 1.01 kPa at fixed
    // mobilization with s2 = s3 + 0.35 q. Use the one-sided rate for
    // motion into the suppressed region in each pressure unit.
    constexpr double major = 11.011990187306983;
    const auto       start = UblasUtilities::CreateVector({-major, -4.504196565557445, -1., 0.});
    const auto       increment = UblasUtilities::CreateVector(
        {-3.999318284877519e-6, -1.6840642242015019e-6, 2.2288187465227216e-6, 0.});
    const auto direction = UblasUtilities::CreateVector({-1., 0., -1., 0.});
    for (const double scale : {1., 1000., 1.e-3, 1.e-6}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.4);
        properties.SetValue(GEO_COHESION, 4. * scale);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto initial    = integrator.Initialize(scale * start);
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_NEAR(end.mStressVector[2], -1.01 * scale, 1.e-9 * scale);
        constexpr double h         = 1.e-10;
        const auto       plus      = integrator.Integrate(initial, increment + h * direction);
        const Vector     measured  = (plus.mStressVector - end.mStressVector) / h;
        const Vector     predicted = prod(tangent, direction);
        KRATOS_EXPECT_NEAR(norm_2(predicted - measured), 0., 1.e-4 * norm_2(measured));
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
                const double error    = norm_2(column(tangent, i) - measured);
                KRATOS_EXPECT_NEAR(error, 0., 1.e-4 * norm_2(measured));
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ScaledTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Unload s1 by 0.24 kPa. The yz block has diagonals 1+h and shear h, so the
    // minor direction (0,1,-1)/sqrt(2) stays at 1 kPa. In compression-positive
    // coordinates ds3/d(gamma_yz) = -G and d(mean Eur)/ds3 = m*Eur/(2*s3). This gives
    // D(xx,yz)/Eur = 0.24*m/(4*(1+nu)) = 0.0325 in every pressure unit.
    constexpr double h       = 5.e-11;
    const double     eur     = 60000. * std::pow(0.01, 0.65);
    const auto       start   = UblasUtilities::CreateVector({-2.78, -1., -1., 0., 0., 0.});
    const auto       end     = UblasUtilities::CreateVector({-2.54, -1. - h, -1. - h, 0., -h, 0.});
    const double     lateral = -0.24 * 0.2 - 0.8 * h;
    const Vector     increment =
        UblasUtilities::CreateVector({0.24 + 0.4 * h, lateral, lateral, 0., -2.4 * h, 0.}) / eur;

    // Pa, kPa, MPa and GPa. The 1.e-10 kPa gap amplifies roundoff in the
    // minor direction. Check the rate to 1.e-7 of Eur (about 3.e-6 relative).
    for (const double scale : {1000., 1., 1.e-3, 1.e-6}) {
        const auto   properties = MakeHostunProperties(scale);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   initial    = integrator.Initialize(scale * start);
        auto         tangent    = Matrix{};
        const auto   state      = integrator.Integrate(initial, increment, &tangent);
        const Vector actual     = state.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(actual, end, 1.e-12);
        KRATOS_EXPECT_NEAR(tangent(0, 4) / (scale * eur), 0.0325, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_SmallConfinement, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Repeat the unloading of HardeningSoil_ScaledTangent in the xy plane.
    // The relative principal gap is unchanged, but s3 is now 1.e-6 of p_ref.
    constexpr double pressure = 1.e-4;
    constexpr double h        = 5.e-11 * pressure;
    const double     eur      = 60000. * std::pow(pressure / 100., 0.65);
    const double     axial    = 0.24 * pressure;
    const double     lateral  = -0.2 * axial - 0.8 * h;
    const auto scaled = UblasUtilities::CreateVector({lateral, lateral, axial + 0.4 * h, -2.4 * h});
    const Vector increment = scaled / eur;
    for (const double scale : {1000., 1., 1.e-3, 1.e-6}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -0.01 * pressure * scale);
        const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto start      = UblasUtilities::CreateVector({-1., -1., -2.78, 0.});
        const auto initial    = integrator.Initialize((pressure * scale) * start);
        auto       tangent    = Matrix{};
        const auto state      = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_NEAR(state.mStressVector[2] / (pressure * scale), -2.54, 1.e-10);
        KRATOS_EXPECT_NEAR(tangent(2, 3) / (scale * eur), 0.0325, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ErrorControl, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Shear beyond first yield from K0, then turn the strain direction in one
    // large increment. Compare it with 512 equal parts. A tangent request must
    // not change the partition, since the finite element update recomputes the
    // stress alone. Repeating the trial at the stored level must not either.
    using Model              = HardeningSoilMaterial::Model;
    const auto     start     = UblasUtilities::CreateVector({-44., -44., -100., 0., 0., 0.});
    const Vector   shear     = UblasUtilities::CreateVector({0.002, -0.001, -0.006, 0.001, 0.002, 0.});
    const Vector   increment = UblasUtilities::CreateVector({-0.012, 0.002, 0.004, 0.008, -0.006, 0.004});
    constexpr auto parts     = 512;
    for (const auto model : {Model::Standard, Model::SmallStrain}) {
        const bool small      = model == Model::SmallStrain;
        const auto properties = small ? MakeHostunSmallStrainProperties() : MakeHostunProperties();
        const auto controlled = HardeningSoilIntegrator{properties, ThreeDimensional{}, model};
        const auto single     = HardeningSoilIntegrator{properties, ThreeDimensional{}, model, false};
        const auto advance    = [&](auto State, const Vector& rTotal) {
            for (int i = 0; i < parts; ++i) {
                State = single.Integrate(State, rTotal / parts);
            }
            return State;
        };
        const auto   initial   = advance(controlled.Initialize(start), shear);
        const auto   reference = advance(initial, increment);
        const double scale = norm_inf(reference.mStressVector);
        auto         tangent = Matrix{};
        const auto   with    = controlled.Integrate(initial, increment, &tangent);
        const auto   without = controlled.Integrate(initial, increment);
        const auto   coarse  = single.Integrate(initial, increment);
        KRATOS_EXPECT_EQ(norm_inf(with.mStressVector - without.mStressVector), 0.);
        KRATOS_EXPECT_EQ(with.mPlasticShearStrain, without.mPlasticShearStrain);
        KRATOS_EXPECT_EQ(with.mPreconsolidationStress, without.mPreconsolidationStress);
        unsigned int level  = 0;
        const auto   first  = controlled.Integrate(initial, increment, nullptr, &level);
        const auto   stored = level;
        const auto   second = controlled.Integrate(initial, increment, nullptr, &level);
        KRATOS_EXPECT_GT(stored, 0u);
        KRATOS_EXPECT_EQ(level, stored);
        KRATOS_EXPECT_EQ(norm_inf(first.mStressVector - without.mStressVector), 0.);
        KRATOS_EXPECT_EQ(norm_inf(second.mStressVector - without.mStressVector), 0.);

        // A smaller increment keeps the level of an earlier trial in the step.
        const Vector small_increment = 1.e-3 * increment;
        static_cast<void>(controlled.Integrate(initial, small_increment, nullptr, &level));
        KRATOS_EXPECT_EQ(level, stored);
        const double error = norm_inf(with.mStressVector - reference.mStressVector);
        KRATOS_EXPECT_LT(error, 0.01 * scale);
        KRATOS_EXPECT_LT(2. * error, norm_inf(coarse.mStressVector - reference.mStressVector));

        // The tangent differentiates the accepted partition.
        constexpr double h = 1.e-9;
        for (std::size_t i = 0; i < increment.size(); ++i) {
            const Vector change   = h * UnitVector(6, i);
            const auto   plus     = controlled.Integrate(initial, increment + change);
            const auto   minus    = controlled.Integrate(initial, increment - change);
            const Vector measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
            KRATOS_EXPECT_NEAR(norm_2(column(tangent, i) - measured), 0., 1.e-4 * norm_2(measured));
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_TensionCutOff, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Extend a cohesionless sand to zero stress. Without the cutoff no
    // admissible compressive return exists. The cutoff releases the stress,
    // keeps the hardening history and allows recompression.
    const auto start     = UblasUtilities::CreateVector({-44., -44., -100., 0., 0., 0.});
    const auto extension = UblasUtilities::CreateVector({0.004, 0.004, 0.004, 0.001, 0., 0.});
    auto       properties = MakeHostunProperties();
    const auto original   = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        static_cast<void>(original.Integrate(original.Initialize(start), extension)), "subdivision");
    properties.SetValue(GEO_TENSILE_STRENGTH, 0.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto released   = integrator.Integrate(integrator.Initialize(start), extension);
    KRATOS_EXPECT_EQ(norm_inf(released.mStressVector), 0.);
    const auto reloaded = integrator.Integrate(released, UblasUtilities::CreateVector({-0.001, -0.001, -0.001, 0., 0., 0.}));
    KRATOS_EXPECT_LT(reloaded.mStressVector[2], -1.);
    KRATOS_EXPECT_GE(reloaded.mPlasticShearStrain, released.mPlasticShearStrain);

    // Away from the origin the property must not change any result.
    const auto compression = UblasUtilities::CreateVector({0.001, 0.0005, -0.003, 0.001, 0., 0.});
    const auto with        = integrator.Integrate(integrator.Initialize(start), compression);
    const auto without     = original.Integrate(original.Initialize(start), compression);
    KRATOS_EXPECT_EQ(norm_inf(with.mStressVector - without.mStressVector), 0.);

    // With cohesion the minor stress stays at the tensile strength of 2 kPa
    // while the other two remain compressive. Check the rate on that plane.
    properties.SetValue(GEO_COHESION, 20.);
    properties.SetValue(GEO_TENSILE_STRENGTH, 2.);
    const auto cohesive = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto initial  = cohesive.Initialize(UblasUtilities::CreateVector({-20., -25., -30., 0., 0., 0.}));
    const Vector increment = UblasUtilities::CreateVector({0.002, -0.0001, -0.0003, 0., 0., 0.});
    auto       tangent  = Matrix{};
    const auto limited  = cohesive.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_NEAR(limited.mStressVector[0], 2., 1.e-6);
    KRATOS_EXPECT_LT(limited.mStressVector[1], 0.);
    constexpr double h = 1.e-9;
    for (std::size_t i = 0; i < 3; ++i) {
        const Vector change   = h * UnitVector(6, i);
        const auto   plus     = cohesive.Integrate(initial, increment + change);
        const auto   minus    = cohesive.Integrate(initial, increment - change);
        const Vector measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
        KRATOS_EXPECT_NEAR(norm_2(column(tangent, i) - measured), 0., 1.e-3 * norm_2(column(tangent, 1)));
    }
}

} // namespace Kratos::Testing
