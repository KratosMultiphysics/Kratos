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

#include <cmath>

namespace Kratos::Testing
{
KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_IsotropicReload, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Below the stiffness floor, elastic isotropic loading from zero keeps
    // q = 0. On the first simple shear increment, q = 2 G (gamma - B).
    const double factor    = std::pow(0.01 / 100., 0.65);
    const double g         = 60000. * factor / 2.4;
    const double slope     = (1.1 / 20000. - 2. / 60000.) / factor;
    const double shear     = g / (1. + 2. * g * slope);
    const auto   increment = UblasUtilities::CreateVector({-1.e-6, -1.e-6, -1.e-6, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100. * scale);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto initial    = integrator.Initialize(ZeroVector(6));
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, 0.);
        KRATOS_EXPECT_NEAR(tangent(3, 3) / scale, shear, 1.e-10 * shear);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OriginDilation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At s = (3.5,2.25,1) kPa shear dilation nearly cancels the elastic
    // and plastic compression. The strain trace alone underestimates p_c.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
    properties.SetValue(GEO_DILATANCY_ANGLE, 30.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-0.061575767050508795, -0.023244176182940043, 0.08481462271718126, 0.});
    const auto expected = UblasUtilities::CreateVector({-3.5, -2.25, -1., 0.});
    const auto end      = integrator.Integrate(initial, increment);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-9);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.07140119249985658, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 3.899051365874992, 1.e-9);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OriginSecondRoot, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe the activation ratio at b = 0.002 kPa with s2 - b = 0.4 q.
    // With m = 0.95 the equations at fixed ratio can have multiple roots.
    // The prescribed one mobilizes 80% of the dilating slip. Check that an
    // admissible interior solution takes priority over a one-sided return.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.95);
    properties.SetValue(GEO_DILATANCY_ANGLE, 16.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector({
        -0.04277330029700194,
        -0.02406546995903734,
        0.03989804152478331,
        0.,
    });
    const auto end        = integrator.Integrate(initial, increment);
    const auto expected =
        UblasUtilities::CreateVector({-0.004889361577821255, -0.003155744631128502, -0.002, 0.});
    // Bound the absolute stress error by 1.e-8 of the stiffness floor.
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-10);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.001448989907692983, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 0.005046179729306786, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OriginInterior, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At the middle of both the principal interval and the jump, a
    // one-sided solve can miss the sustained activation solution.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.95);
    properties.SetValue(GEO_DILATANCY_ANGLE, 16.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-0.043177954698611166, -0.02428236332585955, 0.040414132180046164, 0.});
    const auto end = integrator.Integrate(initial, increment);
    const auto expected =
        UblasUtilities::CreateVector({-0.004889361577821255, -0.0034446807889106277, -0.002, 0.});
    // As in the off-centre case, allow 1.e-8 of the stiffness floor.
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-10);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.001448989907692983, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 0.005219515738762569, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexRotation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // With no dilation the whole trace-free increment is peak slip at
    // zero stress. Rotation must not select a spurious elastic derivative.
    const auto shear   = UblasUtilities::CreateVector({-0.005, 0.005, 0., 0., 0., 0.});
    const auto rotated = UblasUtilities::CreateVector({-0.0032, 0.005, -0.0018, 0., 0., -0.0048});
    auto       properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto initial    = integrator.Initialize(ZeroVector(6));
    for (const auto& r_increment : {shear, rotated}) {
        auto       tangent = Matrix{};
        const auto end     = integrator.Integrate(initial, r_increment, &tangent);
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, initial.mStressVector, 1.e-12);
        KRATOS_EXPECT_EQ(end.mPlasticShearStrain, 0.);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
        KRATOS_EXPECT_MATRIX_NEAR(tangent, ZeroMatrix(6, 6), 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_StiffHydrostat, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // For m=1 the elastic compliance integrates to pref/Eur times
    // 1 + log(p/p_floor), including the constant part below the floor.
    constexpr double nu         = 0.4999999;
    const double     strain     = (1. - 2. * nu) * (1. + std::log(200. / 0.01)) / 600.;
    auto             properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, nu);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 500.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector({-strain, -strain, -strain, 0.});
    const auto end        = integrator.Integrate(initial, increment);
    const auto expected   = UblasUtilities::CreateVector({-200., -200., -200., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-9 * 200.);
    KRATOS_EXPECT_EQ(end.mPlasticShearStrain, 0.);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_StiffUpperEdge, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // An upper edge at q/b=1.3 with 67/33 slip sharing is below
    // activation. The cap is inactive, so the volume is purely elastic.
    auto properties = MakeHostunProperties();
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999999);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 500.);
    for (const double angle : {0., -15., 20.}) {
        properties.SetValue(GEO_DILATANCY_ANGLE, angle);
        const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto initial    = integrator.Initialize(ZeroVector(4));
        const auto increment  = UblasUtilities::CreateVector(
            {-1.622998092848191e-6, -1.0182471436415157e-6, 2.641244493356322e-6, 0.});
        const auto end      = integrator.Integrate(initial, increment);
        const auto expected = UblasUtilities::CreateVector({-0.00023, -0.00023, -0.0001, 0.});
        // Cancellation in the strain trace is amplified by 1/(1-2 nu).
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-8 * 0.01);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DilatingReload, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe b = 1 kPa, q = 0.9 q_f and s2 = b + q/2. With the cap
    // inactive, the compressive principal stresses coexist with a negative
    // volumetric strain (compression positive in the return equations).
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_HS_EUR_REF, 600000.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 5.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-0.006333246552304923, -3.5419644472413715e-8, 0.006986569175225675, 0.});
    const auto end      = integrator.Integrate(initial, increment);
    const auto expected = UblasUtilities::CreateVector({
        -3.283418833708698,
        -2.141709416854349,
        -1.,
        0.,
    });
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-9);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.013036610321221968, 1.e-11);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedOrigin, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Rotate the x-z axes of (0.005,-0.005,0) using cos = 4/5 and sin = 3/5.
    // The lower edge at failure has s1 = b + q_f and s2 = s3 = b.
    // Zero trace fixes the slip from the elastic and cap volume divided
    // by sin(psi). The major strain then gives b = 0.4103578625 kPa.
    const auto increment = UblasUtilities::CreateVector({0.0032, -0.005, 0.0018, 0., 0., 0.0048});
    const auto expected  = UblasUtilities::CreateVector(
        {-0.410357862521935, -1.451489942347527, -0.410357862521935, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.5);
        properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}, HardeningSoilMaterial::Model::Standard, false};
        const auto   initial    = integrator.Initialize(ZeroVector(6));
        const auto   end        = integrator.Integrate(initial, increment);
        const Vector stress     = end.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-9);
        KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.008397207641538115, 1.e-11);
        KRATOS_EXPECT_NEAR(end.mPreconsolidationStress / scale, 1.075795910188049, 1.e-9);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OriginPeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe b = 0.0001 kPa and s2 - b = 0.3 q_f with the cap active.
    // Add 0.0003 of slip beyond peak to obtain the strain, keeping the
    // shear history at B(q_f, b). Dilation partly offsets cap compression.
    auto properties = MakeHostunProperties();
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.45);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector({
        -0.00027079642841863104,
        -0.00010736112462937971,
        0.0002919079151062886,
        0.,
    });
    const auto expected   = UblasUtilities::CreateVector({
        -0.00035371320374541086,
        -0.00017611396112362327,
        -0.0001,
        0.,
    });
    const auto end        = integrator.Integrate(initial, increment);
    // Allow for the absolute roundoff floor in the pressure residual.
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 5.218594026549347e-5, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 0.0002625579439556116, 1.e-11);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_StiffOrigin, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe s = (2.9,1.95,1) kPa. From the stress-free virgin state,
    // sum the integrated elastic strain, B n and the cap volume times N.
    // Near incompressibility amplifies any residual volumetric strain.
    const auto increment = UblasUtilities::CreateVector(
        {-0.006617772110682292, -0.002592034683581867, 0.005078378763462843, 0., 0., 0.});
    const auto expected = UblasUtilities::CreateVector({-2.9, -1.95, -1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(POISSON_UNLOADING_RELOADING, 0.499);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}, HardeningSoilMaterial::Model::Standard, false};
        const auto   initial    = integrator.Initialize(ZeroVector(6));
        auto         tangent    = Matrix{};
        const auto   end        = integrator.Integrate(initial, increment, &tangent);
        const Vector stress     = end.mStressVector / scale;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-9);
        KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.005131981333731717, 1.e-11);
        KRATOS_EXPECT_NEAR(end.mPreconsolidationStress / scale, 2.289769706245792, 1.e-9);

        // Smooth shear and cap loading. Check every engineering column
        // against the #15130 relative norm criterion using fresh states.
        for (const double h : {1.e-7, 1.e-8}) {
            for (std::size_t i = 0; i < increment.size(); ++i) {
                const Vector change   = h * UnitVector(increment.size(), i);
                const auto   plus     = integrator.Integrate(initial, increment + change);
                const auto   minus    = integrator.Integrate(initial, increment - change);
                const Vector measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
                const double error    = norm_2(column(tangent, i) - measured);
                KRATOS_EXPECT_NEAR(error, 0., 1.e-4 * norm_2(measured));
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_VirginSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // For m close to one the virgin cap compliance dominates the stress
    // residual. Prescribe s3 = 0.005 kPa and d = d+ / 2 on the switch.
    // This large increment is a numerical inversion of the discrete law.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.97);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector({
        -0.09176904707038648,
        -0.05087411758650756,
        0.08770145158637456,
        0.,
    });
    const auto target = UblasUtilities::CreateVector({-0.01222340394, -0.00861170197, -0.005, 0.});
    const auto end    = integrator.Integrate(initial, increment);
    // Absolute error at most 1.e-8 of the stiffness floor.
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, target, 1.e-10);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.004355172580347103, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPreconsolidationStress, 0.01325179961890755, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_StiffReload, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Stress-free with a finite cap. The extreme strain difference is
    // (1+nu) q / E* + B. Hold the stress ratio and half the dilation
    // jump to s3 = 50 kPa. The cap remains inactive throughout.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_HS_EUR_REF, 600000.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 1039.5562971511276);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-0.006068819444767261, -1.2445256577886865e-7, 0.007123434547181121, 0.});
    const auto expected = UblasUtilities::CreateVector({-122.2340394455, -86.1170197228, -50., 0.});
    const auto end      = integrator.Integrate(initial, increment);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.012409385031166014, 1.e-11);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, initial.mPreconsolidationStress);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_TinyPeakEdges, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Prescribe b = 1.e-22 kPa on each peak edge with equal face shares.
    // The cap volume v is proportional to b^(1-m). At zero trace the
    // peak slip is v/sin(psi) up to elastic strains below 1.e-21.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto check_edge = [&](const Vector& rIncrement, double Middle, double Cap) {
        auto             tangent = Matrix{};
        const auto       end     = integrator.Integrate(initial, rIncrement, &tangent);
        constexpr double b       = 1.e-22;
        const Vector     stress  = -end.mStressVector / b;
        const auto expected = UblasUtilities::CreateVector({3.5371320374541084, Middle, 1., 0.});
        // Normalize by b. A zero stress response would pass an absolute
        // check at the scale of the reference pressure.
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-8);
        KRATOS_EXPECT_NEAR(end.mPreconsolidationStress / b, Cap, 1.e-8);
        KRATOS_EXPECT_NEAR(end.mPlasticShearStrain / b, 5.218594026549347, 1.e-8);
        // Differentiating along the ray gives (1-m) D de = s.
        const Vector rate = (-0.1 / b) * prod(tangent, rIncrement);
        KRATOS_EXPECT_VECTOR_NEAR(rate, expected, 1.e-8);
    };
    const double major   = 0.0004411692168790636;
    const double lateral = 0.0002842805171965053;
    const auto   lower   = UblasUtilities::CreateVector({-major, 0.5 * major, 0.5 * major, 0.});
    const auto   upper   = UblasUtilities::CreateVector({-lateral, -lateral, 2. * lateral, 0.});
    check_edge(lower, 1., 3.212436424831043);
    check_edge(upper, 3.5371320374541084, 4.684385317613958);
    // On each edge increase the plastic slip without hardening.
    // Five and ten times the trace-free slip now give net dilation.
    const auto lower_dilating = UblasUtilities::CreateVector(
        {-0.0014435221364550287, 0.0009323938195078015, 0.0009323938195078015, 0.});
    const auto upper_dilating = UblasUtilities::CreateVector(
        {-0.0014552753780559683, -0.0014552753780559683, 0.003894834293220796, 0.});
    check_edge(lower_dilating, 1., 3.212436424831043);
    check_edge(upper_dilating, 3.5371320374541084, 4.684385317613958);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakShearRate, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The lower-edge solution in simple shear has b = 1.06344e-18 kPa.
    // Elastic strain is negligible. The slip column of the linear system
    // must remain resolved in the presence of a large cap compliance.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.85);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
    const auto       integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto       initial    = integrator.Initialize(ZeroVector(4));
    const auto       increment = UblasUtilities::CreateVector({0., 0., 0., -0.0003162277660168379});
    auto             tangent   = Matrix{};
    const auto       end       = integrator.Integrate(initial, increment, &tangent);
    const Vector     rate      = 0.15 * prod(tangent, increment);
    constexpr double b         = 1.0634401245594277e-18;
    KRATOS_EXPECT_NEAR(end.mStressVector[2] / b, -1., 1.e-8);
    // This is a directional check using the smooth rate criterion.
    KRATOS_EXPECT_VECTOR_NEAR(rate, end.mStressVector, 1.e-4 * norm_inf(end.mStressVector));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakFaceLimit, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At b = 1.e-22 kPa elastic principal gaps are below the resolution
    // of the imposed strains. At peak Q/p is independent of s2/b, so
    // check the mean and cap pressures shared by the limiting returns.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.4999);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto initial    = integrator.Initialize(ZeroVector(6));
    const auto check_face = [&](const Vector& rIncrement, double Trace, double Cap) {
        const auto       end   = integrator.Integrate(initial, rIncrement);
        constexpr double b     = 1.e-22;
        const double     trace = -sum(subrange(end.mStressVector, 0, 3));
        KRATOS_EXPECT_NEAR(trace / b, Trace, 1.e-8);
        KRATOS_EXPECT_NEAR(end.mPreconsolidationStress / b, Cap, 1.e-8);
    };
    // All slip on one face at the lower edge, then an interior peak
    // at s2 = (s1 + b)/2 with ten times the trace-free slip.
    const auto edge = UblasUtilities::CreateVector(
        {-0.0008878798478433398, -0.00015157043439264608, 0.0010394502822359858, 0., 0., 0.});
    const auto face = UblasUtilities::CreateVector(
        {-0.007040841785560196, -0.0001547295544665971, 0.009773739900934008, 0., 0., 0.});
    check_face(edge, 5.537132037454109, 2.3495056326715438);
    check_face(face, 6.805698056181164, 2.8877812212351353);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakFaceRate, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At b=1.e-11 kPa and s2=(s1+b)/2 the elastic strain can still
    // resolve the middle stress. Change b at constant p and shear slip.
    // The peak ratio fixes Q/p, hence also the entire cap strain.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-0.0056697509411805305, -0.0013667065107282731, 0.0070364574519088015, 0.});
    auto       tangent = Matrix{};
    const auto end     = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_TRUE(end.mStressVector[0] < end.mStressVector[1] &&
                       end.mStressVector[1] < end.mStressVector[2]);
    constexpr double major = 3.5371320374541084;
    const auto       mode  = UblasUtilities::CreateVector({major, -1. - major, 1., 0.});
    const double     eur   = 60000. * std::pow(0.01 / 100., 0.9);
    const Vector     rate  = (1.2 / eur) * prod(tangent, mode);
    // The isochoric increment on this mode is purely elastic.
    KRATOS_EXPECT_VECTOR_NEAR(rate, mode, 1.e-9 * norm_inf(mode));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakResolution, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At a fixed peak trace T the elastic strain for the entire range
    // from one corner to the other lies below roundoff here. Choose the
    // admissible lower corner b = T/(L + 2) in either pressure unit.
    const auto increment = UblasUtilities::CreateVector(
        {-0.00029796867997578235, -0.00010856135693355885, 0.00040653003690934114, 0., 0., 0.});
    constexpr double major    = 3.5371320374541084;
    constexpr double trace    = 1.e-22 * 1.5 * (major + 1.);
    const auto       expected = UblasUtilities::CreateVector({major, 1., 1., 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        auto properties = MakeHostunProperties(scale);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
        properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   initial    = integrator.Initialize(ZeroVector(6));
        auto         tangent    = Matrix{};
        const auto   end        = integrator.Integrate(initial, increment, &tangent);
        const double b          = scale * trace / (major + 2.);
        const Vector stress     = -end.mStressVector / b;
        KRATOS_EXPECT_VECTOR_NEAR(stress, expected, 1.e-8);
        // The selected edge has the cap rate along the imposed ray.
        const Vector rate = (-0.1 / b) * prod(tangent, increment);
        KRATOS_EXPECT_VECTOR_NEAR(rate, expected, 1.e-8);
    }
}
} // namespace Kratos::Testing
