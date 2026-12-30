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
#include "hardening_soil_test_utilities.h"
#include "testing/testing.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.h"

#include <cmath>
#include <limits>

namespace Kratos::Testing
{
namespace
{
Vector IsotropicStress(double Pressure)
{
    return UblasUtilities::CreateVector({-Pressure, -Pressure, -Pressure, 0.});
}

Properties MakeTexasProperties()
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_HS_E50_REF, 18000.);
    properties.SetValue(GEO_HS_EOED_REF, 22000.);
    properties.SetValue(GEO_HS_EUR_REF, 90000.);
    properties.SetValue(GEO_FRICTION_ANGLE, 36.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 6.);
    properties.SetValue(GEO_COHESION, 0.01);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.5);
    properties.SetValue(K0_NC, 0.41);
    properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -0.05);
    return properties;
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_IsotropicLoading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    const auto origin     = integrator.Initialize(ZeroVector(4));
    // Isotropic elasticity integrates to (1-2 nu) int dp/Eur per direction.
    // The first 0.01 kPa uses constant stiffness. The cap has no such floor.
    const double elastic =
        0.6 * (0.01 / std::pow(1.e-4, 0.65) + 100. * (1. - std::pow(1.e-4, 0.35)) / 0.35) / 60000.;
    const double plastic = 100. / (3. * 0.35 * 30019.67280572308);
    const auto   loaded  = integrator.Integrate(origin, IsotropicStress(elastic + plastic));
    KRATOS_EXPECT_VECTOR_NEAR(loaded.mStressVector, IsotropicStress(100.), 1.e-7);
    KRATOS_EXPECT_NEAR(loaded.mPreconsolidationStress, 100., 1.e-7);
    KRATOS_EXPECT_NEAR(loaded.mPlasticShearStrain, 0., 1.e-12);

    // Unload to the cohesionless apex, followed by elastic recompression.
    const auto unloaded = integrator.Integrate(loaded, IsotropicStress(-elastic));
    KRATOS_EXPECT_VECTOR_NEAR(unloaded.mStressVector, IsotropicStress(0.), 1.e-7);
    const auto reloaded = integrator.Integrate(unloaded, IsotropicStress(elastic));
    KRATOS_EXPECT_VECTOR_NEAR(reloaded.mStressVector, loaded.mStressVector, 1.e-7);
    KRATOS_EXPECT_NEAR(reloaded.mPreconsolidationStress, 100., 1.e-7);
    const auto virgin = integrator.Integrate(reloaded, IsotropicStress(1.e-4));
    KRATOS_EXPECT_TRUE(virgin.mPreconsolidationStress > 100.);
    KRATOS_EXPECT_NEAR(virgin.mPreconsolidationStress, -virgin.mStressVector[0], 1.e-7);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OedometerModulus, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Invert Eq. 37 on the shifted ray. Prescribe only axial strain, starting at
    // two different horizontal pressures. The computed lateral stresses are free.
    for (const double cohesion : {0., 10.}) {
        for (const double m : {0.65, 1.0}) {
            auto properties = MakeHostunProperties();
            properties.SetValue(GEO_COHESION, cohesion);
            properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, m);
            const auto   integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
            const double k0         = properties[K0_NC];
            const double shift      = cohesion / std::tan(MathUtils<>::DegreesToRadians(34.));
            const double ratio      = (100. * k0 + shift) / (100. + shift);
            for (const double start : {0.25, 0.75}) {
                const double horizontal = start * 100. * k0;
                const double vertical   = (horizontal + shift) / ratio - shift;
                const double z          = (vertical + shift) / (100. + shift);
                const double power      = 1. - m;
                const double integral = m == 1. ? -std::log(z) : (1. - std::pow(z, power)) / power;
                const double axial    = (100. + shift) * integral / 16000.;
                const auto   initial  = integrator.Initialize(
                    UblasUtilities::CreateVector({-vertical, -horizontal, -horizontal, 0.}));
                for (const int steps : {1, 16}) {
                    auto       state   = initial;
                    auto       tangent = Matrix{};
                    const auto step    = UblasUtilities::CreateVector({-axial / steps, 0., 0., 0.});
                    for (int i = 0; i < steps; ++i) {
                        state = integrator.Integrate(state, step, &tangent);
                    }
                    // This path has a constant flow direction, so the integrated
                    // compliance is exact, to the local nonlinear solver tolerance.
                    KRATOS_EXPECT_NEAR(state.mStressVector[0], -100., 1.e-6);
                    KRATOS_EXPECT_NEAR(state.mStressVector[1] / state.mStressVector[0], k0, 1.e-8);
                    KRATOS_EXPECT_NEAR(state.mStressVector[2], state.mStressVector[1], 1.e-8);
                    KRATOS_EXPECT_NEAR(tangent(0, 0), 16000., 1.e-3);
                }
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_OE9LeavesPeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Karlsruhe OE9 after unloading to the origin. The old cap stays inactive.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_HS_E50_REF, 20972.496);
    properties.SetValue(GEO_HS_EOED_REF, 21656.676);
    properties.SetValue(GEO_HS_EUR_REF, 107278.656);
    properties.SetValue(GEO_FRICTION_ANGLE, 37.423);
    properties.SetValue(GEO_DILATANCY_ANGLE, 7.594);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.677);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.094);
    properties.SetValue(GEO_HS_FAILURE_RATIO, 0.952);
    properties.SetValue(K0_NC, 0.408);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 302.49);
    const auto   integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const double peak       = 0.111 + HardeningSoilMaterial{properties}.FailureDeviator(0.111);
    const auto   stress     = UblasUtilities::CreateVector({-0.111, -peak, -0.111, 0.0});
    const auto   start      = integrator.Initialize(stress);
    const auto   increment  = UblasUtilities::CreateVector({0., -1.e-5, 0., 0.});
    auto         tangent    = Matrix{};
    const auto   state      = integrator.Integrate(start, increment, &tangent);

    // Independent scalar solve for the mobilized stress ratio x = q/r.
    // Eliminate slip between axial and radial strains and solve for r at each x.
    // At peak, extra slip would be negative. The solution is 0.000109 kPa inside.
    constexpr double radial = -0.113312413332286;
    const auto expected = UblasUtilities::CreateVector({radial, -0.464253475940641, radial, 0.});
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, 0.035188579867017, 1.e-10);
    KRATOS_EXPECT_EQ(state.mPreconsolidationStress, 302.49);
    // Differentiate the same two compatibility equations. Allow 1e-7 relative
    // error in the moduli for the stress residual at this very low confinement.
    KRATOS_EXPECT_NEAR(tangent(1, 1), 943.240902911164, 1.e-4);
    KRATOS_EXPECT_NEAR(tangent(0, 1), 232.873955968569, 2.5e-5);

    // The same scalar compatibility solve with lateral expansion. Elastic
    // confinement is unchanged but the plastic correction increases it.
    const auto       triaxial         = UblasUtilities::CreateVector({9.4e-7, -1.e-5, 9.4e-7, 0.});
    const auto       corrected        = integrator.Integrate(start, triaxial, &tangent);
    constexpr double corrected_radial = -0.112976803162316;
    const auto       stresses =
        UblasUtilities::CreateVector({corrected_radial, -0.462895645148720, corrected_radial, 0.});
    KRATOS_EXPECT_VECTOR_NEAR(corrected.mStressVector, stresses, 1.e-8);
    KRATOS_EXPECT_NEAR(corrected.mPlasticShearStrain, 0.0351913271620453, 1.e-10);
    KRATOS_EXPECT_NEAR(tangent(1, 1), 941.34060274765, 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_TriaxialExtension, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The two largest stresses coincide. The exact proportional 1.5 scaling
    // integrates the elastic, shear and cap compliances with fixed normals.
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    const auto stress     = UblasUtilities::CreateVector({-250., -250., -100., 0.});
    const auto increment  = UblasUtilities::CreateVector(
        {-0.003544618071531742, -0.003544618071531742, 0.002427993972355812, 0.});
    const auto   state    = integrator.Integrate(integrator.Initialize(stress), increment);
    const Vector expected = 1.5 * stress;
    KRATOS_EXPECT_VECTOR_NEAR(state.mStressVector, expected, 1.e-7);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress, 400.9971904156551, 1.e-7);
    KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, 0.014557910795880218, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticRotation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    const auto stress     = UblasUtilities::CreateVector({-250., -140., -100., 0.});
    const auto initial    = integrator.Initialize(stress);
    const auto increment  = UblasUtilities::CreateVector({0.000792, -0.000792, 0., -0.002112});
    const auto rotated    = integrator.Integrate(initial, increment);
    // Rotation with cosine 0.8 and sine 0.6. The eigenvalues are unchanged.
    const auto expected = UblasUtilities::CreateVector({-210.4, -179.6, -100., -52.8});
    KRATOS_EXPECT_VECTOR_NEAR(rotated.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_NEAR(rotated.mPreconsolidationStress, initial.mPreconsolidationStress, 1.e-8);
    KRATOS_EXPECT_NEAR(rotated.mPlasticShearStrain, initial.mPlasticShearStrain, 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedUnloading, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}, HardeningSoilMaterial::Model::Standard, false};
    const auto initial =
        integrator.Initialize(UblasUtilities::CreateVector({-200., -100., -100., 0., 0., 0.}));

    // Prescribe principal compressions (47, 35, 30) with major direction (4, 0, 1).
    // The one-step mean compliance is log(100/30) / (60000 * (100-30)/100).
    const double compliance     = std::log(10. / 3.) / 42000.;
    const auto   strain_factors = UblasUtilities::CreateVector({127.2, 20.4, 25.2, 0., 0., -9.6});
    const Vector increment      = compliance * strain_factors;
    const auto   result         = integrator.Integrate(initial, increment);
    const auto   expected       = UblasUtilities::CreateVector({-46., -35., -31., 0., 0., -4.});
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(result.mPreconsolidationStress, initial.mPreconsolidationStress);

    // On a proportional strain ramp, integrate the differential compliance with
    // rotating principal axes (see the HS formulation). At 32 steps the error
    // in the xx component should be less than 1.e-5 of the reference pressure.
    auto          state = initial;
    constexpr int steps = 32;
    for (int i = 0; i < steps; ++i) {
        state = integrator.Integrate(state, increment / steps);
    }
    KRATOS_EXPECT_NEAR(state.mStressVector[0], -45.471950012, 1.e-3);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexAndRetry, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto shear      = UblasUtilities::CreateVector({0., 0., 0., -1.e-4});
    const auto apex       = integrator.Integrate(initial, shear);
    KRATOS_EXPECT_VECTOR_NEAR(apex.mStressVector, IsotropicStress(0.), 1.e-10);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        static_cast<void>(integrator.Integrate(initial, IsotropicStress(-1.e-4))), "subdivision");
    KRATOS_EXPECT_VECTOR_NEAR(initial.mStressVector, IsotropicStress(0.), 1.e-14);
    KRATOS_EXPECT_EQ(initial.mPreconsolidationStress, 100.);
    const auto reloaded = integrator.Integrate(initial, IsotropicStress(0.00168484354453281));
    KRATOS_EXPECT_VECTOR_NEAR(reloaded.mStressVector, IsotropicStress(25.), 1.e-7);

    // With positive dilation a pure shear increment builds confinement.
    // Solve d(x) Eur_ref B(x)/s3 = (1-2 nu)(x+3) below the floor for x=q/s3.
    properties.SetValue(GEO_DILATANCY_ANGLE, 6.);
    const auto dilating = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto confined = dilating.Integrate(dilating.Initialize(ZeroVector(4)), shear);
    const auto expected = UblasUtilities::CreateVector(
        {-0.00074003160546, -0.00074003160546, -0.00034046543449, -0.00039956617097});
    KRATOS_EXPECT_VECTOR_NEAR(confined.mStressVector, expected, 1.e-9);
    KRATOS_EXPECT_NEAR(confined.mPlasticShearStrain, 9.39321432785e-5, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexBelowSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Along s = t (0.01175,0.006,0.005) kPa, 0 < t <= 1, confinement
    // stays below the stiffness floor and u = 27/67 < 0.75 sin(phi).
    // The imposed strain is S_el s + B (1,0,-1)/2 in compression.
    const auto increment = UblasUtilities::CreateVector(
        {-1.6038763258031068e-4, -1.7583066699446124e-5, 8.740131797883616e-5, 0.});
    const auto expected = UblasUtilities::CreateVector({-0.01175, -0.006, -0.005, 0.});
    for (const double angle : {-10., 20., -30.}) {
        auto properties = MakeHostunProperties();
        properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
        properties.SetValue(GEO_DILATANCY_ANGLE, angle);
        const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto initial    = integrator.Initialize(ZeroVector(4));
        auto       tangent    = Matrix{};
        const auto end        = integrator.Integrate(initial, increment, &tangent);
        // Resolve 1.e-9 of the stiffness floor. Homogeneity gives D de = ds.
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-11);
        KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 1.9404448253442468e-4, 1.e-13);
        KRATOS_EXPECT_EQ(end.mPreconsolidationStress, 100.);
        const Vector directional = prod(tangent, increment);
        KRATOS_EXPECT_VECTOR_NEAR(directional, expected, 1.e-11);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexNearSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The distance to the activation threshold is smaller than the
    // residual tolerance in stress. Roundoff in the sub-threshold
    // candidate must not force a jump to a contractive departure.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    properties.SetValue(GEO_DILATANCY_ANGLE, -30.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-1.0639322709566453e-4, -2.0570281834938262e-5, 6.5252663425788e-5, 0.});
    const auto stress = UblasUtilities::CreateVector({-0.00733404237, -0.00516702118, -0.003, 0.});
    const auto end    = integrator.Integrate(initial, increment);
    // As in ApexBelowSwitch, bound the stress error by 1.e-9 of the floor.
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, stress, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 0.00013713762364811913, 1.e-13);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ApexAboveSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // For s = t (0.0145,0.006,0.005) kPa, u = 19/39 is above the switch.
    // The Rowe value d = 0.25155835826 gives expansion from the start.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 100.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(ZeroVector(4));
    const auto increment  = UblasUtilities::CreateVector(
        {-2.732064618561758e-4, -1.3933750969372403e-5, 3.144163483649196e-4, 0.});
    const auto expected = UblasUtilities::CreateVector({-0.0145, -0.006, -0.005, 0.});
    const auto end      = integrator.Integrate(initial, increment);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, expected, 1.e-11);
    KRATOS_EXPECT_NEAR(end.mPlasticShearStrain, 5.11982447815931e-4, 1.e-13);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, 100.);

    // Pure shear also admits a provisional zero-stress return with d = 0.
    // Positive peak dilation rules out staying there. The scalar equation
    // of ApexAndRetry gives x = 1.780109538619 and positive confinement.
    const auto shear    = UblasUtilities::CreateVector({0., 0., 0., -1.e-4});
    const auto confined = integrator.Integrate(initial, shear);
    const auto stress   = UblasUtilities::CreateVector(
        {-1.99597870166e-3, -1.99597870166e-3, -1.05604278462e-3, -9.39935917043e-4});
    KRATOS_EXPECT_VECTOR_NEAR(confined.mStressVector, stress, 1.e-11);
    KRATOS_EXPECT_NEAR(confined.mPlasticShearStrain, 8.674173805601084e-5, 1.e-13);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedCycle, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Rotate the proportional principal path (250,140,100) to (375,210,150) kPa
    // in all three directions. Repeat the identical strain path using Pa.
    for (const double scale : {1., 1000.}) {
        const auto   properties = MakeHostunProperties(scale);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto   stress_kpa = UblasUtilities::CreateVector({
            -120.444444444444,
            -235.111111111111,
            -134.444444444444,
            -9.777777777778,
            37.777777777778,
            24.444444444444,
        });
        const Vector stress     = scale * stress_kpa;
        const auto   increment  = UblasUtilities::CreateVector({
            0.000253863177827536,
            -0.003937117480750755,
            -0.0003418698606415845,
            0.00008567377398247,
            0.00229725837989401,
            0.00391595521834227,
        });
        const auto   peak       = integrator.Integrate(integrator.Initialize(stress), increment);
        const Vector expected   = 1.5 * stress;
        KRATOS_EXPECT_VECTOR_NEAR(peak.mStressVector, expected, 1.e-7 * scale);
        KRATOS_EXPECT_NEAR(peak.mPreconsolidationStress, 319.3032430484573 * scale, 1.e-7 * scale);
        KRATOS_EXPECT_NEAR(peak.mPlasticShearStrain, 0.01455791079588, 1.e-10);
        const auto recovery = UblasUtilities::CreateVector(
            {0.000337867751379518, 0.00133694946892583, 0.000459848658754358, 0.000170386029348984,
             -0.000658309658848345, -0.000425965073372458});
        const auto unloaded = integrator.Integrate(peak, recovery);
        KRATOS_EXPECT_VECTOR_NEAR(unloaded.mStressVector, stress, 1.e-7 * scale);
        KRATOS_EXPECT_NEAR(unloaded.mPlasticShearStrain, peak.mPlasticShearStrain, 1.e-12);
        const double peak_cap = peak.mPreconsolidationStress;
        KRATOS_EXPECT_NEAR(unloaded.mPreconsolidationStress, peak_cap, 1.e-8 * scale);
        const auto reloaded = integrator.Integrate(unloaded, -recovery);
        KRATOS_EXPECT_VECTOR_NEAR(reloaded.mStressVector, expected, 1.e-7 * scale);
        const auto continued = integrator.Integrate(reloaded, 0.1 * increment);
        KRATOS_EXPECT_TRUE(continued.mPlasticShearStrain > peak.mPlasticShearStrain);
        KRATOS_EXPECT_TRUE(continued.mPreconsolidationStress > peak.mPreconsolidationStress);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticTies, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), ThreeDimensional{}};
    const auto initial =
        integrator.Initialize(UblasUtilities::CreateVector({-250., -250., -100., 0., 0., 0.}));
    const auto unload  = UblasUtilities::CreateVector({1.e-4, 1.e-4, 0., 0., 0., 0.});
    const auto split   = UblasUtilities::CreateVector({1., -1., 0., 0., 0., 0.});
    auto       tangent = Matrix{};
    const auto state   = integrator.Integrate(initial, unload, &tangent);
    KRATOS_EXPECT_EQ(state.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(state.mPreconsolidationStress, initial.mPreconsolidationStress);
    // The repeated largest eigenvalues can separate elastically on unloading.
    const double h     = 1.e-7;
    const auto   plus  = integrator.Integrate(initial, unload + h * split);
    const auto   minus = integrator.Integrate(initial, unload - h * split);
    const Vector rate  = (plus.mStressVector - minus.mStressVector) / (2. * h);
    KRATOS_EXPECT_VECTOR_NEAR(prod(tangent, split), rate, 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticNearTies, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), ThreeDimensional{}};
    const auto initial =
        integrator.Initialize(UblasUtilities::CreateVector({-.15, -.09, -.05, 0., 0., 0.}));
    const auto expected = UblasUtilities::CreateVector({-.127, -.05200001, -.052, 0., 0., 0.});
    // Integrate the elastic compliance from 0.05 to 0.052 kPa. Both yield
    // functions decrease and the small eigenvalue gap must leave G unchanged.
    const double power_difference = std::pow(.052, 0.35) - std::pow(.05, 0.35);
    const double modulus   = 60000. * 0.002 * 0.35 / (std::pow(100., 0.65) * power_difference);
    const Vector change    = expected - initial.mStressVector;
    Vector       increment = 1.2 * change / modulus;
    for (std::size_t i = 0; i < 3; ++i)
        increment[i] -= 0.2 * sum(change) / modulus;
    auto       tangent = Matrix{};
    const auto result  = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-9);
    KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_EQ(result.mPreconsolidationStress, initial.mPreconsolidationStress);
    KRATOS_EXPECT_NEAR(tangent(4, 4), modulus / 2.4, 1.e-7);

    // A shear perturbation smaller than the principal gap (in stress
    // units) also checks that the returned stress preserves this gap.
    const double h     = 1.e-11;
    const auto   shear = UblasUtilities::CreateVector({0., 0., 0., 0., h, 0.});
    const auto   plus  = integrator.Integrate(initial, increment + shear);
    const auto   minus = integrator.Integrate(initial, increment - shear);
    const double rate  = (plus.mStressVector[4] - minus.mStressVector[4]) / (2. * h);
    KRATOS_EXPECT_NEAR(rate, modulus / 2.4, 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_MinorStressGap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The lateral gap is below 1e-11 times the reference pressure but well
    // resolved at this confinement. Only the major stress changes.
    const double gap        = 8.e-10;
    const double modulus    = 60000. * std::pow(.05 / 100., .65);
    const auto   integrator = HardeningSoilIntegrator{MakeHostunProperties(), ThreeDimensional{}};
    const auto   initial =
        integrator.Initialize(UblasUtilities::CreateVector({-.139, -.05 - gap, -.05, 0., 0., 0.}));
    const auto   direction = UblasUtilities::CreateVector({1., -.2, -.2, 0., 0., 0.});
    const Vector increment = (.012 / modulus) * direction;
    auto         tangent   = Matrix{};
    const auto   result    = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_NEAR(result.mStressVector[2], -.05, 2.e-12);

    // Keep the perturbation below the gap to avoid reversing the ordering.
    const double h     = 0.04 * gap / modulus;
    const auto   step  = UblasUtilities::CreateVector({0., h, 0., 0., 0., 0.});
    const auto   plus  = integrator.Integrate(initial, increment + step);
    const auto   minus = integrator.Integrate(initial, increment - step);
    const Vector rate  = (plus.mStressVector - minus.mStressVector) / (2. * h);
    KRATOS_EXPECT_VECTOR_NEAR(column(tangent, 1), rate, 1.e-4 * norm_inf(rate));
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesiveReturn, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto stress     = UblasUtilities::CreateVector({-.1, -.1, -.1, 0., 0., 0.});
    const auto initial    = integrator.Initialize(stress);
    // Invert the elastic, hardening and cap compliance at constant minor
    // stress. The elastic predictor is tensile, the coupled solution is not.
    const auto increment = UblasUtilities::CreateVector(
        {-.015332551385622695, -.003211724390554702, .014101112389418326, 0., 0., 0.});
    auto       tangent  = Matrix{};
    const auto result   = integrator.Integrate(initial, increment, &tangent);
    const auto expected = UblasUtilities::CreateVector({-30.1, -15.1, -.1, 0., 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, .01788877278667353, 1.e-10);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 34.288025302936745, 1.e-8);
    KRATOS_EXPECT_NEAR(tangent(0, 2), 14434.3096943291, 1.e-3);
    KRATOS_EXPECT_NEAR(tangent(2, 0), 5306.8851140184, 1.e-3);
    const auto tension = UblasUtilities::CreateVector({1.e-4, 1.e-4, 1.e-4, 0., 0., 0.});
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(integrator.Integrate(initial, tension)),
                                      "No admissible compressive");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_InvalidHistory, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        static_cast<void>(integrator.Initialize(IsotropicStress(-1.e-8))), "effective stress");
    const auto outside = UblasUtilities::CreateVector({-400., -100., -100., 0.});
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(integrator.Initialize(outside)),
                                      "effective stress");
    auto         state     = integrator.Initialize(IsotropicStress(100.));
    const Vector increment = ZeroVector(4);
    const auto   check     = [&] {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(integrator.Integrate(state, increment)),
                                          "Invalid Hardening Soil state");
    };
    state.mPlasticShearStrain = -0.01;
    check();
    state.mPlasticShearStrain     = 0.;
    state.mPreconsolidationStress = std::numeric_limits<double>::quiet_NaN();
    check();
    state.mPreconsolidationStress = 100.;
    state.mStressVector[1]        = std::numeric_limits<double>::infinity();
    check();
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapTriggersShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Compression of the intermediate axis with limited lateral expansion.
    // The elastic trial unloads shear, but a cap-only return violates shear yield.
    const auto integrator = HardeningSoilIntegrator{MakeTexasProperties(), ThreeDimensional{}};
    const auto initial =
        integrator.Initialize(UblasUtilities::CreateVector({-100., -45., -40., 0., 0., 0.}));
    const auto increment = UblasUtilities::CreateVector({0., -1.e-8, 1.36e-9, 0., 0., 0.});
    auto       tangent   = Matrix{};
    const auto result    = integrator.Integrate(initial, increment, &tangent);

    // Solve the four surface combinations independently. Only simultaneous
    // activation has nonnegative multipliers and satisfies both inequalities.
    const auto expected = UblasUtilities::CreateVector({
        -99.99992921329133,
        -45.000443636338,
        -39.99996491881006,
        0.,
        0.,
        0.,
    });
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.008896369790806, 1.e-12);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 63.42770788690764, 1.e-8);
    // Differentiate that active pair. A spurious elastic return gives a
    // symmetric tangent at vanishing increment size.
    KRATOS_EXPECT_NEAR(tangent(0, 2), 28508.67831084, 1.e-3);
    KRATOS_EXPECT_NEAR(tangent(2, 0), 13274.54583907, 1.e-3);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_LowStressPeakCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Synthetic high unloading stiffness. Prescribe s3 = 0.3, s2 = 0.31 kPa
    // and s1 at peak. Add 0.0001 slip beyond peak to the hardening increment.
    // The strain is the sum of integrated elastic, shear and cap compliances.
    auto properties = MakeTexasProperties();
    properties.SetValue(GEO_HS_EUR_REF, 300000.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 0.2);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}, HardeningSoilMaterial::Model::Standard, false};
    const auto stress     = UblasUtilities::CreateVector({-0.13, -0.075, -0.075, 0.});
    const auto initial    = integrator.Initialize(stress);
    const auto increment  = UblasUtilities::CreateVector({
        -0.0045549612249076,
        -0.0001415489629863,
        0.0052733369952889,
        0.,
    });
    auto       tangent    = Matrix{};
    const auto result     = integrator.Integrate(initial, increment, &tangent);
    const auto expected   = UblasUtilities::CreateVector({-1.194804209005858, -0.31, -0.3, 0.});
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-9);
    KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.00965634698185, 1.e-12);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 0.6601482301499, 1.e-9);
    // Off-diagonal rates from the inverse compliance on this branch (kPa).
    KRATOS_EXPECT_NEAR(tangent(0, 2), 4970.009262, 1.e-4);
    KRATOS_EXPECT_NEAR(tangent(2, 0), 1591.527274, 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_PeakEdgeSplit, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start on both surfaces with repeated minor stresses. A cap-only
    // correction would overshoot failure although the elastic trial is inside.
    const auto   properties = MakeTexasProperties();
    const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const double peak       = 10.0 + HardeningSoilMaterial{properties}.FailureDeviator(10.0);
    const auto   stress     = UblasUtilities::CreateVector({-peak, -10., -10., 0., 0., 0.});
    const auto   start      = integrator.Initialize(stress);
    const auto   increment  = UblasUtilities::CreateVector({-1.e-4, -3.e-5, 0., 0., 0., 0.});
    auto         tangent    = Matrix{};
    const auto   result     = integrator.Integrate(start, increment, &tangent);
    // The tied return would need a negative face multiplier. An independent
    // active-set solve gives distinct stresses and no extra slip at failure.
    const auto expected = UblasUtilities::CreateVector(
        {-40.38748487088028, -10.53801718843229, -10.49286925400434, 0., 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.053177272275393, 1.e-10);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 21.67225573680754, 1.e-8);
    // The shear stiffness in the formerly tied plane is now nonzero.
    KRATOS_EXPECT_NEAR(tangent(0, 2), 15261.89307077, 1.e-3);
    KRATOS_EXPECT_NEAR(tangent(2, 0), 5072.66094315, 1.e-3);
    KRATOS_EXPECT_NEAR(tangent(4, 4), 752.46557380, 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapReloadAtPeak, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The initial state lies on both the cap and the peak at 0.1 kPa
    // confinement. Invert the two flow rules for a final confinement of
    // 0.4 kPa with 99% of the failure deviator, shared by both minor faces.
    const auto increment = UblasUtilities::CreateVector(
        {-.00447539423043466, .00142465614822401, .00142465614822401, 0., 0., 0.});
    for (const double scale : {1., 1000.}) {
        const auto   properties = MakeHostunProperties(scale);
        const auto   integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const Vector stress =
            scale * UblasUtilities::CreateVector({-.3537132037454108, -.1, -.1, 0., 0., 0.});
        auto         tangent = Matrix{};
        const auto   initial = integrator.Initialize(stress);
        const auto   result  = integrator.Integrate(initial, increment, &tangent);
        const Vector expected =
            scale * UblasUtilities::CreateVector({-1.404704286831827, -.4, -.4, 0., 0., 0.});
        KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-9 * scale);
        KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, .01713776356659441, 1.e-10);
        KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 1.09725904626278 * scale, 1.e-9 * scale);
        KRATOS_EXPECT_NEAR(tangent(0, 2), 945.43100960337 * scale, 1.e-5 * scale);
        KRATOS_EXPECT_NEAR(tangent(2, 0), 276.54584012722 * scale, 1.e-5 * scale);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapReleasesShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Start on the upper edge at full strength and 12 kPa confinement.
    // Invert the cap-only flow at 12.012 kPa with q = 0.9997 q_f.
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    const auto initial    = integrator.Initialize(
        UblasUtilities::CreateVector({-80.06011375637594, -80.06011375637594, -12., 0., 0., 0.}));
    const auto increment = UblasUtilities::CreateVector(
        {-1.6984901102298193e-6, -1.6984901102298193e-6, 1.2344073844007725e-6, 0., 0., 0.});
    auto       tangent = Matrix{};
    const auto result  = integrator.Integrate(initial, increment, &tangent);
    const auto expected =
        UblasUtilities::CreateVector({-80.08213217302314, -80.08213217302314, -12.012, 0., 0., 0.});
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_EQ(result.mPlasticShearStrain, initial.mPlasticShearStrain);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 112.47546155449, 1.e-8);
    KRATOS_EXPECT_NEAR(tangent(0, 2), 11385.379296275, 1.e-4);
    KRATOS_EXPECT_NEAR(tangent(2, 0), 11381.5751791095, 1.e-4);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_LowConfinement, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Amrane (2025), Table 1. Inverse integration from s=(0.14,0.09,0.04)
    // to (0.18,0.105,0.055) kPa, rotated by 0.027 rad. The elastic trial
    // is tensile. The return crosses the stiffness floor and activates both surfaces.
    const auto integrator = HardeningSoilIntegrator{MakeTexasProperties(), PlaneStrain{}};
    const auto stress     = UblasUtilities::CreateVector({-.14, -.09, -.04, 0.});
    const auto initial    = integrator.Initialize(stress);
    const auto increment  = UblasUtilities::CreateVector(
        {-6.38644731221e-5, -1.03564956587e-5, 3.24778726774e-5, -4.31040903174e-6});
    const auto expected =
        UblasUtilities::CreateVector({-0.17994533828, -0.10505466172, -0.055, -0.00202401599});
    const auto result = integrator.Integrate(initial, increment);
    KRATOS_EXPECT_VECTOR_NEAR(result.mStressVector, expected, 1.e-8);
    KRATOS_EXPECT_NEAR(result.mPlasticShearStrain, 0.00057740998314, 1.e-10);
    KRATOS_EXPECT_NEAR(result.mPreconsolidationStress, 0.11820075615484, 1.e-8);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ContractiveShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_DILATANCY_ANGLE, -10.);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(IsotropicStress(100.));
    const auto increment  = UblasUtilities::CreateVector({-0.007, 0.0035, 0.0035, 0.});
    const auto loaded     = integrator.Integrate(initial, increment);
    // This compression path must remain on the regular branch even though
    // a contractive apex cone admits a second, zero-stress solution.
    KRATOS_EXPECT_TRUE(loaded.mStressVector[1] < 0.);
    KRATOS_EXPECT_TRUE(loaded.mPlasticShearStrain > 0.);

    auto state = initial;
    for (int i = 0; i < 256; ++i)
        state = integrator.Integrate(state, increment / 256.);
    // Independent zero-volume path at the discontinuous activation. The
    // step-refined stress ratio integration gives 84.46 kPa and 0.452.
    KRATOS_EXPECT_NEAR(state.mStressVector[1] - state.mStressVector[0], 84.46, 0.4);
    KRATOS_EXPECT_NEAR(1. + state.mStressVector[1] / 100., 0.452, 0.002);

    properties.SetValue(GEO_DILATANCY_ANGLE, -4.);
    const auto mild   = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto before = mild.Integrate(initial, (0.00621962 / 0.007) * increment);
    const auto after  = mild.Integrate(initial, (0.00621963 / 0.007) * increment);
    // A 1e-8 strain change cannot mobilize contraction for an entire 0.6% step.
    KRATOS_EXPECT_VECTOR_NEAR(before.mStressVector, after.mStressVector, 0.01);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NearLogVirginCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto origin     = integrator.Initialize(ZeroVector(4));
    const auto state      = integrator.Integrate(origin, IsotropicStress(1.e-4));
    // Invert the integrated cap law. Elastic changes at this pressure are
    // below roundoff in the prescribed volume strain.
    const double modulus  = HardeningSoilMaterial{properties}.ReferenceCapModulus();
    const double pressure = 100. * std::pow(0.1 * 3.e-4 * modulus / 100., 10.);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress / pressure, 1., 1.e-7);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_IsotropicTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    auto       initial    = integrator.Initialize(IsotropicStress(100.));
    const auto loading    = IsotropicStress(1.e-4);
    for (const double shear_history : {0., 0.1}) {
        initial.mPlasticShearStrain = shear_history;
        auto       tangent          = Matrix{};
        const auto state            = integrator.Integrate(initial, loading, &tangent);
        KRATOS_EXPECT_NEAR(state.mPlasticShearStrain, shear_history, 1.e-12);
        // Linearize along the eigendirection (1,0,-1) of simple shear. The cap
        // contributes a rank-one correction. Virgin shear contributes a second.
        const double modulus = shear_history == 0. ? 11453.169735 : 22083.61044;
        KRATOS_EXPECT_NEAR(tangent(3, 3), modulus, 1.e-3);
        const double h        = 1.e-8;
        const Vector shear    = h * UnitVector(4, 3);
        const auto   plus     = integrator.Integrate(initial, loading + shear);
        const auto   minus    = integrator.Integrate(initial, loading - shear);
        const double measured = (plus.mStressVector[3] - minus.mStressVector[3]) / (2. * h);
        KRATOS_EXPECT_NEAR(tangent(3, 3), measured, 1.e-4 * modulus);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_IsochoricCutOff, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 450.);
    // At peak, suppressed flow is exactly (1/2, 0, -1/2). The strain
    // increment is pure slip, so neither stress nor void ratio changes.
    const auto stress = UblasUtilities::CreateVector({-353.7132037454109, -150., -100., 0.});
    const auto slip   = UblasUtilities::CreateVector({-0.0005, 0., 0.0005, 0.});
    for (const double critical : {0.65, 0.9}) {
        properties.SetValue(GEO_HS_INITIAL_VOID_RATIO, critical);
        properties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, critical);
        const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
        const auto initial    = integrator.Initialize(stress);
        const auto first      = integrator.Integrate(initial, slip);
        const auto second     = integrator.Integrate(first, slip);
        const auto full       = integrator.Integrate(initial, 2. * slip);
        KRATOS_EXPECT_EQ(first.mVoidRatio, critical);
        KRATOS_EXPECT_EQ(second.mVoidRatio, critical);
        KRATOS_EXPECT_EQ(full.mVoidRatio, critical);
        // Use 1e-9 of the minor confinement for the stress comparison.
        KRATOS_EXPECT_VECTOR_NEAR(full.mStressVector, stress, 1.e-7);
        KRATOS_EXPECT_VECTOR_NEAR(second.mStressVector, full.mStressVector, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CutOffEndpoint, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 450.);
    properties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.8);
    properties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 0.8001);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto stress     = UblasUtilities::CreateVector({-353.7132037454109, -150., -100., 0.});
    const auto initial    = integrator.Initialize(stress);
    // End exactly at the cutoff by pure peak slip with trace d times the slip.
    const double dilation  = std::sin(MathUtils<>::DegreesToRadians(10.));
    const double volume    = -std::log1p((0.8 - 0.8001) / 1.8001);
    const double axial     = -0.5 * volume * (1. - dilation) / dilation;
    const auto   increment = UblasUtilities::CreateVector({axial, 0., volume - axial, 0.});
    const auto   at_limit  = integrator.Integrate(initial, increment);
    KRATOS_EXPECT_EQ(at_limit.mVoidRatio, 0.8001);
    const auto slip     = UblasUtilities::CreateVector({-0.0005, 0., 0.0005, 0.});
    const auto sheared  = integrator.Integrate(at_limit, slip);
    const auto reversed = integrator.Integrate(at_limit, slip + IsotropicStress(1.e-5));
    // An isochoric continuation stays at peak with no dilation. Compression
    // reopens the flow and increases confinement above the elastic increment.
    KRATOS_EXPECT_EQ(sheared.mVoidRatio, 0.8001);
    KRATOS_EXPECT_VECTOR_NEAR(sheared.mStressVector, stress, 1.e-7);
    KRATOS_EXPECT_TRUE(reversed.mVoidRatio < 0.8001);
    KRATOS_EXPECT_TRUE(reversed.mStressVector[2] < -101.);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RotatedCutOff, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 450.);
    properties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.8);
    properties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 0.8);
    const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
    // Rotate the trace-free peak flow about z. A one-ulp perturbation of
    // the rounded extension must not select the opposite side of the jump.
    const double angle  = MathUtils<>::DegreesToRadians(15.);
    const double c      = std::cos(angle);
    const double s      = std::sin(angle);
    const double gap    = 353.7132037454109 - 150.;
    const auto   stress = UblasUtilities::CreateVector(
        {-150. - gap * c * c, -150. - gap * s * s, -100., -gap * s * c, 0., 0.});
    const auto   state = integrator.Initialize(stress);
    const double h     = 0.0005;
    const double shear = -2. * h * c * s;
    for (const double extension : {std::nextafter(h, 0.), h, std::nextafter(h, 1.)}) {
        const auto increment =
            UblasUtilities::CreateVector({-h * c * c, -h * s * s, extension, shear, 0., 0.});
        const auto end = integrator.Integrate(state, increment);
        KRATOS_EXPECT_EQ(end.mVoidRatio, 0.8);
        KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, stress, 1.e-7);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DilatancyCutOff, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 450.);
    const double dilation  = std::sin(MathUtils<>::DegreesToRadians(10.));
    const double extension = 0.001 * dilation + 3.e-5;
    // Start on the peak envelope. The dilating increment crosses e_cv exactly
    // halfway, then reverses into compression across the same boundary.
    const auto stress    = UblasUtilities::CreateVector({-353.7132037454109, -150., -100., 0.});
    const auto increment = UblasUtilities::CreateVector(
        {-0.0005 * (1. - dilation) + 1.e-5, 1.e-5, 0.0005 * (1. + dilation) + 1.e-5, 0.});
    const auto   unlimited = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto   free      = unlimited.Integrate(unlimited.Initialize(stress), increment);
    const double critical  = 1.8 * std::exp(extension / 2.) - 1.;
    properties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.8);
    properties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, critical);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(stress);
    auto       tangent    = Matrix{};
    const auto end        = integrator.Integrate(initial, increment, &tangent);
    const auto crossing   = integrator.Integrate(initial, 0.5 * increment);
    const auto split      = integrator.Integrate(crossing, 0.5 * increment);
    KRATOS_EXPECT_NEAR(crossing.mVoidRatio, critical, 1.e-14);
    KRATOS_EXPECT_NEAR(end.mVoidRatio, 1.8 * std::exp(extension) - 1., 1.e-14);
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, split.mStressVector, 1.e-7);
    KRATOS_EXPECT_TRUE(end.mStressVector[2] > free.mStressVector[2]);
    const auto reversal       = IsotropicStress(extension / 3.);
    const auto reversed       = integrator.Integrate(end, reversal);
    const auto middle         = integrator.Integrate(end, 0.5 * reversal);
    const auto reversed_split = integrator.Integrate(middle, 0.5 * reversal);
    KRATOS_EXPECT_NEAR(reversed.mVoidRatio, 0.8, 1.e-14);
    KRATOS_EXPECT_VECTOR_NEAR(reversed.mStressVector, reversed_split.mStressVector, 1.e-7);

    // Recompress with continued shear. The second half must dilate again.
    // With dilation still suppressed the axial stress differs by 9 kPa.
    auto shearing = reversal;
    shearing[0] -= 0.001;
    shearing[2] += 0.001;
    const auto reopened = integrator.Integrate(end, shearing);
    auto       restored = integrator.Integrate(end, 0.5 * shearing);
    KRATOS_EXPECT_NEAR(restored.mVoidRatio, critical, 1.e-14);
    restored.mVoidRatio = 0.; // Transfer to the law without a cutoff.
    const auto active   = unlimited.Integrate(restored, 0.5 * shearing);
    KRATOS_EXPECT_TRUE(reopened.mPlasticShearStrain > restored.mPlasticShearStrain);
    KRATOS_EXPECT_VECTOR_NEAR(reopened.mStressVector, active.mStressVector, 1.e-7);
    KRATOS_EXPECT_NEAR(reopened.mPlasticShearStrain, active.mPlasticShearStrain, 1.e-10);

    // The fraction itself varies with the imposed strain. Differentiate the
    // entire two-step map, restarting at exactly the same committed state.
    for (std::size_t i = 0; i < 4; ++i) {
        const double h        = 1.e-8;
        const Vector change   = h * UnitVector(4, i);
        const auto   plus     = integrator.Integrate(initial, increment + change);
        const auto   minus    = integrator.Integrate(initial, increment - change);
        const Vector measured = (plus.mStressVector - minus.mStressVector) / (2. * h);
        KRATOS_EXPECT_NEAR(norm_2(column(tangent, i) - measured), 0., 1.e-4 * norm_2(measured));
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_VirginTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    auto       tangent    = Matrix{};
    const auto origin     = integrator.Initialize(ZeroVector(4));
    const auto state      = integrator.Integrate(origin, IsotropicStress(1.e-4), &tangent);
    KRATOS_EXPECT_TRUE(state.mPreconsolidationStress > 0.);
    // A roundoff split of the trial hydrostatic spectrum must not select a
    // plastic edge and remove shear stiffness.
    KRATOS_EXPECT_TRUE(tangent(3, 3) > 0.);
    KRATOS_EXPECT_NEAR(tangent(0, 0), tangent(2, 2), 1.e-8);
    KRATOS_EXPECT_NEAR(tangent(0, 0) - tangent(0, 1), 2. * tangent(3, 3), 1.e-8);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_FallingShearRatio, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Higher confinement can increase B while mobilization falls across the
    // activation threshold. A 1e-8 perturbation gives <0.001 kPa in a refined
    // replay. Allow for the last (1/4096) interval of discontinuous flow.
    const auto check = [](double Angle, double Lateral) {
        auto properties = MakeHostunProperties();
        properties.SetValue(GEO_DILATANCY_ANGLE, Angle);
        const auto integrator = HardeningSoilIntegrator{properties, ThreeDimensional{}};
        const auto stress     = UblasUtilities::CreateVector({-250., -130., -100., 0., 0., 0.});
        const auto initial    = integrator.Initialize(stress);
        auto increment  = UblasUtilities::CreateVector({-0.004, -0.00186, Lateral, 0., 0., 0.});
        const auto left = integrator.Integrate(initial, increment);
        increment[2] += 1.e-8;
        const auto right = integrator.Integrate(initial, increment);
        KRATOS_EXPECT_TRUE(left.mPlasticShearStrain > initial.mPlasticShearStrain);
        KRATOS_EXPECT_VECTOR_NEAR(left.mStressVector, right.mStressVector, 0.01);
    };
    check(20., 0.00148891);
    check(-10., 0.00137748);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_UnloadingTangent, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto properties = MakeHostunProperties();
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(IsotropicStress(100.));
    const auto increment  = IsotropicStress(-1.e-4);
    auto       tangent    = Matrix{};
    const auto end        = integrator.Integrate(initial, increment, &tangent);
    KRATOS_EXPECT_EQ(end.mPreconsolidationStress, 100.);
    KRATOS_EXPECT_EQ(end.mPlasticShearStrain, 0.);
    // The cap unloads, but a simple shear perturbation activates virgin shear.
    const auto   material   = HardeningSoilMaterial{properties};
    const double p          = -end.mStressVector[0];
    const double g          = material.MeanEur(100., p) / (2. * 1.2);
    const double compliance = 1.1 / material.E50(p) - 2. / material.Eur(p);
    const double expected   = g / (1. + 2. * g * compliance);
    KRATOS_EXPECT_NEAR(tangent(3, 3), expected, 1.e-8 * expected);
    const double h        = 1.e-8;
    const Vector shear    = h * UnitVector(4, 3);
    const auto   plus     = integrator.Integrate(initial, increment + shear);
    const auto   minus    = integrator.Integrate(initial, increment - shear);
    const double measured = (plus.mStressVector[3] - minus.mStressVector[3]) / (2. * h);
    KRATOS_EXPECT_NEAR(expected, measured, 1.e-4 * expected);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ReleaseRate, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The one-sided elastic bulk rate on releasing all pressure
    // is Eur at the floor divided by (1-2*nu) per normal strain.
    const auto   integrator = HardeningSoilIntegrator{MakeHostunProperties(), PlaneStrain{}};
    const auto   initial    = integrator.Initialize(IsotropicStress(100.));
    const Vector release    = IsotropicStress(-0.002783208668325779);
    auto         tangent    = Matrix{};
    const auto   end        = integrator.Integrate(initial, release, &tangent);
    const Vector rate       = prod(tangent, IsotropicStress(-1.));
    const double expected   = 60000. * std::pow(0.01 / 100., 0.65) / 0.6;
    KRATOS_EXPECT_NEAR(rate[0], expected, 1.e-9 * expected);
    // The last 0.01 kPa has constant unloading stiffness.
    constexpr double h        = 1.e-8;
    const auto       shorter  = integrator.Integrate(initial, release + IsotropicStress(h));
    const Vector     measured = (end.mStressVector - shorter.mStressVector) / h;
    KRATOS_EXPECT_VECTOR_NEAR(measured, rate, 1.e-6 * expected);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ResidualPressure, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The very small isotropic increment resolves a positive pressure
    // near the incompressible limit. Invert the compliance integral
    // below the floor using the prescribed binary64 normal strain.
    constexpr double nu         = 0.4999999;
    constexpr double release    = 3.7036106458605467e-10;
    auto             properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.1);
    properties.SetValue(POISSON_UNLOADING_RELOADING, nu);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto initial    = integrator.Initialize(IsotropicStress(100.));
    auto       tangent    = Matrix{};
    const auto end        = integrator.Integrate(initial, IsotropicStress(-release), &tangent);
    // Allow for subtraction from 100 kPa and verify the virgin shear rate.
    constexpr double residual = 2.999999507162939e-7;
    KRATOS_EXPECT_VECTOR_NEAR(end.mStressVector, IsotropicStress(residual), 1.e-11);
    const double shear      = (1. - 2. * nu) * (100. - residual) / (2. * (1. + nu) * release);
    const double compliance = (1.1 / 20000. - 2. / 60000.) / std::pow(1.e-4, 0.1);
    const double expected   = shear / (1. + 2. * shear * compliance);
    KRATOS_EXPECT_NEAR(tangent(3, 3), expected, 1.e-9 * expected);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_VirginShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // At isotropic unloading the cap is inactive. A small engineering
    // shear still mobilizes B when the incoming shear history is zero.
    const auto   properties = MakeHostunProperties();
    const auto   integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    const auto   initial    = integrator.Initialize(IsotropicStress(100.));
    const double mean       = 60000. * 0.35 * 0.5 / (1. - std::pow(0.5, 0.35));
    Vector       increment  = IsotropicStress(-50. * 0.6 / mean);
    increment[3]            = 1.e-14;
    const double compliance = (1.1 / 20000. - 2. / 60000.) / std::pow(0.5, 0.65);
    const double rate       = 0.5 / (1.2 / mean + compliance);
    auto         tangent    = Matrix{};
    const auto   state      = integrator.Integrate(initial, increment, &tangent);
    // The trial shear is about 2e-10 kPa. Check the limiting rate
    // without dividing rounded principal differences by the strain.
    KRATOS_EXPECT_TRUE(state.mPlasticShearStrain > 0.);
    KRATOS_EXPECT_NEAR(tangent(3, 3), rate, 1.e-4 * rate);
    // Allow 64 machine epsilons in subtracting stresses of 50 kPa.
    KRATOS_EXPECT_NEAR(state.mStressVector[3], rate * increment[3],
                       64. * 50. * std::numeric_limits<double>::epsilon());
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_NearLogOedometer, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.9);
    const auto integrator = HardeningSoilIntegrator{properties, PlaneStrain{}};
    auto       tangent    = Matrix{};
    const auto increment  = UblasUtilities::CreateVector({-1.e-4, 0., 0., 0.});
    const auto origin     = integrator.Initialize(ZeroVector(4));
    const auto state      = integrator.Integrate(origin, increment, &tangent);
    // At these tiny pressures elastic and shear strains are negligible. Unit
    // axial cap flow requires q/p = 2 M^2 / 3 and p_c scales with strain^10.
    const auto   material = HardeningSoilMaterial{properties};
    const double shape    = material.CapAspectRatio();
    const double ratio    = 2. * shape * shape / 3.;
    const double cap      = 100. * std::pow(1.e-5 * material.ReferenceCapModulus() / 100., 10.);
    const double mean     = cap / std::hypot(1., ratio / shape);
    KRATOS_EXPECT_NEAR(state.mPreconsolidationStress / cap, 1., 1.e-6);
    KRATOS_EXPECT_NEAR(-state.mStressVector[0] / mean, 1. + 2. * ratio / 3., 1.e-6);
    KRATOS_EXPECT_NEAR(-state.mStressVector[1] / mean, 1. - ratio / 3., 1.e-6);
    KRATOS_EXPECT_NEAR(tangent(0, 0) * increment[0] / state.mStressVector[0], 10., 1.e-5);
}

} // namespace Kratos::Testing
