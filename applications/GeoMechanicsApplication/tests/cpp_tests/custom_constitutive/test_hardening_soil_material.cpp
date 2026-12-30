// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/hardening_soil/hardening_soil_material.h"
#include "custom_constitutive/interface_plane_strain.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/stress_strain_utilities.h"
#include "custom_utilities/ublas_utilities.h"
#include "hardening_soil_test_utilities.h"
#include "testing/testing.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.h"
#include "utilities/math_utils.h"

#include <cmath>
#include <limits>
#include <tuple>

namespace Kratos::Testing
{
KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_InvalidInput, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto check_invalid = [](const Variable<double>& rVariable, double Value) {
        auto properties = MakeHostunProperties();
        properties.SetValue(rVariable, Value);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties}, rVariable.Name());
    };
    check_invalid(GEO_HS_E50_REF, 0.0);
    check_invalid(GEO_HS_EOED_REF, std::numeric_limits<double>::infinity());
    check_invalid(GEO_HS_EUR_REF, 40000.0);
    check_invalid(GEO_PRESSURE_REFERENCE, -1.0);
    check_invalid(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, 0.0);
    check_invalid(GEO_STRESS_DEPENDENCY_EXPONENT, 1.1);
    check_invalid(POISSON_UNLOADING_RELOADING, 0.5);
    check_invalid(K0_NC, 1.0);
    check_invalid(GEO_COHESION, -0.1);
    check_invalid(GEO_FRICTION_ANGLE, 90.0);
    check_invalid(GEO_DILATANCY_ANGLE, 35.0);
    check_invalid(GEO_HS_FAILURE_RATIO, std::numeric_limits<double>::quiet_NaN());
    check_invalid(GEO_HS_FAILURE_RATIO, 1.0);
    check_invalid(GEO_PRECONSOLIDATION_STRESS, 0.0);
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_HS_INITIAL_VOID_RATIO, 0.9);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties},
                                      "GEO_HS_CRITICAL_VOID_RATIO");
    properties.SetValue(GEO_HS_CRITICAL_VOID_RATIO, 0.8);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties}, "Id 42");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{Properties{47}}, "Id 47");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ConfinementUnits, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto hostun = HardeningSoilMaterial{MakeHostunProperties()};
    for (const auto size : {3, 5}) {
        const Vector invalid = ZeroVector(size);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(hostun.PrincipalStresses(invalid)),
                                          "Hardening Soil expects 4 or 6 stress components");
    }
    // Rotate diag(-300,-100,-100) through 45 degrees in the x-y plane.
    for (const double scale : {1.0, 1000.0}) {
        const auto   material  = HardeningSoilMaterial{MakeHostunProperties(scale)};
        const auto   stress    = UblasUtilities::CreateVector({-200., -200., -100., -100., 0., 0.});
        const Vector rotated   = scale * stress;
        const auto   principal = material.PrincipalStresses(rotated);
        const Vector expected  = scale * UblasUtilities::CreateVector({300., 100., 100.});
        KRATOS_EXPECT_VECTOR_NEAR(principal, expected, 1.e-10 * scale);
        KRATOS_EXPECT_NEAR(material.E50(principal[2]), 20000.0 * scale, 1.e-8 * scale);
        // Eqs. 3-5, with reference values rounded to 0.001 kPa.
        KRATOS_EXPECT_NEAR(material.E50(300.0 * scale), 40846.873 * scale, 0.001 * scale);
        KRATOS_EXPECT_NEAR(material.Eur(300.0 * scale), 122540.618 * scale, 0.001 * scale);
        const double minimum = scale * 60000.0 * std::pow(1.e-4, 0.65);
        KRATOS_EXPECT_NEAR(material.Eur(0.0), minimum, 1.e-10 * scale);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_BoundedPrincipalSystem, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material = HardeningSoilMaterial{MakeHostunProperties()};
    // Exercise every shear component, then switch back to the four-component layout.
    for (const auto& r_stress : {UblasUtilities::CreateVector({-137., -85., -61., 12., -7., 4.}),
                                 UblasUtilities::CreateVector({-137., -85., -61., 12.}),
                                 UblasUtilities::CreateVector({-128., -128., -128., 0., 0., 0.})}) {
        const auto [values, axes] = material.DecomposeStressBounded(r_stress);
        const auto [reference, directions] =
            StressStrainUtilities::CalculatePrincipalStressesAndRotationMatrix(-r_stress / 128.);
        const Vector expected = 128. * reference.Values();
        KRATOS_EXPECT_VECTOR_NEAR(values, expected, 1.e-12);
        KRATOS_EXPECT_MATRIX_NEAR(axes, directions, 1.e-14);
        KRATOS_EXPECT_VECTOR_NEAR(material.PrincipalStresses(r_stress), values, 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_RejectsInterface, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material = HardeningSoilMaterial{MakeHostunProperties()};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        static_cast<void>(material.ElasticMatrix(100., InterfacePlaneStrain{})),
        "Hardening Soil requires a four- or six-component continuum strain");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticPredictor, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto   material         = HardeningSoilMaterial{MakeHostunProperties()};
    const auto   stress           = UblasUtilities::CreateVector({-100., -100., -300., 0.});
    const auto   strain_increment = UblasUtilities::CreateVector({0., 0., 0.0003, 0.0002});
    const auto   principal        = material.PrincipalStresses(stress);
    const auto   elastic_matrix   = material.ElasticMatrix(principal[2], PlaneStrain{});
    const Vector trial            = stress + prod(elastic_matrix, strain_increment);
    // Lamé constants 16666.67 and 25000 kPa, including hoop strain and engineering shear.
    KRATOS_EXPECT_VECTOR_NEAR(trial, UblasUtilities::CreateVector({-95., -95., -280., 5.}), 1.e-10);
    const auto   full_matrix = material.ElasticMatrix(100., ThreeDimensional{});
    const auto   shears      = UblasUtilities::CreateVector({0., 0., 0., 0.0002, 0.0004, -0.0006});
    const Vector response    = prod(full_matrix, shears);
    const auto   expected    = UblasUtilities::CreateVector({0., 0., 0., 5., 10., -15.});
    KRATOS_EXPECT_VECTOR_NEAR(response, expected, 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CohesiveStiffness, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.0);
    const auto   material = HardeningSoilMaterial{properties};
    const double shift    = 10.0 / std::tan(MathUtils<>::DegreesToRadians(34.0));
    const double expected = 60000. * std::pow((50. + shift) / (100. + shift), 0.65);
    KRATOS_EXPECT_NEAR(material.Eur(50.), expected, 1.e-9);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ElasticRecovery, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The reciprocal modulus integrates exactly on monotone isotropic paths.
    auto         properties = MakeHostunProperties();
    const auto   material   = HardeningSoilMaterial{properties};
    const double recovery   = 100.0 * (std::pow(3.0, 0.35) - 1.0) / (0.35 * 60000.0);
    KRATOS_EXPECT_NEAR(200.0 / material.MeanEur(300., 100.), recovery, 1.e-14);
    KRATOS_EXPECT_NEAR(200.0 / material.MeanEur(100., 300.), recovery, 1.e-14);
    KRATOS_EXPECT_NEAR(material.MeanEur(100., 100.), 60000., 1.e-10);
    KRATOS_EXPECT_NEAR(material.MeanEur(100., 100. + 1.e-10), 60000., 1.e-7);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.0);
    const auto logarithmic = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(200.0 / logarithmic.MeanEur(300., 100.), std::log(3.) / 600., 1.e-14);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_MeanEurDerivative, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // For m=1, integrate the reciprocal stiffness using the logarithm
    // above the floor and constant compliance below. Differentiate the
    // resulting mean with respect to its second argument. Reference
    // values use 75-digit arithmetic. The derivative is dimensionless.
    for (const double floor : {1., 1000.}) {
        auto properties = MakeHostunProperties(floor);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
        properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -floor);
        const auto   material = HardeningSoilMaterial{properties};
        const double h        = std::ldexp(floor, -24);
        // About 3e-11 of the smooth limiting slope of 300.
        constexpr double tol  = 1.e-8;
        const auto       rate = [&material](double Start, double End) {
            return material.MeanEurDerivative(Start, End);
        };
        KRATOS_EXPECT_NEAR(rate(floor - h, floor + h), 224.9999918043617, tol);
        KRATOS_EXPECT_NEAR(rate(floor + h, floor - h), 74.99999925494194, tol);
        KRATOS_EXPECT_NEAR(rate(floor, floor + h), 299.9999940395358, tol);
        KRATOS_EXPECT_NEAR(rate(floor + h, floor), 300.0000059604644, tol);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ZeroConfinement, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto       properties = MakeHostunProperties();
    const auto material   = HardeningSoilMaterial{properties};
    properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -0.001);
    const auto lower_floor = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(lower_floor.Eur(0.) / material.Eur(0.), std::pow(0.1, 0.65), 1.e-14);
    KRATOS_EXPECT_NEAR(lower_floor.Eur(1.), material.Eur(1.), 1.e-10);
    // The first 0.01 kPa has constant compliance, followed by the power law.
    const double compliance = 0.01 / material.Eur(0.) + 99.99 / material.MeanEur(0.01, 100.);
    KRATOS_EXPECT_NEAR(100.0 / material.MeanEur(0., 100.), compliance, 1.e-14);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_BoundedHyperbola, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material = HardeningSoilMaterial{MakeHostunProperties()};
    KRATOS_EXPECT_EQ(material.FailureDeviator(0.), 0.);
    KRATOS_EXPECT_EQ(material.CalculateShear(0., 0.).mHardening, 0.);
    KRATOS_EXPECT_EQ(material.CalculateShear(100., 0.).mHardening, 0.);

    const double strength = material.FailureDeviator(300.);
    KRATOS_EXPECT_NEAR(strength, 761.140, 0.001); // kPa, rounded Eq. 23
    const double q            = 0.5 * strength;
    const auto   half         = material.CalculateShear(300. + q, 300.);
    const double axial_strain = q / material.Eur(300.) + 0.5 * half.mHardening;
    KRATOS_EXPECT_NEAR(q / axial_strain, material.E50(300.), 1.e-9);
    KRATOS_EXPECT_EQ(half.mDilatancy, 0.);

    // At or beyond the asymptote the physical hardening branch ends at the peak.
    for (const double trial : {strength, strength / 0.9, 2.0 * strength}) {
        const auto peak = material.CalculateShear(300. + trial, 300.);
        KRATOS_EXPECT_NEAR(peak.mHardening, 0.19255107693645432, 1.e-13);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_DilatancyLaw, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    const auto material = HardeningSoilMaterial{properties};
    const auto peak     = material.CalculateShear(100. + material.FailureDeviator(100.), 100.);
    KRATOS_EXPECT_NEAR(peak.mDilatancy, std::sin(MathUtils<>::DegreesToRadians(10.)), 1.e-14);
    const auto beyond = material.CalculateShear(500., 100.);
    KRATOS_EXPECT_EQ(beyond.mHardeningGradient[0], 0.);
    KRATOS_EXPECT_EQ(beyond.mDilatancyGradient[2], 0.);
    const double shift = 10. / std::tan(MathUtils<>::DegreesToRadians(34.));
    const double slope = 0.35 * beyond.mHardening / (100. + shift);
    KRATOS_EXPECT_NEAR(beyond.mHardeningGradient[2], slope, 1.e-14);
    const auto shear = material.CalculateShear(340., 100.);
    // Rowe with the positive shift 10 cot(34 degrees). Compression is positive.
    KRATOS_EXPECT_NEAR(shear.mDilatancy, 0.107457160512924, 1.e-14);
    const auto direction = shear.FlowDirection();
    KRATOS_EXPECT_NEAR(direction[0] + direction[2], -shear.mDilatancy, 1.e-14);
    KRATOS_EXPECT_NEAR(direction[0] - direction[2], 1., 1.e-14);
    KRATOS_EXPECT_EQ(direction[1], 0.);
    KRATOS_EXPECT_TRUE(340. * direction[0] + 100. * direction[2] > 0.);
    const auto mode = HardeningSoilMaterial::Dilatancy::Suppressed;
    KRATOS_EXPECT_EQ(material.CalculateShear(340., 100., mode).mDilatancy, 0.);
    properties.SetValue(GEO_DILATANCY_ANGLE, -4.);
    const auto contractive = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_EQ(contractive.CalculateShear(200., 100.).mDilatancy, 0.);
    const auto flow = contractive.CalculateShear(340., 100.).FlowDirection();
    KRATOS_EXPECT_NEAR(flow[0] + flow[2], std::sin(MathUtils<>::DegreesToRadians(4.)), 1.e-14);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ShearGradients, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    const auto check = [](const HardeningSoilMaterial& rMaterial, double Major, double Minor) {
        const auto response = rMaterial.CalculateShear(Major, Minor);
        // Differentiate with respect to stresses scaled by confinement. This keeps the
        // perturbation relative, including below the floor, and errors dimensionless.
        constexpr double h = 1.e-6;
        for (std::size_t i = 0; i < 3; ++i) {
            const double major_change = i == 0 ? h * Minor : 0.;
            const double minor_change = i == 2 ? h * Minor : 0.;
            const auto plus  = rMaterial.CalculateShear(Major + major_change, Minor + minor_change);
            const auto minus = rMaterial.CalculateShear(Major - major_change, Minor - minor_change);
            const double hardening = (plus.mHardening - minus.mHardening) / (2. * h);
            const double dilatancy = (plus.mDilatancy - minus.mDilatancy) / (2. * h);
            KRATOS_EXPECT_NEAR(Minor * response.mHardeningGradient[i], hardening, 1.e-9);
            KRATOS_EXPECT_NEAR(Minor * response.mDilatancyGradient[i], dilatancy, 1.e-9);
        }
    };
    const auto cohesive = HardeningSoilMaterial{properties};
    check(cohesive, 340., 100.);
    check(cohesive, 450., 100.);
    properties.SetValue(GEO_COHESION, 0.);
    check(HardeningSoilMaterial{properties}, 0.014, 0.005);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_ShearFaceOrdering, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material = HardeningSoilMaterial{MakeHostunProperties()};
    const auto extreme  = material.CalculateShear(250., 100.);
    KRATOS_EXPECT_NEAR(extreme.mHardening, 0.012631854459833457, 1.e-14);
    for (const double intermediate : {100., 100.00001, 140., 249.99999, 250.}) {
        const double lower = material.CalculateShear(intermediate, 100.).mHardening;
        const double upper = material.CalculateShear(250., intermediate).mHardening;
        KRATOS_EXPECT_TRUE(lower <= extreme.mHardening);
        KRATOS_EXPECT_TRUE(upper <= extreme.mHardening);
        KRATOS_EXPECT_EQ(lower == extreme.mHardening, intermediate == 250.);
        KRATOS_EXPECT_EQ(upper == extreme.mHardening, intermediate == 100.);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapCalibration, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Independent constrained-compression solutions, kPa. Tolerances reflect rounding.
    auto       properties = MakeHostunProperties();
    const auto hostun     = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(hostun.CapAspectRatio(), 1.233070201465511, 1.e-12);
    KRATOS_EXPECT_NEAR(hostun.ReferenceCapModulus(), 30019.67280572308, 1.e-8);
    properties.SetValue(GEO_COHESION, 10.);
    const auto cohesive = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(cohesive.CapAspectRatio(), 0.946831112422654, 1.e-12);
    KRATOS_EXPECT_NEAR(cohesive.ReferenceCapModulus(), 30231.641265152455, 1.e-8);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    const auto logarithmic = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(logarithmic.CapAspectRatio(), 0.7562440512235786, 1.e-12);
    KRATOS_EXPECT_NEAR(logarithmic.ReferenceCapModulus(), 43464.87888802405, 1.e-8);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapAtSwitch, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // u = (1 - K)/(1 + K) equals the activation ratio. The calibration
    // uses the mobilized value at equality, for either sign of the jump.
    // Constrained compliance at equality, including a small principal
    // difference. Constants rounded to at least twelve significant digits.
    for (const auto& [phi, angle, aspect, modulus] :
         {std::tuple{34., -3., 1.4823904529252, 31407.249215471},
          std::tuple{34., 20., 1.57720571921184, 25381.646708135},
          std::tuple{0.1, -3., 0.04524846382296541, 30773.402516296855}}) {
        const double threshold = 0.75 * std::sin(MathUtils<>::DegreesToRadians(phi));
        const double k         = (1. - threshold) / (1. + threshold);
        for (const double scale : {1., 1000., 0.001, 1.e-6}) {
            auto properties = MakeHostunProperties(scale);
            properties.SetValue(GEO_FRICTION_ANGLE, phi);
            properties.SetValue(GEO_DILATANCY_ANGLE, angle);
            properties.SetValue(K0_NC, k);
            const auto material = HardeningSoilMaterial{properties};
            KRATOS_EXPECT_NEAR(material.CapAspectRatio(), aspect, 1.e-12);
            KRATOS_EXPECT_NEAR(material.ReferenceCapModulus() / scale, modulus, 1.e-8);
            const double vertical = 100. * scale;
            const auto   below    = material.CalculateShear(vertical, (k + 1.e-8) * vertical);
            const auto   above    = material.CalculateShear(vertical, (k - 1.e-8) * vertical);
            KRATOS_EXPECT_EQ(below.mDilatancy, 0.);
            KRATOS_EXPECT_TRUE(above.mDilatancy * angle > 0.);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_InfeasibleCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    // Positive cap volume alone does not ensure an admissible axial flow direction.
    for (const double modulus : {30000., 60000.}) {
        properties.SetValue(GEO_HS_EOED_REF, modulus);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties}, "A - V/3");
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties}, "Id 42");
    }
    properties.SetValue(GEO_HS_EOED_REF, 16000.);
    properties.SetValue(K0_NC, 0.2);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties}, "K0_NC");
    properties.SetValue(K0_NC, 0.5);
    properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -60.);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(HardeningSoilMaterial{properties},
                                      "GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapAtCorners, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    using Geo::PrincipalStresses;
    const auto material    = HardeningSoilMaterial{MakeHostunProperties()};
    const auto hydrostatic = material.CalculateCap(PrincipalStresses{100., 100., 100.}.Values());
    KRATOS_EXPECT_EQ(hydrostatic.mPressure, 100.);
    KRATOS_EXPECT_VECTOR_NEAR(hydrostatic.mNormal, Vector(3, 1. / 3.), 1.e-14);
    const auto compression = material.CalculateCap(PrincipalStresses{250., 100., 100.}.Values());
    KRATOS_EXPECT_NEAR(compression.mDeviator, 150., 1.e-12);
    KRATOS_EXPECT_NEAR(compression.mPressure, 193.12724442778455, 1.e-10);
    KRATOS_EXPECT_EQ(compression.mNormal[1], compression.mNormal[2]);
    const auto extension = material.CalculateCap(PrincipalStresses{250., 250., 100.}.Values());
    KRATOS_EXPECT_NEAR(extension.mDeviator, 218.7304913525408, 1.e-10);
    KRATOS_EXPECT_NEAR(extension.mPressure, 267.3314602771034, 1.e-10);
    KRATOS_EXPECT_EQ(extension.mNormal[0], extension.mNormal[1]);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapGradients, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.);
    const auto material = HardeningSoilMaterial{properties};
    const auto stress   = Geo::PrincipalStresses{250., 140., 100.}.Values();
    const auto cap      = material.CalculateCap(stress);
    KRATOS_EXPECT_NEAR(sum(cap.mNormal), 1., 1.e-14);
    const double h = 1.e-4; // kPa, about one millionth of the stress scale
    for (std::size_t i = 0; i < 3; ++i) {
        auto perturbed = stress;
        perturbed[i] += h;
        const auto plus = material.CalculateCap(perturbed);
        perturbed[i] -= 2. * h;
        const auto   minus = material.CalculateCap(perturbed);
        const double rate  = (plus.mPressure - minus.mPressure) / (2. * h);
        KRATOS_EXPECT_NEAR(cap.mPressureGradient[i], rate, 1.e-8);
        for (std::size_t j = 0; j < 3; ++j) {
            KRATOS_EXPECT_NEAR(cap.mNormalDerivative(j, i),
                               (plus.mNormal[j] - minus.mNormal[j]) / (2. * h), 1.e-10);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_CapVolume, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto         properties = MakeHostunProperties();
    const auto   material   = HardeningSoilMaterial{properties};
    const double modulus    = material.ReferenceCapModulus();
    // Integral from a virgin zero-pressure cap, including the integrable singularity.
    KRATOS_EXPECT_NEAR(material.CapVolume(0., 100.), 100. / (0.35 * modulus), 1.e-14);
    KRATOS_EXPECT_EQ(material.CapVolume(100., 50.), 0.);
    const double total = material.CapVolume(0., 200.);
    const double split = material.CapVolume(0., 100.) + material.CapVolume(100., 200.);
    KRATOS_EXPECT_NEAR(split, total, 1.e-14);
    const double h          = 1.e-4;
    const double difference = material.CapVolume(25., 100. + h) - material.CapVolume(25., 100. - h);
    KRATOS_EXPECT_NEAR(difference / (2. * h), 1. / modulus, 1.e-13);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    const auto   logarithmic = HardeningSoilMaterial{properties};
    const double expected    = 100. * std::log(2.) / logarithmic.ReferenceCapModulus();
    KRATOS_EXPECT_NEAR(logarithmic.CapVolume(50., 100.), expected, 1.e-14);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(logarithmic.CapVolume(0., 100.)),
                                      "positive");
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1. - 1.e-10);
    const auto near_limit = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(near_limit.CapVolume(50., 100.), expected, 1.e-12);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_InitialCap, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto stress     = Geo::PrincipalStresses{250., 140., 100.}.Values();
    auto       properties = MakeHostunProperties();
    const auto virgin     = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_NEAR(virgin.InitialCap(stress), 212.86882869897156, 1.e-10);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 300.);
    KRATOS_EXPECT_EQ(HardeningSoilMaterial{properties}.InitialCap(stress), 300.);
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 200.);
    const auto invalid = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(invalid.InitialCap(stress)),
                                      "GEO_PRECONSOLIDATION_STRESS");
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoil_LogCapAtOrigin, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.);
    const auto origin = Geo::PrincipalStresses{}.Values();
    const auto virgin = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_cast<void>(virgin.InitialCap(origin)), "positive");
    properties.SetValue(GEO_PRECONSOLIDATION_STRESS, 25.);
    KRATOS_EXPECT_EQ(HardeningSoilMaterial{properties}.InitialCap(origin), 25.);
}

} // namespace Kratos::Testing
