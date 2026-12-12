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
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "testing/testing.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite_without_kernel.h"
#include "utilities/math_utils.h"

#include <cmath>
#include <limits>

namespace Kratos::Testing
{
namespace
{
Properties MakeHostunProperties(double Scale = 1.0)
{
    auto result = Properties{42};
    result.SetValue(GEO_HS_E50_REF, 20000.0 * Scale);
    result.SetValue(GEO_HS_EOED_REF, 16000.0 * Scale);
    result.SetValue(GEO_HS_EUR_REF, 60000.0 * Scale);
    result.SetValue(GEO_PRESSURE_REFERENCE, 100.0 * Scale);
    result.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -0.01 * Scale);
    result.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.65);
    result.SetValue(POISSON_UNLOADING_RELOADING, 0.2);
    result.SetValue(K0_NC, 1.0 - std::sin(MathUtils<>::DegreesToRadians(34.0)));
    result.SetValue(GEO_COHESION, 0.0);
    result.SetValue(GEO_FRICTION_ANGLE, 34.0);
    result.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    result.SetValue(GEO_HS_FAILURE_RATIO, 0.9);
    return result;
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_RejectsInvalidInput, KratosGeoMechanicsFastSuiteWithoutKernel)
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

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_ConfinementAndUnits, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    for (const auto size : {3, 5}) {
        const Vector invalid_stress = ZeroVector(size);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            static_cast<void>(HardeningSoilMaterial::PrincipalStresses(invalid_stress)), "4 or 6");
    }
    // Rotate diag(-300,-100,-100) through 45 degrees in the x-y plane.
    for (const double scale : {1.0, 1000.0}) {
        const auto material = HardeningSoilMaterial{MakeHostunProperties(scale)};
        const Vector rotated = scale * UblasUtilities::CreateVector({-200., -200., -100., -100., 0., 0.});
        const auto   principal = HardeningSoilMaterial::PrincipalStresses(rotated);
        const Vector expected  = scale * UblasUtilities::CreateVector({300., 100., 100.});
        KRATOS_EXPECT_VECTOR_NEAR(principal, expected, 1.e-10 * scale);
        KRATOS_EXPECT_NEAR(material.E50(principal[2]), 20000.0 * scale, 1.e-8 * scale);
        // Eqs. 3-5, with reference values rounded to 0.001 kPa.
        KRATOS_EXPECT_NEAR(material.E50(300.0 * scale), 40846.873 * scale, 0.001 * scale);
        KRATOS_EXPECT_NEAR(material.Eur(300.0 * scale), 122540.618 * scale, 0.001 * scale);
        KRATOS_EXPECT_NEAR(material.Eur(0.0), scale * 60000.0 * std::pow(1.e-4, 0.65), 1.e-10 * scale);
    }
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_ElasticPredictor, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto material         = HardeningSoilMaterial{MakeHostunProperties()};
    const auto stress           = UblasUtilities::CreateVector({-100., -100., -300., 0.});
    const auto strain_increment = UblasUtilities::CreateVector({0., 0., 0.0003, 0.0002});
    const auto elastic_matrix =
        material.ElasticMatrix(HardeningSoilMaterial::PrincipalStresses(stress)[2], PlaneStrain{});
    const Vector trial = stress + prod(elastic_matrix, strain_increment);
    // Lamé constants 16666.67 and 25000 kPa, including hoop strain and engineering shear.
    KRATOS_EXPECT_VECTOR_NEAR(trial, UblasUtilities::CreateVector({-95., -95., -280., 5.}), 1.e-10);
    const auto   full_matrix = material.ElasticMatrix(100., ThreeDimensional{});
    const auto   shears      = UblasUtilities::CreateVector({0., 0., 0., 0.0002, 0.0004, -0.0006});
    const Vector response    = prod(full_matrix, shears);
    KRATOS_EXPECT_VECTOR_NEAR(response, UblasUtilities::CreateVector({0., 0., 0., 5., 10., -15.}), 1.e-10);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_CohesiveStiffness, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.0);
    const auto   material = HardeningSoilMaterial{properties};
    const double shift    = 10.0 / std::tan(MathUtils<>::DegreesToRadians(34.0));
    KRATOS_EXPECT_NEAR(material.Eur(50.), 60000. * std::pow((50. + shift) / (100. + shift), 0.65), 1.e-9);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_ElasticRecovery, KratosGeoMechanicsFastSuiteWithoutKernel)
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

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_ZeroConfinement, KratosGeoMechanicsFastSuiteWithoutKernel)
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

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_BoundedHyperbola, KratosGeoMechanicsFastSuiteWithoutKernel)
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

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_MobilizedDilatancy, KratosGeoMechanicsFastSuiteWithoutKernel)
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
    KRATOS_EXPECT_NEAR(
        beyond.mHardeningGradient[2],
        0.35 * beyond.mHardening / (100. + 10. / std::tan(MathUtils<>::DegreesToRadians(34.))), 1.e-14);
    const auto shear = material.CalculateShear(340., 100.);
    // Rowe with the positive shift 10 cot(34 degrees). Compression is positive.
    KRATOS_EXPECT_NEAR(shear.mDilatancy, 0.107457160512924, 1.e-14);
    const auto direction = shear.FlowDirection();
    KRATOS_EXPECT_NEAR(direction[0] + direction[2], -shear.mDilatancy, 1.e-14);
    KRATOS_EXPECT_NEAR(direction[0] - direction[2], 1., 1.e-14);
    KRATOS_EXPECT_EQ(direction[1], 0.);
    KRATOS_EXPECT_TRUE(340. * direction[0] + 100. * direction[2] > 0.);
    KRATOS_EXPECT_EQ(material.CalculateShear(340., 100., true).mDilatancy, 0.);
    properties.SetValue(GEO_DILATANCY_ANGLE, -4.);
    const auto contractive = HardeningSoilMaterial{properties};
    KRATOS_EXPECT_EQ(contractive.CalculateShear(200., 100.).mDilatancy, 0.);
    const auto flow = contractive.CalculateShear(340., 100.).FlowDirection();
    KRATOS_EXPECT_NEAR(flow[0] + flow[2], std::sin(MathUtils<>::DegreesToRadians(4.)), 1.e-14);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_ShearGradients, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto properties = MakeHostunProperties();
    properties.SetValue(GEO_COHESION, 10.);
    properties.SetValue(GEO_DILATANCY_ANGLE, 10.);
    const auto check_gradient = [](const HardeningSoilMaterial& rMaterial, double Major, double Minor) {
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
    check_gradient(cohesive, 340., 100.);
    check_gradient(cohesive, 450., 100.);
    properties.SetValue(GEO_COHESION, 0.);
    check_gradient(HardeningSoilMaterial{properties}, 0.014, 0.005);
}

KRATOS_TEST_CASE_IN_SUITE(HardeningSoilMaterial_ExtremeAndAdjacentFaces, KratosGeoMechanicsFastSuiteWithoutKernel)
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

} // namespace Kratos::Testing
