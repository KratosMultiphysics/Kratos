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
//                   Gennady Markelov
//

#include "custom_utilities/math_utilities.hpp"
#include "custom_utilities/stress_strain_utilities.h"
#include "custom_utilities/ublas_utilities.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/test_utilities.h"
#include "utilities/math_utils.h"

#include <numbers>

using namespace Kratos;

namespace
{
Geo::PrincipalStresses ScaledPrincipalStresses(Geo::PrincipalStresses PrincipalStress)
{
    const auto abs_less     = [](double a, double b) { return std::abs(a) < std::abs(b); };
    const auto stress_scale = std::abs(*std::max_element(PrincipalStress.Values().begin(),
                                                         PrincipalStress.Values().end(), abs_less));
    if (stress_scale == 0.0) return PrincipalStress;
    for (auto& r_component : PrincipalStress.Values()) {
        r_component /= stress_scale;
    }
    return PrincipalStress;
}

Geo::PQTheta ScaledPQTheta(const Geo::PQTheta& PQThetaStress)
{
    const auto stress_scale = std::abs(std::max(PQThetaStress.P(), PQThetaStress.Q()));
    if (stress_scale == 0.0)
        return Geo::PQTheta{PQThetaStress.P(), PQThetaStress.Q(), PQThetaStress.Theta()};
    return Geo::PQTheta{PQThetaStress.P() / stress_scale, PQThetaStress.Q() / stress_scale,
                        PQThetaStress.Theta()};
}
} // namespace

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateTrace, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const Vector eye = MathUtils<double>::StressTensorToVector(IdentityMatrix(3));
    KRATOS_EXPECT_DOUBLE_EQ(3.0, StressStrainUtilities::CalculateTrace(eye));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMeanStress, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const Vector eye = MathUtils<double>::StressTensorToVector(IdentityMatrix(3));
    KRATOS_EXPECT_DOUBLE_EQ(1.0, StressStrainUtilities::CalculateMeanStress(eye));

    const Geo::PrincipalStresses principal_stress{1.0, 1.0, 1.0};
    KRATOS_EXPECT_DOUBLE_EQ(1.0, StressStrainUtilities::CalculateMeanStress(principal_stress));
}

KRATOS_TEST_CASE_IN_SUITE(CheckGreenLagrangeStrainTensor, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const Matrix eye =
        StressStrainUtilities::CalculateGreenLagrangeStrainTensor(std::sqrt(3.) * IdentityMatrix(3));
    KRATOS_EXPECT_MATRIX_NEAR(eye, IdentityMatrix(3), Defaults::absolute_tolerance)
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateVonMisesStressHydrostatic, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto stress_vector = UblasUtilities::CreateVector({-2.0, -2.0, -2.0, 0.0});
    KRATOS_EXPECT_DOUBLE_EQ(0.0, StressStrainUtilities::CalculateVonMisesStress(stress_vector));
    Vector principal_stress_vector{};
    Matrix principal_direction_matrix{};
    StressStrainUtilities::CalculatePrincipalStresses(stress_vector, principal_stress_vector,
                                                      principal_direction_matrix);
    const Geo::PrincipalStresses principal_stresses{principal_stress_vector};
    KRATOS_EXPECT_DOUBLE_EQ(0.0, StressStrainUtilities::CalculateVonMisesStress(principal_stresses));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateVonMisesStressPureShear, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto stress_vector = UblasUtilities::CreateVector({0.0, 0.0, 0.0, 2.0});
    KRATOS_EXPECT_DOUBLE_EQ(2.0 * std::numbers::sqrt3,
                            StressStrainUtilities::CalculateVonMisesStress(stress_vector));
    Vector principal_stress_vector{};
    Matrix principal_direction_matrix{};
    StressStrainUtilities::CalculatePrincipalStresses(stress_vector, principal_stress_vector,
                                                      principal_direction_matrix);
    const Geo::PrincipalStresses principal_stresses{principal_stress_vector};
    KRATOS_EXPECT_DOUBLE_EQ(2.0 * std::numbers::sqrt3,
                            StressStrainUtilities::CalculateVonMisesStress(principal_stresses));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateLodeAngle, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Validate Triaxial Extension (TXE)
    auto stress_vector = UblasUtilities::CreateVector({0.5, -1.0, 0.5, 0.0});
    KRATOS_EXPECT_DOUBLE_EQ(MathUtils<>::DegreesToRadians(30.0),
                            StressStrainUtilities::CalculateLodeAngle(stress_vector));
    Vector principal_stresses;
    Matrix rotation_matrix;
    StressStrainUtilities::CalculatePrincipalStresses(stress_vector, principal_stresses, rotation_matrix);
    KRATOS_EXPECT_DOUBLE_EQ(
        MathUtils<>::DegreesToRadians(30.0),
        StressStrainUtilities::CalculateLodeAngle(Geo::PrincipalStresses(principal_stresses)));

    // Validate Triaxial Compression (TXC)
    KRATOS_EXPECT_DOUBLE_EQ(MathUtils<>::DegreesToRadians(-30.0),
                            StressStrainUtilities::CalculateLodeAngle(-1.0 * stress_vector));
    StressStrainUtilities::CalculatePrincipalStresses(-1.0 * stress_vector, principal_stresses, rotation_matrix);
    KRATOS_EXPECT_DOUBLE_EQ(
        MathUtils<>::DegreesToRadians(-30.0),
        StressStrainUtilities::CalculateLodeAngle(Geo::PrincipalStresses(principal_stresses)));

    // Validate Shear (SHR)
    stress_vector = UblasUtilities::CreateVector({-1.0, 0.0, 1.0, 0.0});
    KRATOS_EXPECT_DOUBLE_EQ(MathUtils<>::DegreesToRadians(0.0),
                            StressStrainUtilities::CalculateLodeAngle(stress_vector));
    StressStrainUtilities::CalculatePrincipalStresses(stress_vector, principal_stresses, rotation_matrix);
    KRATOS_EXPECT_DOUBLE_EQ(
        MathUtils<>::DegreesToRadians(0.0),
        StressStrainUtilities::CalculateLodeAngle(Geo::PrincipalStresses(principal_stresses)));

    // Regression tests with a small perturbation
    constexpr auto perturbation = 1.0e-8;
    stress_vector = UblasUtilities::CreateVector({0.5 + perturbation, -1.0, 0.5 + perturbation, 0.0});
    KRATOS_EXPECT_DOUBLE_EQ(MathUtils<>::DegreesToRadians(30.0),
                            StressStrainUtilities::CalculateLodeAngle(stress_vector));
    StressStrainUtilities::CalculatePrincipalStresses(stress_vector, principal_stresses, rotation_matrix);
    KRATOS_EXPECT_DOUBLE_EQ(
        MathUtils<>::DegreesToRadians(30.0),
        StressStrainUtilities::CalculateLodeAngle(Geo::PrincipalStresses(principal_stresses)));

    KRATOS_EXPECT_DOUBLE_EQ(MathUtils<>::DegreesToRadians(-30.0),
                            StressStrainUtilities::CalculateLodeAngle(-1.0 * stress_vector));
    StressStrainUtilities::CalculatePrincipalStresses(-1.0 * stress_vector, principal_stresses, rotation_matrix);
    KRATOS_EXPECT_DOUBLE_EQ(
        MathUtils<>::DegreesToRadians(-30.0),
        StressStrainUtilities::CalculateLodeAngle(Geo::PrincipalStresses(principal_stresses)));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMohrCoulombShearCapacityZeroStress, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const Vector   stress_vector  = ZeroVector(4);
    constexpr auto cohesion       = 2.0;
    constexpr auto friction_angle = 0.0;
    KRATOS_EXPECT_DOUBLE_EQ(0.0, StressStrainUtilities::CalculateMohrCoulombShearCapacity(
                                     stress_vector, cohesion, friction_angle));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMohrCoulombShearCapacityZeroQMCResultsIn1, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const Vector   stress_vector  = ZeroVector(4);
    constexpr auto cohesion       = 0.0;
    constexpr auto friction_angle = 0.0;
    KRATOS_EXPECT_DOUBLE_EQ(1.0, StressStrainUtilities::CalculateMohrCoulombShearCapacity(
                                     stress_vector, cohesion, friction_angle));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMohrCoulombShearCapacityHydrostatic, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto     stress_vector = UblasUtilities::CreateVector({-2.0, -2.0, -2.0, 0.0});
    constexpr auto cohesion      = 0.0;
    constexpr auto friction_angle_in_radians = MathUtils<>::DegreesToRadians(90.0);
    KRATOS_EXPECT_DOUBLE_EQ(0.0, StressStrainUtilities::CalculateMohrCoulombShearCapacity(
                                     stress_vector, cohesion, friction_angle_in_radians));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMohrCoulombShearCapacityShearOnly, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto     stress_vector  = UblasUtilities::CreateVector({-2.0, 0.0, 2.0, 0.0});
    constexpr auto cohesion       = 2.0;
    constexpr auto friction_angle = 0.0;
    KRATOS_EXPECT_DOUBLE_EQ(1.0, StressStrainUtilities::CalculateMohrCoulombShearCapacity(
                                     stress_vector, cohesion, friction_angle));
}

KRATOS_TEST_CASE_IN_SUITE(CalculateMohrCoulombShearCapacityThrowsWhenPhiIsOutOfBounds, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto     stress_vector             = UblasUtilities::CreateVector({-2.0, 0.0, 2.0, 0.0});
    constexpr auto cohesion                  = 2.0;
    auto           friction_angle_in_radians = MathUtils<>::DegreesToRadians(-0.0001);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        StressStrainUtilities::CalculateMohrCoulombShearCapacity(stress_vector, cohesion, friction_angle_in_radians),
        "Friction angle must be in the range [0, 90] (degrees) : -0.0001");
    friction_angle_in_radians = MathUtils<>::DegreesToRadians(90.0001);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        StressStrainUtilities::CalculateMohrCoulombShearCapacity(stress_vector, cohesion, friction_angle_in_radians),
        "Friction angle must be in the range [0, 90] (degrees) : 90.0001");
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMohrCoulombPressureCapacityZeroStress, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Vector         stress_vector  = ZeroVector(4);
    constexpr auto cohesion       = 2.0;
    constexpr auto friction_angle = 0.0;
    KRATOS_EXPECT_DOUBLE_EQ(0.0, StressStrainUtilities::CalculateMohrCoulombPressureCapacity(
                                     stress_vector, cohesion, friction_angle));
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateMohrCoulombPressureCapacityShearOnly, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto     stress_vector  = UblasUtilities::CreateVector({-2.0, 0.0, 2.0, 0.0});
    const auto     cohesion       = std::sqrt(2.0 * 2.0 * 3.0);
    constexpr auto friction_angle = MathUtils<>::DegreesToRadians(30.0);
    KRATOS_EXPECT_NEAR(3. * std::sin(friction_angle),
                       StressStrainUtilities::CalculateMohrCoulombPressureCapacity(
                           stress_vector, cohesion, friction_angle),
                       Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateCauchyStrain, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto B = UblasUtilities::CreateMatrix({{1.0, 2.0, 3.0, 4.0, 5.0},
                                                 {1.1, 1.2, 1.3, 1.4, 1.5},
                                                 {1.0, 0.9, 0.8, 0.7, 0.6},
                                                 {0.0, 1.0, 2.0, 3.0, 4.0},
                                                 {5.0, 4.0, 3.0, 2.0, 1.0}});

    const auto displacements = UblasUtilities::CreateVector({0.01, 0.02, 0.03, 0.04, 0.05});

    const auto strain = StressStrainUtilities::CalculateCauchyStrain(B, displacements);

    const auto expected_strain = UblasUtilities::CreateVector({0.55, 0.205, 0.11, 0.4, 0.35});

    KRATOS_EXPECT_VECTOR_NEAR(strain, expected_strain, Defaults::absolute_tolerance)
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculateStrains, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto B = UblasUtilities::CreateMatrix(
        {{1.0, 2.0, 3.0, 4.0}, {1.1, 1.2, 1.3, 1.4}, {1.0, 0.9, 0.8, 0.7}, {0.0, 1.0, 2.0, 3.0}});

    const auto displacements = UblasUtilities::CreateVector({0.01, 0.02, 0.03, 0.04});

    bool        use_hencky_strain = false;
    std::size_t voigt_size        = 4;

    std::vector<Matrix> Bs;
    Bs.push_back(B);
    Bs.push_back(B);

    std::vector<Matrix> deformation_gradients;
    Matrix              deformation_gradient = std::numbers::sqrt3 * IdentityMatrix(3);
    deformation_gradients.push_back(deformation_gradient);
    deformation_gradients.push_back(deformation_gradient);

    auto strains = StressStrainUtilities::CalculateStrains(deformation_gradients, Bs, displacements,
                                                           use_hencky_strain, voigt_size);
    auto expected_strain = UblasUtilities::CreateVector({0.3, 0.13, 0.08, 0.2});
    std::vector<Vector> expected_strains;
    expected_strains.push_back(expected_strain);
    expected_strains.push_back(expected_strain);

    for (size_t i = 0; i < strains.size(); ++i)
        KRATOS_EXPECT_VECTOR_NEAR(strains[i], expected_strains[i], Defaults::absolute_tolerance)

    use_hencky_strain = true;
    strains = StressStrainUtilities::CalculateStrains(deformation_gradients, Bs, displacements,
                                                      use_hencky_strain, voigt_size);

    expected_strain = UblasUtilities::CreateVector({0.549306, 0.549306, 0.549306, 0});
    expected_strains.clear();
    expected_strains.push_back(expected_strain);
    expected_strains.push_back(expected_strain);

    for (size_t i = 0; i < strains.size(); ++i)
        KRATOS_EXPECT_VECTOR_NEAR(strains[i], expected_strains[i], 1.E-6)
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculatePrincipalStresses, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto cauchy_stresses = UblasUtilities::CreateVector({80.0, 50.0, 20.0, 40.0, 35.0, 45.0});

    // Act
    Vector actual_principal_stresses;
    Matrix actual_rotation_matrix;
    StressStrainUtilities::CalculatePrincipalStresses(cauchy_stresses, actual_principal_stresses,
                                                      actual_rotation_matrix);

    // Assert
    const auto expected_principal_stresses =
        UblasUtilities::CreateVector({135.736961146391, 22.5224297324582, -8.25939087884923});
    KRATOS_EXPECT_VECTOR_NEAR(actual_principal_stresses, expected_principal_stresses, Defaults::absolute_tolerance)

    const auto expected_rotation_matrix =
        UblasUtilities::CreateMatrix({{0.7304344631839778, -0.6094259674898185, -0.3083269127764114},
                                      {0.5210391553001751, 0.7890961797761399, -0.3253389274384210},
                                      {0.4415695796102967, 0.0769883706270019, 0.8939178357941993}});
    KRATOS_EXPECT_MATRIX_NEAR(actual_rotation_matrix, expected_rotation_matrix, Defaults::absolute_tolerance)
}

KRATOS_TEST_CASE_IN_SUITE(CheckCalculatePrincipalStressesAndRotationMatrix, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto cauchy_stresses = UblasUtilities::CreateVector({80.0, 50.0, 20.0, 40.0, 35.0, 45.0});

    // Act
    const auto& [actual_principal_stresses, actual_rotation_matrix] =
        StressStrainUtilities::CalculatePrincipalStressesAndRotationMatrix(cauchy_stresses);

    // Assert
    const auto expected_principal_stresses =
        Geo::PrincipalStresses{135.736961146391, 22.5224297324582, -8.25939087884923};
    KRATOS_EXPECT_VECTOR_NEAR(actual_principal_stresses.Values(),
                              expected_principal_stresses.Values(), Defaults::absolute_tolerance)

    const auto expected_rotation_matrix =
        UblasUtilities::CreateMatrix({{0.7304344631839778, -0.6094259674898185, -0.3083269127764114},
                                      {0.5210391553001751, 0.7890961797761399, -0.3253389274384210},
                                      {0.4415695796102967, 0.0769883706270019, 0.8939178357941993}});
    KRATOS_EXPECT_MATRIX_NEAR(actual_rotation_matrix, expected_rotation_matrix, Defaults::absolute_tolerance)
}

KRATOS_TEST_CASE_IN_SUITE(CalculateLodeAngle_IsIndependentOfPrincipalStressOrder, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Sorted principal stress state: (30 + 10*sqrt(2), 30 + 5*(sqrt(6) - sqrt(2)), 30 - 5*(sqrt(6) + sqrt(2))) -> theta = 15 degrees
    auto values = std::array{30.0 - 5.0 * (std::sqrt(6.0) + std::sqrt(2.0)),
                             30.0 + 5.0 * (std::sqrt(6.0) - std::sqrt(2.0)), 30.0 + 10.0 * std::sqrt(2.0)};
    std::sort(values.begin(), values.end());
    const auto expected_p_q_theta = Geo::PQTheta{30.0, 30.0, MathUtils<>::DegreesToRadians(15.0)};

    do {
        // This principal stress setup will fail and the test will become obsolete when we have made sure that Geo::PrincipalStresses are always sorted in descending order.
        const auto principal_stresses = Geo::PrincipalStresses{values[0], values[1], values[2]};

        KRATOS_EXPECT_NEAR(StressStrainUtilities::CalculateLodeAngle(principal_stresses),
                           expected_p_q_theta.Theta(), Defaults::absolute_tolerance);
        KRATOS_EXPECT_VECTOR_NEAR(
            StressStrainUtilities::TransformPrincipalStressesToPQTheta(principal_stresses).Values(),
            expected_p_q_theta.Values(), Defaults::absolute_tolerance)
    } while (std::next_permutation(values.begin(), values.end()));
}

KRATOS_TEST_CASE_IN_SUITE(TransformPQThetaToPrincipalStresses_ReturnsDescendingStresses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto p_q_theta = Geo::PQTheta{30.0, 30.0, MathUtils<>::DegreesToRadians(15.0)};

    const auto expected_principal_stress = Geo::PrincipalStresses{
        30.0 + 10.0 * std::sqrt(2.0), 30.0 + 5.0 * (std::sqrt(6.0) - std::sqrt(2.0)),
        30.0 - 5.0 * (std::sqrt(6.0) + std::sqrt(2.0))};

    const auto actual_principal_stress = StressStrainUtilities::TransformPQThetaToPrincipalStresses(p_q_theta);

    KRATOS_EXPECT_VECTOR_NEAR(actual_principal_stress.Values(), expected_principal_stress.Values(),
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_GE(actual_principal_stress.Values()[0], actual_principal_stress.Values()[1]);
    KRATOS_EXPECT_GE(actual_principal_stress.Values()[1], actual_principal_stress.Values()[2]);

    // This unsorted Geo::PrincipalStresses setup will fail an the test obsolete when we have made sure that the Geo::PrincipalStresses are always sorted in descending order.
    const auto unsorted_principal_stress = Geo::PrincipalStresses{
        expected_principal_stress.Values()[2], expected_principal_stress.Values()[0],
        expected_principal_stress.Values()[1]};
    const auto round_trip_principal_stress = StressStrainUtilities::TransformPQThetaToPrincipalStresses(
        StressStrainUtilities::TransformPrincipalStressesToPQTheta(unsorted_principal_stress));

    KRATOS_EXPECT_VECTOR_NEAR(round_trip_principal_stress.Values(),
                              expected_principal_stress.Values(), Defaults::absolute_tolerance);
}

struct PrincipalStressesToPQThetaTestData {
    Geo::PrincipalStresses PrincipalStresses;
    Geo::PQTheta           ExpectedPQTheta;
};

class ParameterizedPrincipalStressesToPQThetaTest : public ::testing::TestWithParam<PrincipalStressesToPQThetaTestData>
{
};

TEST_P(ParameterizedPrincipalStressesToPQThetaTest, CheckTransformPrincipalStressesToPQThetaAndBack)
{
    const auto& [principal_stresses, expected_p_q_theta] = GetParam();

    const auto p_q_theta = StressStrainUtilities::TransformPrincipalStressesToPQTheta(principal_stresses);

    KRATOS_EXPECT_VECTOR_NEAR(p_q_theta.Values(), expected_p_q_theta.Values(), Defaults::absolute_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(ScaledPQTheta(p_q_theta).Values(),
                                       ScaledPQTheta(expected_p_q_theta).Values(), Defaults::relative_tolerance)

    const auto back_computed_principal_stresses =
        StressStrainUtilities::TransformPQThetaToPrincipalStresses(p_q_theta);

    KRATOS_EXPECT_VECTOR_NEAR(back_computed_principal_stresses.Values(),
                              principal_stresses.Values(), Defaults::absolute_tolerance)
    const auto scaled_principal_stresses = ScaledPrincipalStresses(principal_stresses);
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(ScaledPrincipalStresses(back_computed_principal_stresses).Values(),
                                       scaled_principal_stresses.Values(), Defaults::relative_tolerance);

    // Independently check the inverse against the prescribed PQTheta state.
    const auto expected_state_principal_stresses =
        StressStrainUtilities::TransformPQThetaToPrincipalStresses(expected_p_q_theta);

    KRATOS_EXPECT_VECTOR_NEAR(expected_state_principal_stresses.Values(),
                              principal_stresses.Values(), Defaults::absolute_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(ScaledPrincipalStresses(expected_state_principal_stresses).Values(),
                                       scaled_principal_stresses.Values(), Defaults::relative_tolerance)
}

INSTANTIATE_TEST_SUITE_P(
    KratosGeoMechanicsFastSuiteWithoutKernel,
    ParameterizedPrincipalStressesToPQThetaTest,
    ::testing::Values(
        PrincipalStressesToPQThetaTestData{{30.0, 20.0, 10.0}, {20.0, std::sqrt(300.0), 0.0}},

        // Sigma1 > sigma2 = sigma3: theta = -30 degrees.
        PrincipalStressesToPQThetaTestData{{40.0, 10.0, 10.0}, {20.0, 30.0, MathUtils<>::DegreesToRadians(-30.0)}},
        PrincipalStressesToPQThetaTestData{{-10.0, -40.0, -40.0},
                                           {-30.0, 30.0, MathUtils<>::DegreesToRadians(-30.0)}},
        PrincipalStressesToPQThetaTestData{{20.0, -10.0, -10.0}, {0.0, 30.0, MathUtils<>::DegreesToRadians(-30.0)}},

        // Sigma1 = sigma2 > sigma3: theta = +30 degrees.
        PrincipalStressesToPQThetaTestData{{40.0, 40.0, 10.0}, {30.0, 30.0, MathUtils<>::DegreesToRadians(30.0)}},
        PrincipalStressesToPQThetaTestData{{-10.0, -10.0, -40.0},
                                           {-20.0, 30.0, MathUtils<>::DegreesToRadians(30.0)}},
        PrincipalStressesToPQThetaTestData{{10.0, 10.0, -20.0}, {0.0, 30.0, MathUtils<>::DegreesToRadians(30.0)}},

        // Theta = 15 degrees, Q = 30: positive, negative, and mixed stresses.
        PrincipalStressesToPQThetaTestData{
            {30.0 + 10.0 * std::sqrt(2.0), 30.0 + 5.0 * (std::sqrt(6.0) - std::sqrt(2.0)),
             30.0 - 5.0 * (std::sqrt(6.0) + std::sqrt(2.0))},
            {30.0, 30.0, MathUtils<>::DegreesToRadians(15.0)}},
        PrincipalStressesToPQThetaTestData{
            {-30.0 + 10.0 * std::sqrt(2.0), -30.0 + 5.0 * (std::sqrt(6.0) - std::sqrt(2.0)),
             -30.0 - 5.0 * (std::sqrt(6.0) + std::sqrt(2.0))},
            {-30.0, 30.0, MathUtils<>::DegreesToRadians(15.0)}},
        PrincipalStressesToPQThetaTestData{{10.0 * std::sqrt(2.0), 5.0 * (std::sqrt(6.0) - std::sqrt(2.0)),
                                            -5.0 * (std::sqrt(6.0) + std::sqrt(2.0))},
                                           {0.0, 30.0, MathUtils<>::DegreesToRadians(15.0)}},

        // Hydrostatic: positive, negative, and zero.
        PrincipalStressesToPQThetaTestData{{10.0, 10.0, 10.0}, {10.0, 0.0, 0.0}},
        PrincipalStressesToPQThetaTestData{{-10.0, -10.0, -10.0}, {-10.0, 0.0, 0.0}},
        PrincipalStressesToPQThetaTestData{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},

        // Numerical edge cases: very small values
        PrincipalStressesToPQThetaTestData{{4.0e-109, 1.0e-109, 1.0e-109},
                                           {2.0e-109, 3.0e-109, MathUtils<>::DegreesToRadians(-30.0)}},
        PrincipalStressesToPQThetaTestData{{4.0e-109, 4.0e-109, 1.0e-109},
                                           {3.0e-109, 3.0e-109, MathUtils<>::DegreesToRadians(30.0)}}));

} // namespace Kratos::Testing
