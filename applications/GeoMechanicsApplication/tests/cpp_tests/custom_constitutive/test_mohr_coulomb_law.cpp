// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Gennady Markelov
//                   Mohamed Nabi
//

#include "custom_constitutive/mohr_coulomb_law.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/registration_utilities.hpp"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/test_utilities.h"

using namespace Kratos;
using namespace std::string_literals;

namespace Kratos::Testing
{
Vector CalculateMappedStressVector(Vector&                      rCauchyStressVector,
                                   ConstitutiveLaw::Parameters& rParameters,
                                   MohrCoulombLaw&              rLaw)
{
    Vector strain_vector = ZeroVector(4);
    rParameters.SetStrainVector(strain_vector);
    rParameters.SetStressVector(rCauchyStressVector);
    rParameters.Set(ConstitutiveLaw::COMPUTE_STRESS);

    const auto dummy_process_info = ProcessInfo{};
    rLaw.SetValue(CAUCHY_STRESS_VECTOR, rCauchyStressVector, dummy_process_info);
    rLaw.FinalizeMaterialResponseCauchy(rParameters);
    rLaw.CalculateMaterialResponseCauchy(rParameters);

    Vector result;
    rLaw.GetValue(CAUCHY_STRESS_VECTOR, result);
    return result;
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombLaw_Clone, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto original_law = MohrCoulombLaw(std::make_unique<PlaneStrain>());

    // Act
    auto p_cloned_law = original_law.Clone();

    // Assert
    KRATOS_EXPECT_NE(p_cloned_law.get(), nullptr);
    KRATOS_EXPECT_NE(p_cloned_law.get(), &original_law);
    KRATOS_EXPECT_NE(dynamic_cast<const MohrCoulombLaw*>(p_cloned_law.get()), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombLaw_Check, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto                        law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    ConstitutiveLaw::Parameters parameters;
    Properties                  properties(3);
    parameters.SetMaterialProperties(properties);
    const auto element_geometry = Geometry<Node>{};
    const auto process_info     = ProcessInfo{};

    // Act & Assert
    properties.SetValue(GEO_COHESION, 1.0);
    properties.SetValue(GEO_FRICTION_ANGLE, 30.0);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info),
        "YOUNG_MODULUS does not exist in the property with Id 3.")
    properties.SetValue(YOUNG_MODULUS, -1.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "YOUNG_MODULUS in the property with Id 3 has an invalid value: -1 is out of the range [0, -).")
    properties.SetValue(YOUNG_MODULUS, 1.0);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info),
        "POISSON_RATIO does not exist in the property with Id 3.")
    properties.SetValue(POISSON_RATIO, -0.5);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "POISSON_RATIO in the property with Id 3 has an invalid value: -0.5 is out of the range [0, 0.5].")
    properties.SetValue(POISSON_RATIO, 1.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), " POISSON_RATIO in the property with Id 3 has an invalid value: 1 is out of the range [0, 0.5].")
    properties.SetValue(POISSON_RATIO, 0.3);

    KRATOS_EXPECT_EQ(law.Check(properties, element_geometry, process_info), 0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info),
        "GEO_TENSILE_STRENGTH does not exist in the property with Id 3.")
    properties.SetValue(GEO_TENSILE_STRENGTH, -1.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "GEO_TENSILE_STRENGTH in the property with Id 3 has an invalid value: -1 is out of the range [0, 1.73205].")
    properties.SetValue(GEO_TENSILE_STRENGTH, 2.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "GEO_TENSILE_STRENGTH in the property with Id 3 has an invalid value: 2 is out of the range [0, 1.73205].")
    properties.SetValue(GEO_TENSILE_STRENGTH, 1.0);

    properties.SetValue(GEO_MAX_RELATIVE_OVERSHOOT, 0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "GEO_MAX_RELATIVE_OVERSHOOT in the property with Id 3 has an invalid value: 0 is out of the range (0, 1].")
    properties.SetValue(GEO_MAX_RELATIVE_OVERSHOOT, 2.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "GEO_MAX_RELATIVE_OVERSHOOT in the property with Id 3 has an invalid value: 2 is out of the range (0, 1].")
    properties.SetValue(GEO_MAX_RELATIVE_OVERSHOOT, 0.1);

    properties.SetValue(GEO_MAX_NUMBER_OF_SUB_STEPS, 0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "GEO_MAX_NUMBER_OF_SUB_STEPS in the property with Id 3 has an invalid value: 0 is out of the range [1, 2.14748e+09].")
    properties.SetValue(GEO_MAX_NUMBER_OF_SUB_STEPS, 100);

    KRATOS_EXPECT_EQ(law.Check(properties, element_geometry, process_info), 0);

    properties.SetValue(GEO_YOUNGS_MODULUS_FORMULATION, "SCHANZ_VERMEER"s);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info),
        "GEO_PRESSURE_REFERENCE does not exist in the parameters of material with Id 3.");
    properties.SetValue(GEO_PRESSURE_REFERENCE, 100.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info),
        "GEO_STRESS_DEPENDENCY_EXPONENT does not exist in the parameters of material with Id 3.");
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.5);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        [[maybe_unused]] const auto unused = law.Check(properties, element_geometry, process_info), "GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS does not exist in the parameters of material with Id 3.");
    properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -1.0);
    KRATOS_EXPECT_EQ(law.Check(properties, element_geometry, process_info), 0);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtElasticZone,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    auto cauchy_stress_vector = UblasUtilities::CreateVector({6.0, 0.0, -10.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    auto expected_cauchy_stress_vector = UblasUtilities::CreateVector({6.0, 0.0, -10.0, 0.0});
    KRATOS_EXPECT_VECTOR_EQ(resulting_cauchy_stress_vector, expected_cauchy_stress_vector);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::ELASTIC));

    // Act
    cauchy_stress_vector = UblasUtilities::CreateVector({8.0, 6.0, 4.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    expected_cauchy_stress_vector = UblasUtilities::CreateVector({8.0, 6.0, 4.0, 0.0});
    KRATOS_EXPECT_VECTOR_EQ(resulting_cauchy_stress_vector, expected_cauchy_stress_vector);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::ELASTIC));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtRegularFailureZone,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.25);
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    auto cauchy_stress_vector = UblasUtilities::CreateVector({8.0, 0.0, -12.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    auto expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({7.338673315592010089, 0.0, -11.338673315592010089, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::MOHR_COULOMB_FAILURE));

    // Act
    cauchy_stress_vector = UblasUtilities::CreateVector({12.0, 0.0, -16.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({7.338673315592010089, 0.0, -11.338673315592010089, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::MOHR_COULOMB_FAILURE));

    // Act
    // LOWEST_PRINCIPAL_STRESSES as averaging type
    cauchy_stress_vector = UblasUtilities::CreateVector({12.0, 10.0, -16.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({7.806379130008, 7.806379130008, -9.61275826001616129, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::MOHR_COULOMB_FAILURE));

    // Act
    // HIGHEST_PRINCIPAL_STRESSES as averaging type
    cauchy_stress_vector = UblasUtilities::CreateVector({12.0, -12.0, -16.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({7.259759295835, -11.6298796479175, -11.6298796479175, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::MOHR_COULOMB_FAILURE));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtCornerReturnZone,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.25);
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    // The following stress vector will exercise the "no averaging" type
    auto cauchy_stress_vector = UblasUtilities::CreateVector({18.0, 8.0, -2.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    auto expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({10.0, 6.12052019550083, -1.5179192179966735, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_MOHR_COULOMB_CORNER));

    // Act
    // The following stress vector will exercise the "lowest averaging" type
    cauchy_stress_vector = UblasUtilities::CreateVector({24.0, 22.0, -8.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    expected_cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 10.0, -1.5179192179966735, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_MOHR_COULOMB_CORNER));

    // Act
    // The following stress vector will exercise the "highest averaging" type
    cauchy_stress_vector = UblasUtilities::CreateVector({24.0, -6.0, -8.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({8.48187256360842, -7.12007108043552, -7.12007108043552, 0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::MOHR_COULOMB_FAILURE));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtTensionCutoffReturnZone,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    auto cauchy_stress_vector          = UblasUtilities::CreateVector({12.0, 9.0, 8.0, 0.0});
    auto expected_cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 9.0, 8.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_CUT_OFF));

    // Act
    cauchy_stress_vector = UblasUtilities::CreateVector({14.0, 9.0, 6.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    expected_cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 9.0, 6.0, 0.0});
    // Assert
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_CUT_OFF));

    // Act
    cauchy_stress_vector = UblasUtilities::CreateVector({14.0, 12.0, 6.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    expected_cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 10.0, 6.0, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_CUT_OFF));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtTensionApexReturnZone,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    auto cauchy_stress_vector = UblasUtilities::CreateVector({19.0, 12.0, 11.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 10.0, 10.0, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_APEX));

    // Act, slightly different start stress, projecting to tension cut-off ending in same point.
    cauchy_stress_vector = UblasUtilities::CreateVector({11.5, 10.0, 10.5, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    // Assert
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_CUT_OFF));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyWithLargeTensileStrength,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 20.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    auto cauchy_stress_vector = UblasUtilities::CreateVector({22.0, 20.0, 18.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    const auto expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({14.2814800674211450, 14.2814800674211450, 14.2814800674211450, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_Serialization, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto p_law =
        std::unique_ptr<ConstitutiveLaw>{std::make_unique<MohrCoulombLaw>(std::make_unique<PlaneStrain>())};
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    p_law->InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    auto   cauchy_stress_vector = UblasUtilities::CreateVector({6.0, 0.0, -10.0, 0.0});
    Vector strain_vector        = ZeroVector(4);
    parameters.SetStrainVector(strain_vector);
    parameters.SetStressVector(cauchy_stress_vector);
    const auto dummy_process_info = ProcessInfo{};
    p_law->SetValue(CAUCHY_STRESS_VECTOR, cauchy_stress_vector, dummy_process_info);
    p_law->InitializeMaterialResponseCauchy(parameters);
    p_law->CalculateMaterialResponseCauchy(parameters);

    Vector calculated_cauchy_stress_vector;
    p_law->GetValue(CAUCHY_STRESS_VECTOR, calculated_cauchy_stress_vector);

    const auto scoped_registration = ScopedSerializerRegistration{
        std::make_pair("PlaneStrain"s, PlaneStrain{}), std::make_pair("MohrCoulombLaw"s, MohrCoulombLaw{})};
    auto serializer = StreamSerializer{};

    ConstitutiveLaw::Parameters parameters_to_be_ignored;
    Vector                      any_cauchy_stress_vector = ZeroVector(4);
    Vector                      any_strain_vector        = UnitVector(4);
    parameters_to_be_ignored.SetStrainVector(any_cauchy_stress_vector);
    parameters_to_be_ignored.SetStressVector(any_strain_vector);

    // Act
    serializer.save("test_tag"s, p_law);
    auto p_loaded_law = std::unique_ptr<ConstitutiveLaw>();
    serializer.load("test_tag"s, p_loaded_law);

    // Assert
    Vector loaded_calculated_cauchy_stress_vector;
    p_loaded_law->GetValue(CAUCHY_STRESS_VECTOR, loaded_calculated_cauchy_stress_vector);
    KRATOS_EXPECT_VECTOR_EQ(loaded_calculated_cauchy_stress_vector, calculated_cauchy_stress_vector);

    p_loaded_law->InitializeMaterialResponseCauchy(parameters_to_be_ignored);
    p_loaded_law->CalculateMaterialResponseCauchy(parameters);
    p_loaded_law->GetValue(CAUCHY_STRESS_VECTOR, loaded_calculated_cauchy_stress_vector);
    KRATOS_EXPECT_VECTOR_EQ(loaded_calculated_cauchy_stress_vector, calculated_cauchy_stress_vector);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateConstitutiveMatrix, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(YOUNG_MODULUS, 1.0e8);
    properties.SetValue(POISSON_RATIO, 0.3);
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    Vector strain_vector = ZeroVector(4);
    parameters.SetStrainVector(strain_vector);
    Vector stress_vector = ZeroVector(4);
    parameters.SetStressVector(stress_vector);
    Matrix constitutive_matrix = ZeroMatrix(4, 4);
    parameters.SetConstitutiveMatrix(constitutive_matrix);

    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    law.InitializeMaterialResponseCauchy(parameters);
    law.CalculateMaterialResponseCauchy(parameters);

    // Assert
    auto expected_constitutive_matrix = UblasUtilities::CreateMatrix({{1.35E8, 5.77E7, 5.77E7, 0.},
                                                                      {5.77E7, 1.35E8, 5.77E7, 0.},
                                                                      {5.77E7, 5.77E7, 1.35E8, 0.},
                                                                      {0., 0., 0., 3.85E7}});
    KRATOS_EXPECT_MATRIX_NEAR(constitutive_matrix, expected_constitutive_matrix, 1.E6);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_SchanzVermeerElasticResponseAndState,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    KRATOS_REGISTER_VARIABLE(YOUNG_MODULUS)
    KRATOS_REGISTER_VARIABLE(POISSON_RATIO)
    KRATOS_REGISTER_VARIABLE(GEO_YOUNGS_MODULUS_FORMULATION)
    KRATOS_REGISTER_VARIABLE(GEO_PRESSURE_REFERENCE)
    KRATOS_REGISTER_VARIABLE(GEO_STRESS_DEPENDENCY_EXPONENT)

    const auto scoped_registration =
        ScopedSerializerRegistration{std::make_pair("PlaneStrain"s, PlaneStrain{}),
                                     std::make_pair("ThreeDimensional"s, ThreeDimensional{}),
                                     std::make_pair("MohrCoulombLaw"s, MohrCoulombLaw{})};

    for (const auto strain_size : {std::size_t{4}, std::size_t{6}}) {
        std::unique_ptr<ConstitutiveLawDimension> p_dimension = std::make_unique<PlaneStrain>();
        if (strain_size == 6) p_dimension = std::make_unique<ThreeDimensional>();
        auto law = MohrCoulombLaw(std::move(p_dimension));

        Properties properties;
        properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
        properties.SetValue(YOUNG_MODULUS, 1000.0);
        properties.SetValue(POISSON_RATIO, 0.0);
        properties.SetValue(GEO_FRICTION_ANGLE, 45.0);
        properties.SetValue(GEO_COHESION, 100.0);
        properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
        properties.SetValue(GEO_YOUNGS_MODULUS_FORMULATION, "SCHANZ_VERMEER"s);
        properties.SetValue(GEO_PRESSURE_REFERENCE, 100.0);
        properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 1.0);

        Vector strain_vector = ZeroVector(strain_size);
        Vector stress_vector = ZeroVector(strain_size);
        std::fill_n(stress_vector.begin(), 3, -300.0);
        Matrix                      constitutive_matrix;
        ConstitutiveLaw::Parameters parameters;
        parameters.SetMaterialProperties(properties);
        parameters.SetStrainVector(strain_vector);
        parameters.SetStressVector(stress_vector);
        parameters.SetConstitutiveMatrix(constitutive_matrix);
        parameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
        parameters.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
        law.InitializeMaterial(properties, Geometry<Node>{}, Vector{});
        law.InitializeMaterialResponseCauchy(parameters);

        Vector expected_stress = ZeroVector(strain_size);
        Matrix expected_matrix = ZeroMatrix(strain_size, strain_size);
        for (std::size_t component = 0; component < strain_size; ++component) {
            expected_matrix(component, component) = component < 3 ? 2000.0 : 1000.0;
            if (component < 3) {
                strain_vector[component]   = -0.001;
                expected_stress[component] = -302.0;
            }
        }

        law.CalculateMaterialResponseCauchy(parameters);
        KRATOS_EXPECT_VECTOR_NEAR(stress_vector, expected_stress, Defaults::absolute_tolerance);
        KRATOS_EXPECT_MATRIX_NEAR(constitutive_matrix, expected_matrix, Defaults::absolute_tolerance);
        law.CalculateMaterialResponseCauchy(parameters);
        KRATOS_EXPECT_VECTOR_NEAR(stress_vector, expected_stress, Defaults::absolute_tolerance);
        law.FinalizeMaterialResponseCauchy(parameters);

        auto p_cloned_law = law.Clone();
        auto serializer   = StreamSerializer{};
        serializer.save("law"s, p_cloned_law);
        ConstitutiveLaw::Pointer p_loaded_law;
        serializer.load("law"s, p_loaded_law);

        for (std::size_t component = 0; component < strain_size; ++component) {
            expected_matrix(component, component) = component < 3 ? 2010.0 : 1005.0;
            if (component < 3) {
                strain_vector[component]   = -0.002;
                expected_stress[component] = -304.01;
            }
        }
        for (auto* p_law : {static_cast<ConstitutiveLaw*>(&law), p_cloned_law.get(), p_loaded_law.get()}) {
            stress_vector = ZeroVector(strain_size);
            p_law->InitializeMaterialResponseCauchy(parameters);
            p_law->CalculateMaterialResponseCauchy(parameters);
            KRATOS_EXPECT_VECTOR_NEAR(stress_vector, expected_stress, Defaults::absolute_tolerance);
            KRATOS_EXPECT_MATRIX_NEAR(constitutive_matrix, expected_matrix, Defaults::absolute_tolerance);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_WorkingSpaceDimensionDependsOnConstitutiveLawDimension,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<PlaneStrain>()}.WorkingSpaceDimension(), 2);
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.WorkingSpaceDimension(), 3);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_StressMeasureIsAlwaysCauchy, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<PlaneStrain>()}.GetStressMeasure(),
                     ConstitutiveLaw::StressMeasure_Cauchy);
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.GetStressMeasure(),
                     ConstitutiveLaw::StressMeasure_Cauchy);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_StrainSizeDependsOnConstitutiveLawDimension,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<PlaneStrain>()}.GetStrainSize(), 4);
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.GetStrainSize(), 6);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_StrainMeasureIsAlwaysInfinitesimal,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<PlaneStrain>()}.GetStrainMeasure(),
                     ConstitutiveLaw::StrainMeasure_Infinitesimal);
    KRATOS_EXPECT_EQ(MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.GetStrainMeasure(),
                     ConstitutiveLaw::StrainMeasure_Infinitesimal);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_HasIncrementalFormulation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    EXPECT_TRUE(MohrCoulombLaw{std::make_unique<PlaneStrain>()}.IsIncremental());
    EXPECT_TRUE(MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.IsIncremental());
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_RequiresInitializeMaterialResponse,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    EXPECT_TRUE(MohrCoulombLaw{std::make_unique<PlaneStrain>()}.RequiresInitializeMaterialResponse());
    EXPECT_TRUE(MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.RequiresInitializeMaterialResponse());
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_GetPlaneStrainLawFeatures, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange & act
    ConstitutiveLaw::Features features;
    MohrCoulombLaw{std::make_unique<PlaneStrain>()}.GetLawFeatures(features);

    // Assert
    KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::INFINITESIMAL_STRAINS))
    KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::ISOTROPIC))
    KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::PLANE_STRAIN_LAW))
    KRATOS_EXPECT_EQ(features.GetStrainMeasures().front(), ConstitutiveLaw::StrainMeasure_Infinitesimal);
    KRATOS_EXPECT_EQ(features.GetStrainSize(), 4);
    KRATOS_EXPECT_EQ(features.GetSpaceDimension(), 2);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_Get3DLawFeatures, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange & act
    ConstitutiveLaw::Features features;
    MohrCoulombLaw{std::make_unique<ThreeDimensional>()}.GetLawFeatures(features);

    // Assert
    KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::INFINITESIMAL_STRAINS))
    KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::ISOTROPIC))
    KRATOS_EXPECT_TRUE(features.GetOptions().Is(ConstitutiveLaw::THREE_DIMENSIONAL_LAW))
    KRATOS_EXPECT_EQ(features.GetStrainMeasures().front(), ConstitutiveLaw::StrainMeasure_Infinitesimal);
    KRATOS_EXPECT_EQ(features.GetStrainSize(), 6);
    KRATOS_EXPECT_EQ(features.GetSpaceDimension(), 3);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtElasticZoneInterface,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    auto cauchy_stress_vector = UblasUtilities::CreateVector({-6.0, 0.0, 0.0, 8.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, cauchy_stress_vector, Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::ELASTIC));

    cauchy_stress_vector = UblasUtilities::CreateVector({8.0, 0.0, 0.0, 3.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, cauchy_stress_vector, Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::ELASTIC));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtRegularFailureZoneInterface,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    auto cauchy_stress_vector = UblasUtilities::CreateVector({-6.0, 0.0, 0.0, 18.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    const auto expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({-4.62956382113722, -1.37043617886278, 0.0, 9.77738292682331});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtTensionCutoffReturnZoneInterface,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    auto cauchy_stress_vector = UblasUtilities::CreateVector({18.0, 0.0, 0.0, -2.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    const auto expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({9.87832130144553, -0.0978657587384199, 0.0, -1.10846522890933});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombLawWithoutTensionCutoff_TrialStressInDegeneratedTensileApexReturnZoneIsReturnedToApex,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    constexpr auto phi_in_degrees = 30.0;
    properties.SetValue(GEO_FRICTION_ANGLE, phi_in_degrees);
    constexpr auto cohesion = 10.0;
    properties.SetValue(GEO_COHESION, cohesion);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.15);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, false);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    const auto apex           = cohesion / std::tan(MathUtils<>::DegreesToRadians(phi_in_degrees));
    auto cauchy_stress_vector = UblasUtilities::CreateVector({apex + 20.0, apex + 10.0, apex, 0.0});
    const auto resulting_cauchy_stress_vector =
        CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    auto plasticity_status = 0;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);

    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector({apex, apex, apex, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_MOHR_COULOMB_CORNER));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtCornerReturnZoneWithShearComponent,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.25);
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    // The following stress vector will exercise the "highest averaging" type
    auto cauchy_stress_vector = UblasUtilities::CreateVector({18.0, 0.0, 0.0, -8.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    auto plasticity_status = 0;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);

    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector(
        {8.54534046868983, -0.0632596866864898, -1.51791921799666, -3.82604451350059});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::TENSION_MOHR_COULOMB_CORNER));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_DoesNotCalculateStressWhenComputeStressOptionIsNotSet,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.25);
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    Vector cauchy_stress_vector = ZeroVector(4);
    Vector strain_vector        = ScalarVector(4, 1.0);
    parameters.SetStrainVector(strain_vector);
    parameters.SetStressVector(cauchy_stress_vector);

    // Act
    law.CalculateMaterialResponseCauchy(parameters);
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);

    // Assert
    const Vector expected_cauchy_stress_vector = ZeroVector(4);
    KRATOS_EXPECT_VECTOR_NEAR(parameters.GetStressVector(), expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::ELASTIC));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtTensionApexReturnZoneInterface,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, -1.0);
    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    auto cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 0.0, 0.0, -2.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector({-1.0, -1.0, -1.0, 0.0});
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance * 1.0e3);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CheckInputForLinearHardeningOfFrictionSurface,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_COULOMB_HARDENING_TYPE, "Linear");
    properties.SetValue(GEO_COHESION_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({0.0}));
    properties.SetValue(GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({0.0}));
    properties.SetValue(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({1.0, 1.0}));
    properties.SetValue(GEO_FRICTION_ANGLE, 30.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    properties.SetValue(GEO_MAX_PLASTIC_ITERATIONS, 100);

    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};

    // Act and Assert
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values),
        "GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS must contain exactly 1 coefficient(s) "
        "for Coulomb hardening type 'linear'. Actual size: 2 (material 0)");

    // Arrange
    properties.SetValue(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({1.0}));

    // Act and Assert
    EXPECT_NO_THROW(law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values));
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtRegularFailureZoneWithLinearHardening,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto       law = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_COULOMB_HARDENING_TYPE, "Linear");
    properties.SetValue(GEO_FRICTION_ANGLE, 30.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.0);
    properties.SetValue(GEO_MAX_PLASTIC_ITERATIONS, 100);
    properties.SetValue(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({0.0}));
    properties.SetValue(GEO_COHESION_FUNCTION_COEFFICIENTS,
                        UblasUtilities::CreateVector({(2.5 - std::sqrt(3.0)) * 1.0e6}));
    properties.SetValue(GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({0.0}));

    ConstitutiveLaw::Parameters parameters;
    parameters.SetMaterialProperties(properties);
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    auto cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 0.0, -40.0, 0.0});
    auto resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    auto expected_cauchy_stress_vector = UblasUtilities::CreateVector({5.0, 0.0, -35.0, 0.0});
    constexpr auto tolerance           = 1.0e-8;
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector, tolerance);

    // Arrange
    properties.SetValue(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({1.0e5}));
    properties.SetValue(GEO_COHESION_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({0.0}));
    parameters.SetMaterialProperties(properties);
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 0.0, -40.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({2.780289249892, 2.780289249892, -35.5605784998, 0}); // regression values
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector, tolerance);

    // Arrange
    properties.SetValue(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({0.0}));
    properties.SetValue(GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS, UblasUtilities::CreateVector({1.0}));
    parameters.SetMaterialProperties(properties);
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act and Assert
    cauchy_stress_vector = UblasUtilities::CreateVector({10.0, 0.0, -40.0, 0.0});
    resulting_cauchy_stress_vector = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    expected_cauchy_stress_vector =
        UblasUtilities::CreateVector({1.16025403784, 0.0, -31.16025403784, 0.0}); // regression values
    KRATOS_EXPECT_VECTOR_NEAR(resulting_cauchy_stress_vector, expected_cauchy_stress_vector, tolerance);
}

struct ExponentialHardeningTestCase {
    std::string name;
    double      c_res;
    double      a_c;
    double      phi_res;
    double      a_phi;
    double      psi;
    double      psi_res;
    double      a_psi;
    Vector      expected_stress;
    double      tolerance = Defaults::absolute_tolerance;
};

class ParametrizedMohrCoulombExponentialHardening : public ::testing::TestWithParam<ExponentialHardeningTestCase>
{
};

TEST_P(ParametrizedMohrCoulombExponentialHardening,
       MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtRegularFailureZoneWithExponentialHardening)
{
    // Arrange
    const auto& r_case = GetParam();
    auto        law    = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    Properties  properties;

    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_FRICTION_ANGLE, 35.0);
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, r_case.psi);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties.SetValue(YOUNG_MODULUS, 1.0e6);
    properties.SetValue(POISSON_RATIO, 0.25);
    properties.SetValue(GEO_MAX_PLASTIC_ITERATIONS, 100);
    properties.SetValue(GEO_COULOMB_HARDENING_TYPE, "Exponential");
    properties.SetValue(GEO_COHESION_FUNCTION_COEFFICIENTS,
                        UblasUtilities::CreateVector({r_case.c_res, r_case.a_c}));
    properties.SetValue(GEO_FRICTION_ANGLE_FUNCTION_COEFFICIENTS,
                        UblasUtilities::CreateVector({r_case.phi_res, r_case.a_phi}));
    properties.SetValue(GEO_DILATANCY_ANGLE_FUNCTION_COEFFICIENTS,
                        UblasUtilities::CreateVector({r_case.psi_res, r_case.a_psi}));

    ConstitutiveLaw::Parameters parameters;
    const auto                  dummy_element_geometry      = Geometry<Node>{};
    const auto                  dummy_shape_function_values = Vector{};
    parameters.SetMaterialProperties(properties);
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    auto cauchy_stress_vector = UblasUtilities::CreateVector({8.0, 0.0, -12.0, 0.0});
    const auto calculated_result = CalculateMappedStressVector(cauchy_stress_vector, parameters, law);
    auto plasticity_status = 0;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);

    // Assert
    KRATOS_EXPECT_VECTOR_NEAR(calculated_result, r_case.expected_stress, r_case.tolerance);
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::MOHR_COULOMB_FAILURE));
}

INSTANTIATE_TEST_SUITE_P(
    KratosGeoMechanicsFastSuiteWithoutKernel,
    ParametrizedMohrCoulombExponentialHardening,
    ::testing::ValuesIn([] {
        // For E=1e6, nu=0.25 and trial stress (8,0,-12), the shear modulus G and
        // Lame's first parameter both equal 4e5. With a positive plastic multiplier l:
        // sigma = (8-G*l*(1+2*sin(psi)), -G*l*sin(psi), -12+G*l*(1-2*sin(psi))).
        // kappa = l*sqrt(3+sin(psi)^2)/3 and
        // f = 10-2*sin(phi)-G*l*(1+2*sin(phi)*sin(psi))-c*cos(phi) = 0.
        // Each exponential parameter obeys x(kappa)=x_res+(x_initial-x_res)*exp(-a_x*kappa).
        constexpr auto shear_modulus = 4.0e5;
        const auto     sin_phi       = std::sin(MathUtils<>::DegreesToRadians(35.0));
        const auto     cos_phi       = std::cos(MathUtils<>::DegreesToRadians(35.0));

        // Prescribe kappa=2e-6 and psi=0. Taking a_c=log(2)/kappa makes
        // c(kappa)=(10+c_res)/2; the yield equation then determines c_res.
        constexpr auto cohesion_kappa      = 2.0e-6;
        const auto     cohesion_multiplier = std::sqrt(3.0) * cohesion_kappa;
        const auto final_cohesion = (10.0 - 2.0 * sin_phi - shear_modulus * cohesion_multiplier) / cos_phi;

        // Prescribe phi=30 degrees and psi=0, with phi_res=10 degrees.
        // Solve f=0 for l, then choose a_phi so that phi(kappa)=30 degrees.
        const auto friction_multiplier = (10.0 - 2.0 * std::sin(MathUtils<>::DegreesToRadians(30.0)) -
                                          10.0 * std::cos(MathUtils<>::DegreesToRadians(30.0))) /
                                         shear_modulus;
        const auto friction_kappa = friction_multiplier / std::sqrt(3.0);

        // Prescribe phi=30 and psi=20 degrees, with residual angles of 10 and 5 degrees.
        // Thus exp(-a_psi*kappa)=1/2; f=0 again determines l independently.
        const auto sin_psi = std::sin(MathUtils<>::DegreesToRadians(20.0));
        const auto dilatancy_multiplier =
            friction_multiplier / (1.0 + 2.0 * std::sin(MathUtils<>::DegreesToRadians(30.0)) * sin_psi);
        const auto dilatancy_kappa = dilatancy_multiplier * std::sqrt(3.0 + sin_psi * sin_psi) / 3.0;

        return std::vector<ExponentialHardeningTestCase>{
            {"ConstantStrength", 10.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
             UblasUtilities::CreateVector({7.338673315592010089, 0.0, -11.338673315592010089, 0.0})},
            {"FrictionSoftening", 0.0, 0.0, 0.0, 15.0, 0.0, 0.0, 0.0,
             UblasUtilities::CreateVector({7.3387091532328732, 0.0, -11.338709153232873, 0.0})},
            {"AssociatedSoftening", 0.0, 0.0, 0.0, 15.0, 35.0, 0.0, 15.0,
             UblasUtilities::CreateVector({7.14358, -0.22878, -12.05869, 0.0}), 1.0e-4},
            {"CohesionSoftening", 2.0 * final_cohesion - 10.0, std::log(2.0) / cohesion_kappa, 0.0,
             0.0, 0.0, 0.0, 0.0,
             UblasUtilities::CreateVector({8.0 - shear_modulus * cohesion_multiplier, 0.0,
                                           -12.0 + shear_modulus * cohesion_multiplier, 0.0}),
             1.0e-7},
            {"FrictionSofteningWithResidual", 0.0, 0.0, 10.0,
             std::log(25.0 / 20.0) / friction_kappa, 0.0, 0.0, 0.0,
             UblasUtilities::CreateVector({8.0 - shear_modulus * friction_multiplier, 0.0,
                                           -12.0 + shear_modulus * friction_multiplier, 0.0}),
             1.0e-7},
            {"FrictionAndDilatancySofteningWithResiduals", 0.0, 0.0, 10.0,
             std::log(25.0 / 20.0) / dilatancy_kappa, 35.0, 5.0, std::log(2.0) / dilatancy_kappa,
             UblasUtilities::CreateVector(
                 {8.0 - shear_modulus * dilatancy_multiplier * (1.0 + 2.0 * sin_psi),
                  -shear_modulus * dilatancy_multiplier * sin_psi,
                  -12.0 + shear_modulus * dilatancy_multiplier * (1.0 - 2.0 * sin_psi), 0.0}),
             1.0e-7}};
    }()),
    [](const ::testing::TestParamInfo<ExponentialHardeningTestCase>& rInfo) {
        return rInfo.param.name;
    });

Vector ComputeStressVectorUsingCPhiReductionTestData(double  Cohesion,
                                                     double  FrictionAngle,
                                                     Vector& rStrainVectorFinalized,
                                                     Vector& rStressVectorFinalized,
                                                     Vector& rStrainVector)
{
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_COHESION, Cohesion);
    properties.SetValue(GEO_FRICTION_ANGLE, FrictionAngle);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 1000.0);
    properties.SetValue(YOUNG_MODULUS, 30.0e6);
    properties.SetValue(POISSON_RATIO, 0.2);

    auto law = MohrCoulombLaw(std::make_unique<PlaneStrain>());

    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    ConstitutiveLaw::Parameters parameters;
    parameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    parameters.SetMaterialProperties(properties);
    parameters.SetStrainVector(rStrainVectorFinalized);
    parameters.SetStressVector(rStressVectorFinalized);
    const auto dummy_process_info = ProcessInfo{};
    law.SetValue(CAUCHY_STRESS_VECTOR, rStressVectorFinalized, dummy_process_info);
    law.FinalizeMaterialResponseCauchy(parameters);

    parameters.SetStrainVector(rStrainVector);
    law.CalculateMaterialResponseCauchy(parameters);

    Vector result;
    law.GetValue(CAUCHY_STRESS_VECTOR, result);
    return result;
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtRegularFailureRegion_CPhiVariation,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange, data are taken from C-Phi reduction test for GPoint 0 of Element 8
    constexpr auto cohesion                = 800.0;
    constexpr auto friction_angle          = 24.79128089714489;
    auto           strain_vector_finalized = UblasUtilities::CreateVector(
        {6.9595905431284102e-04, -5.1669244190907055e-04, 0.0000000000000000e+00, 3.6495572640421296e-05});
    auto stress_vector_finalized = UblasUtilities::CreateVector(
        {-1.8485198418257996e+03, -7.9720205330738399e+03, -3.6748820224188021e+03, 7.4955824230365451e+01});
    auto strain_vector = UblasUtilities::CreateVector({6.9595905431284102e-04, -5.1669244190907055e-04,
                                                       0.0000000000000000e+00, 3.6495572640421296e-05});
    // Act
    const auto actual_cauchy_stress_vector = ComputeStressVectorUsingCPhiReductionTestData(
        cohesion, friction_angle, strain_vector_finalized, stress_vector_finalized, strain_vector);
    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector(
        {-2.1258867028468462e+03, -7.6946536720527947e+03, -3.6748820224188021e+03, 6.8165505185660834e+01});
    KRATOS_EXPECT_VECTOR_NEAR(actual_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::relative_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtRegularFailureRegion,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange, data are taken from C-Phi reduction test for GPoint 0 of Element 8
    constexpr auto cohesion                = 900.0;
    constexpr auto friction_angle          = 27.457076095938259;
    Vector         strain_vector_finalized = ZeroVector(4);
    auto           stress_vector_finalized = UblasUtilities::CreateVector(
        {-5.1687704591168895e+03, -1.2121212099273185e+04, -5.1687704591168895e+03, 0.0000000000000000e+00});
    auto strain_vector = UblasUtilities::CreateVector({2.0849072892302034e-04, -5.2137806109330782e-05,
                                                       0.0000000000000000e+00, 1.3759667604308981e-08});
    // Act
    const auto actual_cauchy_stress_vector = ComputeStressVectorUsingCPhiReductionTestData(
        cohesion, friction_angle, strain_vector_finalized, stress_vector_finalized, strain_vector);
    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector(
        {-2.1048640257824104e+03, -8.6704134153705982e+03, -3.8658294356694760e+03, 8.3845724538103905e-02});
    KRATOS_EXPECT_VECTOR_NEAR(actual_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::relative_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtCornerWithTensionCutoff_1,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange, data are taken from C-Phi reduction test for GPoint 1 of Element 8
    constexpr auto cohesion                = 900.0;
    constexpr auto friction_angle          = 27.457076095938259;
    Vector         strain_vector_finalized = ZeroVector(4);
    auto           stress_vector_finalized = UblasUtilities::CreateVector(
        {-1.2921926147786228e+03, -3.0303030248168902e+03, -1.2921926147786228e+03, 0.0000000000000000e+00});
    auto strain_vector = UblasUtilities::CreateVector({2.1223519849231651e-04, -5.3061831008594524e-05,
                                                       0.0000000000000000e+00, 8.1947498012640424e-09});
    // Act
    const auto actual_cauchy_stress_vector = ComputeStressVectorUsingCPhiReductionTestData(
        cohesion, friction_angle, strain_vector_finalized, stress_vector_finalized, strain_vector);
    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector(
        {999.999999812408, -252.651138668248, -252.65113885584, 0.0153293087909138});
    KRATOS_EXPECT_VECTOR_NEAR(actual_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_CalculateMaterialResponseCauchyAtCornerWithTensionCutoff_2,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange, data are taken from C-Phi reduction test for GPoint 2 of Element 8
    constexpr auto cohesion                = 900.0;
    constexpr auto friction_angle          = 27.457076095938259;
    Vector         strain_vector_finalized = ZeroVector(4);
    auto           stress_vector_finalized = UblasUtilities::CreateVector(
        {-1.2921926147789015e+03, -3.0303030248175442e+03, -1.2921926147789015e+03, 0.0000000000000000e+00});
    auto strain_vector = UblasUtilities::CreateVector({2.1221334908075760e-04, -5.3056189639024483e-05,
                                                       0.0000000000000000e+00, 3.4835553978606573e-08});
    // Act
    const auto actual_cauchy_stress_vector = ComputeStressVectorUsingCPhiReductionTestData(
        cohesion, friction_angle, strain_vector_finalized, stress_vector_finalized, strain_vector);
    // Assert
    const auto expected_cauchy_stress_vector = UblasUtilities::CreateVector(
        {999.999996609523, -252.651135465368, -252.651138855841, 0.065169629648695});
    KRATOS_EXPECT_VECTOR_NEAR(actual_cauchy_stress_vector, expected_cauchy_stress_vector,
                              Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutoff_InitialPlasticityStatusEqualsElastic,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_COHESION, 10.0);
    properties.SetValue(GEO_FRICTION_ANGLE, 30.0);
    properties.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties.SetValue(GEO_TENSILE_STRENGTH, 1000.0);
    properties.SetValue(YOUNG_MODULUS, 30.0e6);
    properties.SetValue(POISSON_RATIO, 0.2);

    auto law = MohrCoulombLaw(std::make_unique<PlaneStrain>());

    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    // Act
    int plasticity_status;
    law.GetValue(GEO_PLASTICITY_STATUS, plasticity_status);

    // Assert, plasticity status elastic after initialization
    KRATOS_EXPECT_EQ(plasticity_status, static_cast<int>(PlasticityStatus::ELASTIC));
}

// Integrates the Mohr-Coulomb law along a sequence of cumulative strain
// states and returns the final stress state.
Vector IntegrateMohrCoulombStrainPath(const Properties& rProperties, const std::vector<Vector>& rCumulativeStrainStates)
{
    auto       law                         = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(rProperties, dummy_element_geometry, dummy_shape_function_values);

    ConstitutiveLaw::Parameters parameters;
    parameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    parameters.SetMaterialProperties(rProperties);

    Vector strain_state = ZeroVector(4);
    Vector stress_state = ZeroVector(4);
    parameters.SetStrainVector(strain_state);
    parameters.SetStressVector(stress_state);
    law.InitializeMaterialResponseCauchy(parameters);

    for (const auto& r_strain_state : rCumulativeStrainStates) {
        strain_state = r_strain_state;
        parameters.SetStrainVector(strain_state);
        law.CalculateMaterialResponseCauchy(parameters);
        law.FinalizeMaterialResponseCauchy(parameters);
    }

    law.GetValue(CAUCHY_STRESS_VECTOR, stress_state);
    return stress_state;
}

// Builds a list of cumulative strain states that follow the given vertices. Between each pair
// of consecutive vertices, NIncrementsPerLeg equally spaced points are added.
std::vector<Vector> BuildLinearlyInterpolatedStrainPath(const std::vector<Vector>& rStrainPathVertices,
                                                        const std::size_t NIncrementsPerLeg)
{
    KRATOS_ERROR_IF(NIncrementsPerLeg == 0)
        << "BuildLinearlyInterpolatedStrainPath requires NIncrementsPerLeg > 0" << std::endl;

    std::vector<Vector> strain_states;
    for (std::size_t leg = 0; leg + 1 < rStrainPathVertices.size(); ++leg) {
        const Vector& r_start_strain = rStrainPathVertices[leg];
        const Vector& r_end_strain   = rStrainPathVertices[leg + 1];
        for (std::size_t increment = 1; increment <= NIncrementsPerLeg; ++increment) {
            const auto fraction = static_cast<double>(increment) / static_cast<double>(NIncrementsPerLeg);
            strain_states.emplace_back(r_start_strain + fraction * (r_end_strain - r_start_strain));
        }
    }
    return strain_states;
}

/// <summary>
///  This test checks if substepping improves the accuracy of the Mohr-Coulomb integration along a
///  strain path that rotates the principal axes while on the yield surface.
/// </summary>
KRATOS_TEST_CASE_IN_SUITE(MohrCoulombWithTensionCutOff_SubStepping, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange: perfect plasticity (no hardening).
    Properties properties_no_sub_stepping;
    properties_no_sub_stepping.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties_no_sub_stepping.SetValue(GEO_COULOMB_HARDENING_TYPE, "None");
    properties_no_sub_stepping.SetValue(GEO_FRICTION_ANGLE, 30.0);
    properties_no_sub_stepping.SetValue(GEO_COHESION, 10.0);
    properties_no_sub_stepping.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    properties_no_sub_stepping.SetValue(GEO_ENABLE_TENSION_CUT_OFF, true);
    properties_no_sub_stepping.SetValue(GEO_TENSILE_STRENGTH, 10.0);
    properties_no_sub_stepping.SetValue(YOUNG_MODULUS, 1.0e3);
    properties_no_sub_stepping.SetValue(POISSON_RATIO, 0.0);

    Properties properties_with_sub_stepping(properties_no_sub_stepping);
    properties_with_sub_stepping.SetValue(GEO_MAX_RELATIVE_OVERSHOOT, 0.01);
    properties_with_sub_stepping.SetValue(GEO_MAX_NUMBER_OF_SUB_STEPS, 100);

    // Strain history that rotates the principal axes while on the yield surface:
    //   part 1: add uniaxial compression
    //   part 2: add shear
    const auto zero_state        = Vector{ZeroVector(4)};
    const auto compression_state = UblasUtilities::CreateVector({0.0, -0.06, 0.0, 0.0});
    const auto end_state         = UblasUtilities::CreateVector({0.0, -0.06, 0.0, 0.12});

    std::vector<Vector> strain_vertices{zero_state, compression_state, end_state};

    // Reference solution: the SAME path, integrated with a large number of steps
    constexpr std::size_t reference_increments_per_leg = 2000;
    const auto            reference_stress             = IntegrateMohrCoulombStrainPath(
        properties_no_sub_stepping,
        BuildLinearlyInterpolatedStrainPath(strain_vertices, reference_increments_per_leg));

    // Calculate mohr coulomb stress without sub-stepping, using only the strain_vertices as the path
    const auto stress_no_sub_stepping = IntegrateMohrCoulombStrainPath(
        properties_no_sub_stepping, BuildLinearlyInterpolatedStrainPath(strain_vertices, 1));

    // Calculate mohr coulomb stress with sub-stepping, using only the strain_vertices as the path
    const auto stress_with_sub_stepping = IntegrateMohrCoulombStrainPath(
        properties_with_sub_stepping, BuildLinearlyInterpolatedStrainPath(strain_vertices, 1));

    // calculate the errors without and with sub-stepping, using the reference stress as the "exact" solution
    const auto error_no_sub_step   = norm_2(Vector{stress_no_sub_stepping - reference_stress});
    const auto error_with_sub_step = norm_2(Vector{stress_with_sub_stepping - reference_stress});

    // Check that the error without sub-stepping is much larger than the error with sub-stepping, both errors are checked to show the added value
    KRATOS_EXPECT_NEAR(error_no_sub_step, 6.848975256, 1e-8);
    KRATOS_EXPECT_NEAR(error_with_sub_step, 0.18363803, 1e-8);
}

KRATOS_TEST_CASE_IN_SUITE(MohrCoulombLaw_SchanzVermeerStiffnessIsDefinedAfterTensionApexReturn,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto cohesion                   = 10.0;
    constexpr auto friction_angle             = 35.0;
    constexpr auto youngs_modulus             = 1.0e6;
    constexpr auto poisson_ratio              = 0.25;
    constexpr auto p_ref                      = 100.0;
    constexpr auto exponent                   = 0.5;
    constexpr auto max_minor_principal_stress = -1.0;

    Properties properties;
    properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED");
    properties.SetValue(GEO_COHESION, cohesion);
    properties.SetValue(GEO_FRICTION_ANGLE, friction_angle);
    properties.SetValue(GEO_DILATANCY_ANGLE, 20.0);
    properties.SetValue(GEO_ENABLE_TENSION_CUT_OFF, false);
    properties.SetValue(YOUNG_MODULUS, youngs_modulus);
    properties.SetValue(POISSON_RATIO, poisson_ratio);
    properties.SetValue(GEO_YOUNGS_MODULUS_FORMULATION, "SCHANZ_VERMEER"s);
    properties.SetValue(GEO_PRESSURE_REFERENCE, p_ref);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, exponent);
    properties.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, max_minor_principal_stress);

    auto       law                         = MohrCoulombLaw(std::make_unique<PlaneStrain>());
    const auto dummy_element_geometry      = Geometry<Node>{};
    const auto dummy_shape_function_values = Vector{};
    law.InitializeMaterial(properties, dummy_element_geometry, dummy_shape_function_values);

    ConstitutiveLaw::Parameters parameters;
    parameters.Set(ConstitutiveLaw::COMPUTE_STRESS);
    parameters.SetMaterialProperties(properties);
    Vector strain_vector = ZeroVector(4);
    Vector stress_vector = ZeroVector(4);
    parameters.SetStrainVector(strain_vector);
    parameters.SetStressVector(stress_vector);
    law.InitializeMaterialResponseCauchy(parameters);

    // Act: a large tensile strain increment is returned to the tensile apex and finalized
    strain_vector = UblasUtilities::CreateVector({1.0e-3, 1.0e-3, 0.0, 0.0});
    parameters.SetStrainVector(strain_vector);
    law.CalculateMaterialResponseCauchy(parameters);
    law.FinalizeMaterialResponseCauchy(parameters);

    // Assert: all principal stresses are at the apex
    const auto apex = cohesion / std::tan(MathUtils<>::DegreesToRadians(friction_angle));
    Vector     finalized_stress;
    law.GetValue(CAUCHY_STRESS_VECTOR, finalized_stress);
    KRATOS_EXPECT_VECTOR_NEAR(finalized_stress, UblasUtilities::CreateVector({apex, apex, apex, 0.0}),
                              Defaults::absolute_tolerance * 1.0e3);

    // Act: unload towards compression, which must not throw
    strain_vector = ZeroVector(4);
    parameters.SetStrainVector(strain_vector);
    EXPECT_NO_THROW(law.CalculateMaterialResponseCauchy(parameters));

    // Assert: the stiffness is evaluated with the regularized minor principal stress
    const auto stiffness =
        youngs_modulus * std::pow((apex - max_minor_principal_stress) / (apex + p_ref), exponent);
    constexpr auto strain_increment = -1.0e-3;
    // lambda = 0.4 E and G = 0.4 E for a Poisson's ratio of 0.25
    const auto expected_stress = UblasUtilities::CreateVector(
        {apex + 1.6 * stiffness * strain_increment, apex + 1.6 * stiffness * strain_increment,
         apex + 0.8 * stiffness * strain_increment, 0.0});
    Vector unloaded_stress;
    law.GetValue(CAUCHY_STRESS_VECTOR, unloaded_stress);
    KRATOS_EXPECT_VECTOR_NEAR(unloaded_stress, expected_stress, Defaults::absolute_tolerance * 1.0e3);
}

} // namespace Kratos::Testing
