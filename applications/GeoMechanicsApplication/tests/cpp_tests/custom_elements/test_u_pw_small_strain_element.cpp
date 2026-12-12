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

#include "custom_constitutive/incremental_linear_elastic_law.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/small_strain_udsm_law.h"
#include "custom_elements/U_Pw_small_strain_element.h"
#include "custom_elements/plane_strain_stress_state.h"
#include "custom_retention/saturated_law.h"
#include "custom_utilities/registration_utilities.hpp"
#include "custom_utilities/ublas_utilities.h"
#include "includes/variables.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "test_setup_utilities/model_setup_utilities.h"
#include "tests/cpp_tests/custom_constitutive/mock_constitutive_law.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/stub_constitutive_law.h"
#include "tests/cpp_tests/test_utilities.h"

#include <string>

namespace
{

using namespace Kratos;
using namespace std::string_literals;

ModelPart& CreateModelPartWithUPwSolutionStepVariables(Model& rModel)
{
    auto& r_result = rModel.CreateModelPart("Main");
    r_result.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_result.AddNodalSolutionStepVariable(VELOCITY);
    r_result.AddNodalSolutionStepVariable(ACCELERATION);
    r_result.AddNodalSolutionStepVariable(WATER_PRESSURE);
    r_result.AddNodalSolutionStepVariable(DT_WATER_PRESSURE);
    r_result.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);
    r_result.AddNodalSolutionStepVariable(HYDRAULIC_DISCHARGE);

    return r_result;
}

std::shared_ptr<Properties> CreatePropertiesForUPwSmallStrainElementTest()
{
    const auto p_properties = std::make_shared<Properties>();
    p_properties->SetValue(CONSTITUTIVE_LAW, std::make_shared<GeoIncrementalLinearElasticLaw>(
                                                 std::make_unique<PlaneStrain>()));
    p_properties->SetValue(YOUNG_MODULUS, 1.000000e+07);
    p_properties->SetValue(POISSON_RATIO, 0.000000e+00);
    p_properties->SetValue(DENSITY_SOLID, 2.650000e+03);
    p_properties->SetValue(DENSITY_WATER, 1.000000e+03);
    p_properties->SetValue(POROSITY, 1.000000e-01);
    p_properties->SetValue(BULK_MODULUS_SOLID, 1.000000e+12);
    p_properties->SetValue(BULK_MODULUS_FLUID, 200.0); // small to get a significant value for the compressibility term
    p_properties->SetValue(PERMEABILITY_XX, 9.084000e-06);
    p_properties->SetValue(PERMEABILITY_YY, 9.084000e-06);
    p_properties->SetValue(PERMEABILITY_XY, 0.000000e+00);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 1.0E-2);
    // Biot alpha = 0, no coupling
    p_properties->SetValue(BIOT_COEFFICIENT, 0.000000e+00);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(SATURATED_SATURATION, 1.000000e+00);
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);

    return p_properties;
}

void SetSolutionStepValuesForFluidFluxCheck(const intrusive_ptr<UPwSmallStrainElement<2, 3>>& rElement)
{
    const auto zero_values = array_1d<double, 3>{0.0, 0.0, 0.0};
    for (auto& r_node : rElement->GetGeometry()) {
        r_node.FastGetSolutionStepValue(DISPLACEMENT) = zero_values;
        r_node.FastGetSolutionStepValue(VELOCITY)     = zero_values;
        // Zero acceleration -> no Fluid Body Flow
        r_node.FastGetSolutionStepValue(VOLUME_ACCELERATION) = zero_values;
        r_node.FastGetSolutionStepValue(WATER_PRESSURE)      = 1.0E4;
        r_node.FastGetSolutionStepValue(DT_WATER_PRESSURE)   = 0.0;
    }
    rElement->GetGeometry()[2].FastGetSolutionStepValue(WATER_PRESSURE) = 2.0E4;
}

void SetSolutionStepValuesForGeneralCheck(const intrusive_ptr<UPwSmallStrainElement<2, 3>>& rElement)
{
    const auto zero_values = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto gravity     = array_1d<double, 3>{0.0, -10.0, 0.0};

    for (auto& r_node : rElement->GetGeometry()) {
        r_node.FastGetSolutionStepValue(VELOCITY)            = zero_values;
        r_node.FastGetSolutionStepValue(VOLUME_ACCELERATION) = gravity;
        r_node.FastGetSolutionStepValue(WATER_PRESSURE)      = 1.0E4;
        r_node.FastGetSolutionStepValue(DT_WATER_PRESSURE)   = 0.0;
    }
    rElement->GetGeometry()[0].FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{-0.015, 0.0, 0.0};
    rElement->GetGeometry()[1].FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{0.015, 0.00, 0.0};
    rElement->GetGeometry()[2].FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{0.0, 0.015, 0.0};
}

template <unsigned int TDim, unsigned int TNumNodes>
intrusive_ptr<UPwSmallStrainElement<TDim, TNumNodes>> CreateUPwSmallStrainElementWithUPwDofs(
    const Properties::Pointer& rProperties, const Geometry<Node>::Pointer& rGeometry)
{
    auto p_result = make_intrusive<UPwSmallStrainElement<TDim, TNumNodes>>(
        1, rGeometry, rProperties, std::make_unique<PlaneStrainStressState>());
    for (auto& r_node : p_result->GetGeometry()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
        if constexpr (TDim == 3) r_node.AddDof(DISPLACEMENT_Z);
        r_node.AddDof(VELOCITY_X);
        r_node.AddDof(VELOCITY_Y);
        if constexpr (TDim == 3) r_node.AddDof(VELOCITY_Z);
        r_node.AddDof(WATER_PRESSURE);
        r_node.AddDof(DT_WATER_PRESSURE);
    }

    return p_result;
}

auto CreateUPwSmallStrainElementWithUPwDofs(Model& rModel, const Properties::Pointer& rProperties)
{
    auto& r_model_part = CreateModelPartWithUPwSolutionStepVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0));
    const auto p_geometry = std::make_shared<Triangle2D3<Node>>(nodes);
    return CreateUPwSmallStrainElementWithUPwDofs<2, 3>(rProperties, p_geometry);
}

Matrix ExpectedLeftHandSize()
{
    return UblasUtilities::CreateMatrix({{5000000, 0, -5000000, 0, 0, 0, 0, 0, 0},
                                         {0, 2500000, 2500000, -2500000, -2500000, 0, 0, 0, 0},
                                         {-5000000, 2500000, 7500000, -2500000, -2500000, 0, 0, 0, 0},
                                         {0, -2500000, -2500000, 7500000, 2500000, -5000000, 0, 0, 0},
                                         {0, -2500000, -2500000, 2500000, 2500000, 0, 0, 0, 0},
                                         {0, 0, 0, -5000000, 0, 5000000, 0, 0, 0},
                                         {0, 0, 0, 0, 0, 0, -0.0004542, 0.0004542, 0},
                                         {0, 0, 0, 0, 0, 0, 0.0004542, -0.0009084, 0.0004542},
                                         {0, 0, 0, 0, 0, 0, 0, 0.0004542, -0.0004542}});
}

} // namespace

namespace Kratos::Testing
{
using namespace Kratos;

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CreateInstanceWithGeometryInput, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_geometry =
        std::make_shared<Triangle2D3<Node>>(ModelSetupUtilities::Create2D3NTriangleGeometry());
    const auto                        p_properties = std::make_shared<Properties>();
    const UPwSmallStrainElement<2, 3> element(0, p_geometry, p_properties,
                                              std::make_unique<PlaneStrainStressState>());

    // Act
    const auto p_created_element = element.Create(1, p_geometry, p_properties);

    // Assert
    EXPECT_NE(p_created_element, nullptr);
    EXPECT_EQ(p_created_element->Id(), 1);
    EXPECT_NE(p_created_element->pGetGeometry(), nullptr);
    EXPECT_NE(p_created_element->pGetProperties(), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_DoFList, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    const auto p_element = CreateUPwSmallStrainElementWithUPwDofs(model, std::make_shared<Properties>());

    // Act
    Element::DofsVectorType degrees_of_freedom;
    p_element->GetDofList(degrees_of_freedom, ProcessInfo{});

    // Assert
    KRATOS_EXPECT_EQ(degrees_of_freedom.size(), 9);
    std::vector<std::string> variable_names;
    std::transform(degrees_of_freedom.cbegin(), degrees_of_freedom.cend(), std::back_inserter(variable_names),
                   [](const auto& rpDof) { return rpDof->GetVariable().Name(); });
    const std::vector<std::string> expected_variable_names{
        "DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_X",
        "DISPLACEMENT_Y", "WATER_PRESSURE", "WATER_PRESSURE", "WATER_PRESSURE"};

    KRATOS_EXPECT_EQ(variable_names, expected_variable_names);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_IntegrationMethod, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_geometry =
        std::make_shared<Triangle2D3<Node>>(ModelSetupUtilities::Create2D3NTriangleGeometry());
    const auto                        p_properties = std::make_shared<Properties>();
    const UPwSmallStrainElement<2, 3> element(0, p_geometry, p_properties,
                                              std::make_unique<PlaneStrainStressState>(), nullptr);

    // Act and Assert
    KRATOS_EXPECT_EQ(element.GetIntegrationMethod(), GeometryData::IntegrationMethod::GI_GAUSS_2);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CheckDoesNotThrowOnCorrectInput, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto dummy_process_info = ProcessInfo{};
    p_element->Initialize(dummy_process_info);
    // Act and Assert
    KRATOS_EXPECT_EQ(p_element->Check(dummy_process_info), 0);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CalculatesSteadyStateRightHandSide, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    SetSolutionStepValuesForFluidFluxCheck(p_element);
    const auto process_info = ProcessInfo{};

    // Act
    p_element->Initialize(process_info);
    Vector actual_right_hand_side;
    p_element->CalculateRightHandSide(actual_right_hand_side, process_info);

    // Assert
    Vector expected_right_hand_side = ZeroVector(9);
    expected_right_hand_side[7]     = -4.542;
    expected_right_hand_side[8]     = +4.542;
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(actual_right_hand_side, expected_right_hand_side, Defaults::relative_tolerance);
    std::vector<array_1d<double, 3>> calculated_fluid_flux_at_integration_points;
    p_element->CalculateOnIntegrationPoints(
        FLUID_FLUX_VECTOR, calculated_fluid_flux_at_integration_points, process_info);
    for (const auto& calculated_fluid_flux : calculated_fluid_flux_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
            calculated_fluid_flux, (array_1d<double, 3>{0., 9.084, 0.}), Defaults::relative_tolerance);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CalculatesSteadyStateLeftHandSide, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};

    // Act
    p_element->Initialize(process_info);
    Matrix actual_left_hand_side;
    p_element->CalculateLeftHandSide(actual_left_hand_side, process_info);

    // Assert
    KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(actual_left_hand_side, ExpectedLeftHandSize(), Defaults::relative_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CalculatesCorrectLHSAfterSaveAndLoad, KratosGeoMechanicsFastSuite)
{
    // Arrange
    ScopedSerializerRegistration registration(
        std::make_pair("SaturatedLaw"s, SaturatedLaw{}), std::make_pair("PlaneStrain"s, PlaneStrain{}),
        std::make_pair("PlaneStrainStressState"s, PlaneStrainStressState{}));

    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);

    auto serializer = StreamSerializer{};
    serializer.save("test_tag", p_element);

    // Act
    auto p_loaded_element = make_intrusive<UPwSmallStrainElement<2, 3>>();
    serializer.load("test_tag", p_loaded_element);

    Matrix actual_left_hand_side;
    p_loaded_element->CalculateLeftHandSide(actual_left_hand_side, process_info);

    // Assert
    KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(actual_left_hand_side, ExpectedLeftHandSize(), Defaults::relative_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_PreservesAxisymmetricMassAfterSaveAndLoad, KratosGeoMechanicsFastSuite)
{
    Model model;
    auto& r_model_part = CreateModelPartWithUPwSolutionStepVariables(model);
    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    const auto p_element =
        r_model_part.CreateNewElement("UPwSmallStrainAxisymmetricElement2D3N", 1, {1, 2, 3},
                                      CreatePropertiesForUPwSmallStrainElementTest());
    const auto& r_process_info = r_model_part.GetProcessInfo();
    p_element->Initialize(r_process_info);
    auto mass_matrix = Matrix{};
    p_element->CalculateMassMatrix(mass_matrix, r_process_info);

    auto serializer = StreamSerializer{};
    serializer.save("Element", p_element);
    Element::Pointer p_loaded_element;
    serializer.load("Element", p_loaded_element);
    auto loaded_mass_matrix = Matrix{};
    p_loaded_element->CalculateMassMatrix(loaded_mass_matrix, r_process_info);

    // The saturated density is 2485 kg/m^3. Revolving the triangle about
    // the vertical axis gives a volume of 2 pi / 3 m^3.
    const auto   vertical = UblasUtilities::CreateVector({0., 1., 0., 1., 0., 1., 0., 0., 0.});
    const double mass     = inner_prod(vertical, prod(loaded_mass_matrix, vertical));
    KRATOS_EXPECT_NEAR(mass, 2485. * 2. * Globals::Pi / 3., 1.e-8);
    KRATOS_EXPECT_MATRIX_NEAR(loaded_mass_matrix, mass_matrix, Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CalculatesCorrectRHSAfterSaveAndLoad, KratosGeoMechanicsFastSuite)
{
    // Arrange
    ScopedSerializerRegistration registration(
        std::make_pair("SaturatedLaw"s, SaturatedLaw{}), std::make_pair("PlaneStrain"s, PlaneStrain{}),
        std::make_pair("PlaneStrainStressState"s, PlaneStrainStressState{}));

    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    SetSolutionStepValuesForFluidFluxCheck(p_element);
    const auto process_info = ProcessInfo{};

    p_element->Initialize(process_info);
    auto serializer = StreamSerializer{};
    serializer.save("test_tag", p_element);

    // Act
    auto p_loaded_element = make_intrusive<UPwSmallStrainElement<2, 3>>();
    serializer.load("test_tag", p_loaded_element);

    Vector actual_right_hand_side;
    p_loaded_element->CalculateRightHandSide(actual_right_hand_side, process_info);

    // Assert
    Vector expected_right_hand_side = ZeroVector(9);
    expected_right_hand_side[7]     = -4.542;
    expected_right_hand_side[8]     = +4.542;
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(actual_right_hand_side, expected_right_hand_side, Defaults::relative_tolerance);
    std::vector<array_1d<double, 3>> calculated_fluid_flux_at_integration_points;
    p_element->CalculateOnIntegrationPoints(
        FLUID_FLUX_VECTOR, calculated_fluid_flux_at_integration_points, process_info);
    for (const auto& calculated_fluid_flux : calculated_fluid_flux_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
            calculated_fluid_flux, (array_1d<double, 3>{0., 9.084, 0.}), Defaults::relative_tolerance);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_InitializeSolutionStep, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);

    // Act and Assert
    EXPECT_NO_THROW(p_element->InitializeSolutionStep(process_info));
    for (const auto& r_node : p_element->GetGeometry()) {
        KRATOS_EXPECT_DOUBLE_EQ(r_node.FastGetSolutionStepValue(HYDRAULIC_DISCHARGE), 0.0);
    }
}

void CheckValuesCalculatedOnIntegrationPoints(const Element::Pointer& pElement, const ProcessInfo& rProcessInfo)
{
    std::vector<Vector> calculated_values_at_integration_points;
    pElement->CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR,
                                           calculated_values_at_integration_points, rProcessInfo);
    auto expected_values_at_integration_point = UblasUtilities::CreateVector({300000, 150000, 0, -75000});
    for (const auto& calculated_cauchy_stress_vector : calculated_values_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_cauchy_stress_vector, expected_values_at_integration_point,
                                           Defaults::relative_tolerance);
    }

    pElement->CalculateOnIntegrationPoints(TOTAL_STRESS_VECTOR,
                                           calculated_values_at_integration_points, rProcessInfo);
    expected_values_at_integration_point = UblasUtilities::CreateVector({310000, 160000, 10000, -75000});
    for (const auto& calculated_total_stress_vector : calculated_values_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_total_stress_vector, expected_values_at_integration_point,
                                           Defaults::relative_tolerance);
    }

    pElement->CalculateOnIntegrationPoints(ENGINEERING_STRAIN_VECTOR,
                                           calculated_values_at_integration_points, rProcessInfo);
    expected_values_at_integration_point = UblasUtilities::CreateVector({0.03, 0.015, 0, -0.015});
    for (const auto& calculated_engineering_strain_vector : calculated_values_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_engineering_strain_vector,
                                           expected_values_at_integration_point, Defaults::relative_tolerance);
    }

    pElement->CalculateOnIntegrationPoints(GREEN_LAGRANGE_STRAIN_VECTOR,
                                           calculated_values_at_integration_points, rProcessInfo);
    for (const auto& calculated_green_lagrange_strain_vector : calculated_values_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_green_lagrange_strain_vector,
                                           expected_values_at_integration_point, Defaults::relative_tolerance);
    }

    // getting a value from properties
    const auto initial_strain_vector = UblasUtilities::CreateVector({10000, -10000, 5000, -5000});
    pElement->GetProperties().SetValue(INITIAL_STRAIN_VECTOR, initial_strain_vector);
    pElement->CalculateOnIntegrationPoints(INITIAL_STRAIN_VECTOR,
                                           calculated_values_at_integration_points, rProcessInfo);
    for (const auto& calculated_initial_strain_vector : calculated_values_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_initial_strain_vector, initial_strain_vector,
                                           Defaults::relative_tolerance);
    }

    // getting values from a constitutive law: does nothing right now
    calculated_values_at_integration_points.clear();
    pElement->CalculateOnIntegrationPoints(KIRCHHOFF_STRESS_VECTOR,
                                           calculated_values_at_integration_points, rProcessInfo);
    for (const auto& kirchhoff_stress_vector : calculated_values_at_integration_points) {
        KRATOS_EXPECT_TRUE(kirchhoff_stress_vector.empty())
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_InitializeNonLinearIterationAndCalculateOnIntegrationPointsVectors,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    p_element->GetProperties().SetValue(BIOT_COEFFICIENT, 1.000000e+00);
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);

    // Act
    p_element->InitializeNonLinearIteration(process_info);

    // Assert
    CheckValuesCalculatedOnIntegrationPoints(p_element, process_info);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_InitializeNonLinearIterationAndCalculateOnIntegrationPointsVectors_WithSaveAndLoad,
                          KratosGeoMechanicsFastSuite)
{
    ScopedSerializerRegistration registration(
        std::make_pair("SaturatedLaw"s, SaturatedLaw{}), std::make_pair("PlaneStrain"s, PlaneStrain{}),
        std::make_pair("PlaneStrainStressState"s, PlaneStrainStressState{}));

    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    p_element->GetProperties().SetValue(BIOT_COEFFICIENT, 1.000000e+00);
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);

    // Act
    p_element->InitializeNonLinearIteration(process_info);

    auto serializer = StreamSerializer{};
    serializer.save("test_tag", p_element);

    auto p_loaded_element = make_intrusive<UPwSmallStrainElement<2, 3>>();
    serializer.load("test_tag", p_loaded_element);

    // Assert
    CheckValuesCalculatedOnIntegrationPoints(p_loaded_element, process_info);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CalculateOnIntegrationPointsVariables, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    p_element->GetProperties().SetValue(BIOT_COEFFICIENT, 1.000000e+00);
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);

    // Act and Assert
    p_element->InitializeNonLinearIteration(process_info);

    std::vector<double> calculated_values_at_integration_points;
    p_element->CalculateOnIntegrationPoints(VON_MISES_STRESS, calculated_values_at_integration_points, process_info);
    auto expected_values_at_integration_point = UblasUtilities::CreateVector({290474, 290474, 290474});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(MEAN_EFFECTIVE_STRESS,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({150000, 150000, 150000});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(MEAN_STRESS, calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({160000, 160000, 160000});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(ENGINEERING_VON_MISES_STRAIN,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({0.0244949, 0.0244949, 0.0244949});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(ENGINEERING_VOLUMETRIC_STRAIN,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({0.045, 0.045, 0.045});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(GREEN_LAGRANGE_VON_MISES_STRAIN,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({0.0244949, 0.0244949, 0.0244949});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(GREEN_LAGRANGE_VOLUMETRIC_STRAIN,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({0.045, 0.045, 0.045});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(DEGREE_OF_SATURATION,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({1, 1, 1});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(HYDRAULIC_HEAD, calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({-0.833333, -0.833333, -0.3333333});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(CONFINED_STIFFNESS,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({1e+07, 1e+07, 1e+07});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    p_element->CalculateOnIntegrationPoints(SHEAR_STIFFNESS, calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({5e+06, 5e+06, 5e+06});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    // get value from properties
    p_element->CalculateOnIntegrationPoints(BULK_MODULUS_FLUID,
                                            calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({200, 200, 200});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);

    // get value from constitutive law: currently returns zero values
    calculated_values_at_integration_points.clear();
    p_element->CalculateOnIntegrationPoints(STRAIN_ENERGY, calculated_values_at_integration_points, process_info);
    expected_values_at_integration_point = UblasUtilities::CreateVector({0, 0, 0});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_values_at_integration_points,
                                       expected_values_at_integration_point, Defaults::relative_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_FinalizeSolutionStep, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    p_element->GetProperties().SetValue(BIOT_COEFFICIENT, 1.000000e+00);
    SetSolutionStepValuesForFluidFluxCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);
    p_element->FinalizeNonLinearIteration(process_info);

    // Act
    p_element->FinalizeSolutionStep(process_info);

    // Assert
    KRATOS_EXPECT_DOUBLE_EQ(p_element->GetGeometry()[0].FastGetSolutionStepValue(HYDRAULIC_DISCHARGE), 0.0);
    KRATOS_EXPECT_DOUBLE_EQ(p_element->GetGeometry()[1].FastGetSolutionStepValue(HYDRAULIC_DISCHARGE), -4.542);
    KRATOS_EXPECT_DOUBLE_EQ(p_element->GetGeometry()[2].FastGetSolutionStepValue(HYDRAULIC_DISCHARGE), 4.542);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_SetValuesOnIntegrationPointsMatrix, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto  p_element =
        CreateUPwSmallStrainElementWithUPwDofs(model, CreatePropertiesForUPwSmallStrainElementTest());
    p_element->GetProperties().SetValue(BIOT_COEFFICIENT, 1.000000e+00);
    SetSolutionStepValuesForGeneralCheck(p_element);
    const auto process_info = ProcessInfo{};
    p_element->Initialize(process_info);

    // Act
    auto cauchy_stress_vector = UblasUtilities::CreateVector({1000.0, 2000.0, 3000.0, 4000.0});
    std::vector<Vector> cauchy_stress_vectors;
    cauchy_stress_vectors.push_back(cauchy_stress_vector);
    cauchy_stress_vector += Vector(4, 1000.0);
    cauchy_stress_vectors.push_back(cauchy_stress_vector);
    cauchy_stress_vector += Vector(4, 1000.0);
    cauchy_stress_vectors.push_back(cauchy_stress_vector);

    p_element->SetValuesOnIntegrationPoints(CAUCHY_STRESS_VECTOR, cauchy_stress_vectors, process_info);

    // Assert
    std::vector<Vector> calculated_cauchy_stress_vectors;
    p_element->CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, calculated_cauchy_stress_vectors, process_info);
    KRATOS_EXPECT_EQ(calculated_cauchy_stress_vectors.size(), cauchy_stress_vectors.size());
    for (auto i = std::size_t{0}; i < calculated_cauchy_stress_vectors.size(); ++i) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(calculated_cauchy_stress_vectors[i],
                                           cauchy_stress_vectors[i], Defaults::relative_tolerance);
    }

    std::vector<Matrix> calculated_tensors;
    p_element->CalculateOnIntegrationPoints(CAUCHY_STRESS_TENSOR, calculated_tensors, process_info);
    auto expected_tensor = UblasUtilities::CreateMatrix({{1000, 4000, 0}, {4000, 2000, 0}, {0, 0, 3000}});
    std::vector<Matrix> expected_tensors;
    expected_tensors.push_back(expected_tensor);
    expected_tensor = UblasUtilities::CreateMatrix({{2000, 5000, 0}, {5000, 3000, 0}, {0, 0, 4000}});
    expected_tensors.push_back(expected_tensor);
    expected_tensor = UblasUtilities::CreateMatrix({{3000, 6000, 0}, {6000, 4000, 0}, {0, 0, 5000}});
    expected_tensors.push_back(expected_tensor);
    for (auto i = std::size_t{0}; i < calculated_tensors.size(); ++i) {
        KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(calculated_tensors[i], expected_tensors[i], Defaults::relative_tolerance);
    }

    p_element->CalculateOnIntegrationPoints(TOTAL_STRESS_TENSOR, calculated_tensors, process_info);
    expected_tensors.clear();
    expected_tensor = UblasUtilities::CreateMatrix({{11000, 4000, 0}, {4000, 12000, 0}, {0, 0, 13000}});
    expected_tensors.push_back(expected_tensor);
    expected_tensor = UblasUtilities::CreateMatrix({{12000, 5000, 0}, {5000, 13000, 0}, {0, 0, 14000}});
    expected_tensors.push_back(expected_tensor);
    expected_tensor = UblasUtilities::CreateMatrix({{13000, 6000, 0}, {6000, 14000, 0}, {0, 0, 15000}});
    expected_tensors.push_back(expected_tensor);
    for (auto i = std::size_t{0}; i < calculated_tensors.size(); ++i) {
        KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(calculated_tensors[i], expected_tensors[i], Defaults::relative_tolerance);
    }

    p_element->CalculateOnIntegrationPoints(ENGINEERING_STRAIN_TENSOR, calculated_tensors, process_info);
    expected_tensor = UblasUtilities::CreateMatrix({{0.03, -0.0075, 0}, {-0.0075, 0.015, 0}, {0, 0, 0}});
    for (const auto& calculated_engineering_strain_tensor : calculated_tensors) {
        KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(calculated_engineering_strain_tensor, expected_tensor,
                                           Defaults::relative_tolerance);
    }

    p_element->CalculateOnIntegrationPoints(GREEN_LAGRANGE_STRAIN_TENSOR, calculated_tensors, process_info);
    for (const auto& calculated_green_lagrange_strain_tensor : calculated_tensors) {
        KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(calculated_green_lagrange_strain_tensor, expected_tensor,
                                           Defaults::relative_tolerance);
    }

    p_element->CalculateOnIntegrationPoints(PERMEABILITY_MATRIX, calculated_tensors, process_info);
    auto expected_matrix = UblasUtilities::CreateMatrix({{9.084e-06, 0}, {0, 9.084e-06}});
    for (const auto& calculated_permeability_matrix : calculated_tensors) {
        KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(calculated_permeability_matrix, expected_matrix,
                                           Defaults::relative_tolerance);
    }

    // returns zero matrix for non-implemented outputs
    p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_MATRIX, calculated_tensors, process_info);
    expected_matrix = UblasUtilities::CreateMatrix({{0, 0}, {0, 0}});
    for (const auto& calculated_constitutive_matrix : calculated_tensors) {
        KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(calculated_constitutive_matrix, expected_matrix,
                                           Defaults::relative_tolerance);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_CalculateShearCapacity, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto p_element = ElementSetupUtilities::Create2D3NElement();

    auto& r_properties = p_element->GetProperties();
    r_properties.SetValue(CONSTITUTIVE_LAW, std::make_shared<StubConstitutiveLaw>());
    r_properties.SetValue(GEO_COHESION, 2.0);
    r_properties.SetValue(GEO_FRICTION_ANGLE, 0.0);
    r_properties.SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);

    const auto dummy_process_info = ProcessInfo{};
    p_element->Initialize(dummy_process_info);

    auto stress_vector = UblasUtilities::CreateVector({-1.5, 0.0, 1.5, 0.0});
    p_element->SetValuesOnIntegrationPoints(
        CAUCHY_STRESS_VECTOR, std::vector<Vector>{3, stress_vector}, dummy_process_info);

    // Act
    auto actual_shear_capacity_values = std::vector<double>{};
    p_element->CalculateOnIntegrationPoints(GEO_SHEAR_CAPACITY, actual_shear_capacity_values, dummy_process_info);

    // Assert
    KRATOS_EXPECT_VECTOR_NEAR(actual_shear_capacity_values, (Vector{ScalarVector{3, 0.75}}),
                              Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSmallStrainElement_InitializeCorrectlySetsStateParameters,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();
    p_properties->SetValue(CONSTITUTIVE_LAW, std::make_shared<MockConstitutiveLaw>());
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    Model      model;
    const auto process_info = ProcessInfo{};
    auto       p_element    = CreateUPwSmallStrainElementWithUPwDofs(model, p_properties);

    // First perform a simplified 'stage'
    p_element->Initialize(process_info);
    p_element->FinalizeNonLinearIteration(process_info);

    // Emulate the state variables have changed within the stage
    std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
    p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, ProcessInfo{});
    for (const auto& rpConstitutiveLaw : constitutive_laws) {
        rpConstitutiveLaw->SetValue(STATE_VARIABLES, Vector{ScalarVector(5, 0.3)}, ProcessInfo{});
    }

    // In the FinalizeSolutionStep, the state variables on the constitutive law are saved to the element
    p_element->FinalizeSolutionStep(process_info);

    // Act
    p_element->Initialize(process_info); // This call should copy the state variables from the element to the new constitutive laws

    // Assert
    std::vector<ConstitutiveLaw::Pointer> new_constitutive_laws;
    p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, new_constitutive_laws, ProcessInfo{});
    for (const auto& rpConstitutiveLaw : new_constitutive_laws) {
        Vector state_variables;
        rpConstitutiveLaw->GetValue(STATE_VARIABLES, state_variables);
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(state_variables, Vector{ScalarVector(5, 0.3)},
                                           Defaults::relative_tolerance);
    }
}
} // namespace Kratos::Testing