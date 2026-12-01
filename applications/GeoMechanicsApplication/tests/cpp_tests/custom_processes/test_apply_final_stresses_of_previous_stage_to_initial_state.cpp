// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Richard Faasse
//

#include "containers/model.h"
#include "containers/variable.h"
#include "custom_processes/apply_final_stresses_of_previous_stage_to_initial_state.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "geometries/triangle_2d_3.h"
#include "includes/constitutive_law.h"
#include "includes/default_interface.h"
#include "includes/element.h"
#include "includes/kratos_parameters.h"
#include "includes/node.h"
#include "includes/process_info.h"
#include "tests/cpp_tests/custom_constitutive/mock_constitutive_law.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

namespace
{

using namespace Kratos;

class StubElementForResetDisplacementTest : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(StubElementForResetDisplacementTest);

    StubElementForResetDisplacementTest(IndexType NewId, const GeometryType::Pointer& pGeometry)
        : Element(NewId, pGeometry, std::make_shared<Properties>())
    {
        mConstitutiveLaws =
            std::vector<ConstitutiveLaw::Pointer>(3, make_shared<Testing::MockConstitutiveLaw>());
    }

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override
    {
        mConstitutiveLaws =
            std::vector<ConstitutiveLaw::Pointer>(3, make_shared<Testing::MockConstitutiveLaw>());
    }

    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>&,
                                      std::vector<ConstitutiveLaw::Pointer>& rOutput,
                                      const ProcessInfo&) override
    {
        rOutput = mConstitutiveLaws;
    }

    void SetValuesOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>&,
                                      const std::vector<ConstitutiveLaw::Pointer>& rValues,
                                      const ProcessInfo&) override
    {
        mConstitutiveLaws = rValues;
    }

    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      std::vector<Vector>&    rOutput,
                                      const ProcessInfo&      rCurrentProcessInfo) override
    {
        if (rVariable == PK2_STRESS_VECTOR) rOutput = mIntegrationPointVectors;
    }

    using Element::CalculateOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<Vector>&    rVariable,
                                      const std::vector<Vector>& rValues,
                                      const ProcessInfo&) override
    {
        if (rVariable == PK2_STRESS_VECTOR) mIntegrationPointVectors = rValues;
    }

    using Element::SetValuesOnIntegrationPoints;

private:
    std::vector<Vector>                   mIntegrationPointVectors = {};
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLaws        = {};
};

ModelPart& CreateModelPartWithAStubElement(Model& rModel)
{
    auto& model_part = rModel.CreateModelPart("MainModelPart");
    auto  node_1     = model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto  node_2     = model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto  node_3     = model_part.CreateNewNode(3, 1.0, 1.0, 0.0);

    auto geometry = std::make_shared<Triangle2D3<Node>>(node_1, node_2, node_3);
    model_part.AddElement(make_intrusive<StubElementForResetDisplacementTest>(1, geometry));

    return model_part;
}

void SetStressesOnIntegrationPoints(Element& rElement, const Vector& rStress)
{
    constexpr auto number_of_integration_points = std::size_t{3};
    rElement.SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(number_of_integration_points, rStress), ProcessInfo{});
}

std::vector<ConstitutiveLaw::Pointer> GetConstitutiveLaws(Element& rElement, const ProcessInfo& rProcessInfo)
{
    std::vector<ConstitutiveLaw::Pointer> result;
    rElement.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, result, rProcessInfo);
    return result;
}
} // namespace

namespace Kratos::Testing
{
KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_SetsInitialStressOfConstitutiveLaws,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model      model;
    auto&      model_part            = CreateModelPartWithAStubElement(model);
    const auto initial_stress_vector = UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0});

    constexpr auto number_of_integration_points = 3;
    const auto     dummy_process_info           = ProcessInfo{};
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(number_of_integration_points, initial_stress_vector),
        dummy_process_info);

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState apply_final_stresses_of_previous_stage_to_initial_state(
        model, parameters);

    // This is also the order in which these functions are called in an analysis
    // which is why we emulate exactly this order here.
    apply_final_stresses_of_previous_stage_to_initial_state.ExecuteInitialize();
    model_part.Elements()[1].Initialize(model_part.GetProcessInfo());
    apply_final_stresses_of_previous_stage_to_initial_state.ExecuteBeforeSolutionLoop();

    std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
    model_part.Elements()[1].CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws,
                                                          model_part.GetProcessInfo());

    KRATOS_EXPECT_EQ(constitutive_laws.size(), number_of_integration_points);
    for (const auto& constitutive_law : constitutive_laws) {
        KRATOS_EXPECT_VECTOR_NEAR(constitutive_law->GetInitialState().GetInitialStressVector(),
                                  initial_stress_vector, 1e-12)
        KRATOS_EXPECT_VECTOR_NEAR(constitutive_law->GetInitialState().GetInitialStrainVector(),
                                  Vector{ZeroVector{4}}, 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_SubtractsTrussPrestressFromInitialStress,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    r_element.GetProperties().SetValue(TRUSS_PRESTRESS_PK2, 0.5);
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    const auto constitutive_laws = GetConstitutiveLaws(r_element, model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 3);
    const auto expected_initial_stress = UblasUtilities::CreateVector({0.5, 2.0, 3.0, 4.0});
    for (const auto& p_constitutive_law : constitutive_laws) {
        KRATOS_EXPECT_VECTOR_NEAR(p_constitutive_law->GetInitialState().GetInitialStressVector(),
                                  expected_initial_stress, 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_SkipsElementsWithUninitializedConstitutiveLaws,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    // Constitutive laws are only created when the element is initialized, which happens after ExecuteInitialize
    r_element.SetValuesOnIntegrationPoints(
        CONSTITUTIVE_LAW, std::vector<ConstitutiveLaw::Pointer>(3, nullptr), ProcessInfo{});

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    for (const auto& p_constitutive_law : GetConstitutiveLaws(r_element, model_part.GetProcessInfo())) {
        KRATOS_EXPECT_FALSE(p_constitutive_law->HasInitialState())
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_UsesStressesStoredAtEndOfPreviousStage,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    r_element.GetProperties().SetValue(TRUSS_PRESTRESS_PK2, 0.5);
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState previous_stage_process(model, parameters);
    previous_stage_process.ExecuteFinalize();

    // Reading the material properties of the next stage changes the stresses reported by the element
    r_element.GetProperties().SetValue(TRUSS_PRESTRESS_PK2, 2.0);
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({10.0, 20.0, 30.0, 40.0}));

    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    const auto constitutive_laws = GetConstitutiveLaws(r_element, model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 3);
    const auto expected_initial_stress = UblasUtilities::CreateVector({0.5, 2.0, 3.0, 4.0});
    for (const auto& p_constitutive_law : constitutive_laws) {
        KRATOS_EXPECT_VECTOR_NEAR(p_constitutive_law->GetInitialState().GetInitialStressVector(),
                                  expected_initial_stress, 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ErasesStoredStressesAfterApplyingThem,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    auto& r_element  = model_part.Elements()[1];
    SetStressesOnIntegrationPoints(r_element, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState previous_stage_process(model, parameters);
    previous_stage_process.ExecuteFinalize();
    KRATOS_EXPECT_TRUE(r_element.Has(GEO_STAGE_FINAL_STRESSES))

    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    process.ExecuteInitialize();
    r_element.Initialize(model_part.GetProcessInfo());
    process.ExecuteBeforeSolutionLoop();

    KRATOS_EXPECT_FALSE(r_element.Has(GEO_STAGE_FINAL_STRESSES))
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenConstitutiveLawsCannotBeRetrieved,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);

    const auto parameters = Parameters{R"({"model_part_name" : "MainModelPart"})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    const auto dummy_process_info          = ProcessInfo{};
    const auto empty_constitutive_law_list = std::vector<ConstitutiveLaw::Pointer>{};
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        CONSTITUTIVE_LAW, empty_constitutive_law_list, dummy_process_info);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        process.ExecuteInitialize(),
        "The constitutive laws on the integration points could not be retrieved for element 1")
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenStressVectorsCannotBeRetrieved,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    CreateModelPartWithAStubElement(model);

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        process.ExecuteInitialize(),
        "The stress vectors on the integration points could not be retrieved for element 1")
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenStressVectorsAndConstitutiveLawsAreNotTheSameSize,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model      model;
    auto&      model_part         = CreateModelPartWithAStubElement(model);
    const auto dummy_process_info = ProcessInfo{};
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(2, ScalarVector(4, 1.0)), dummy_process_info);

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(process.ExecuteInitialize(),
                                      "Number of retrieved stress vectors (2) does not match the "
                                      "number of constitutive laws (3) for element 1")
}

KRATOS_TEST_CASE_IN_SUITE(CheckInfoApplyFinalStressesOfPreviousStageToInitialState, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    model.CreateModelPart("foo");
    const auto parameters = Parameters{R"({"model_part_name" : "foo"})"};
    const ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);
    KRATOS_EXPECT_EQ(process.Info(), "ApplyFinalStressesOfPreviousStageToInitialState");
}

} // namespace Kratos::Testing