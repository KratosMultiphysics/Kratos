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
        else if (rVariable == GEO_EFFECTIVE_TRACTION_VECTOR) rOutput = mTractionVectors;
    }

    using Element::CalculateOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<Vector>&    rVariable,
                                      const std::vector<Vector>& rValues,
                                      const ProcessInfo&) override
    {
        if (rVariable == PK2_STRESS_VECTOR) mIntegrationPointVectors = rValues;
        else if (rVariable == GEO_EFFECTIVE_TRACTION_VECTOR) mTractionVectors = rValues;
    }

    using Element::SetValuesOnIntegrationPoints;

private:
    std::vector<Vector>                   mIntegrationPointVectors = {};
    std::vector<Vector>                   mTractionVectors         = {};
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLaws        = {};
};

class StubElementThatCannotCalculateVectors : public StubElementForResetDisplacementTest
{
public:
    using StubElementForResetDisplacementTest::StubElementForResetDisplacementTest;

    void CalculateOnIntegrationPoints(const Variable<Vector>&, std::vector<Vector>&, const ProcessInfo&) override
    {
        KRATOS_ERROR << "Vector variables can't be calculated on the integration points" << std::endl;
    }

    using StubElementForResetDisplacementTest::CalculateOnIntegrationPoints;
};

template <typename TElementType = StubElementForResetDisplacementTest>
ModelPart& CreateModelPartWithAStubElement(Model& rModel)
{
    auto& model_part = rModel.CreateModelPart("MainModelPart");
    auto  node_1     = model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto  node_2     = model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto  node_3     = model_part.CreateNewNode(3, 1.0, 1.0, 0.0);

    auto geometry = std::make_shared<Triangle2D3<Node>>(node_1, node_2, node_3);
    model_part.AddElement(make_intrusive<TElementType>(1, geometry));

    return model_part;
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
    model_part.Elements()[1].SetValue(
        FINAL_STAGE_STRESSES, std::vector<Vector>(number_of_integration_points, initial_stress_vector));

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

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenConstitutiveLawsCannotBeRetrieved,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    model_part.Elements()[1].SetValue(FINAL_STAGE_STRESSES, std::vector<Vector>(3, ScalarVector(4, 1.0)));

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
    auto& model_part = CreateModelPartWithAStubElement(model);
    model_part.Elements()[1].SetValue(FINAL_STAGE_STRESSES, std::vector<Vector>{});

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        process.ExecuteInitialize(),
        "The stress vectors on the integration points could not be retrieved for element 1")
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenStressVectorsAndConstitutiveLawsAreNotTheSameSize,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    model_part.Elements()[1].SetValue(FINAL_STAGE_STRESSES, std::vector<Vector>(2, ScalarVector(4, 1.0)));

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(process.ExecuteInitialize(),
                                      "Number of retrieved stress vectors (2) does not match the "
                                      "number of constitutive laws (3) for element 1")
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_ThrowsInExecuteInitialize_WhenNoFinalStressesAreStored,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    // PK2 stresses are available, but must not be used: only the stored snapshot counts
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(3, ScalarVector(4, 1.0)), ProcessInfo{});

    const auto parameters = Parameters{R"({"model_part_name_list" : ["MainModelPart"]})"};
    ApplyFinalStressesOfPreviousStageToInitialState process(model, parameters);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        process.ExecuteInitialize(),
        "No final stresses of a previous stage are available for element 1")
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesStoresPK2Stresses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model      model;
    auto&      model_part = CreateModelPartWithAStubElement(model);
    const auto stresses   = std::vector<Vector>(3, UblasUtilities::CreateVector({1.0, 2.0, 3.0, 4.0}));
    model_part.Elements()[1].SetValuesOnIntegrationPoints(PK2_STRESS_VECTOR, stresses, ProcessInfo{});

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    const auto& r_stored = model_part.Elements()[1].GetValue(FINAL_STAGE_STRESSES);
    KRATOS_EXPECT_EQ(r_stored.size(), stresses.size());
    for (auto i = std::size_t{0}; i < stresses.size(); ++i) {
        KRATOS_EXPECT_VECTOR_NEAR(r_stored[i], stresses[i], 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesFallsBackToEffectiveTractions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model      model;
    auto&      model_part = CreateModelPartWithAStubElement(model);
    const auto tractions  = std::vector<Vector>(3, UblasUtilities::CreateVector({5.0, 6.0}));
    model_part.Elements()[1].SetValuesOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR, tractions, ProcessInfo{});

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    const auto& r_stored = model_part.Elements()[1].GetValue(FINAL_STAGE_STRESSES);
    KRATOS_EXPECT_EQ(r_stored.size(), tractions.size());
    for (auto i = std::size_t{0}; i < tractions.size(); ++i) {
        KRATOS_EXPECT_VECTOR_NEAR(r_stored[i], tractions[i], 1e-12)
    }
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesSkipsElementsWithoutStresses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    KRATOS_EXPECT_FALSE(model_part.Elements()[1].Has(FINAL_STAGE_STRESSES))
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesSkipsElementsWithoutConstitutiveLaws,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement(model);
    // Mimics e.g. Pw elements, which have no constitutive laws and can't compute stresses
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        CONSTITUTIVE_LAW, std::vector<ConstitutiveLaw::Pointer>(3, nullptr), ProcessInfo{});
    model_part.Elements()[1].SetValuesOnIntegrationPoints(
        PK2_STRESS_VECTOR, std::vector<Vector>(3, ScalarVector(4, 1.0)), ProcessInfo{});

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    KRATOS_EXPECT_FALSE(model_part.Elements()[1].Has(FINAL_STAGE_STRESSES))
}

KRATOS_TEST_CASE_IN_SUITE(ApplyFinalStressesOfPreviousStageToInitialState_StoreFinalStressesSkipsElementsThatCannotCalculateStresses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    Model model;
    auto& model_part = CreateModelPartWithAStubElement<StubElementThatCannotCalculateVectors>(model);

    ApplyFinalStressesOfPreviousStageToInitialState::StoreFinalStresses(model_part);

    KRATOS_EXPECT_FALSE(model_part.Elements()[1].Has(FINAL_STAGE_STRESSES))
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