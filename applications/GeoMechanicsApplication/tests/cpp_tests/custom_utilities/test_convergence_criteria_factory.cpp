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
#include "custom_utilities/convergence_criteria_factory.hpp"
#include "spaces/default_spaces.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

#include <memory>
#include <string>
#include <utility>

using namespace Kratos;
using SparseSpaceType                = TDefaultSparseSpace<double>;
using LocalSpaceType                 = TDefaultDenseSpace<double>;
using ConvergenceCriteriaFactoryType = ConvergenceCriteriaFactory<SparseSpaceType, LocalSpaceType>;
using DisplacementCriterionType      = ConvergenceCriteriaFactoryType::DisplacementCriterionType;
using ResidualCriterionType          = ConvergenceCriteriaFactoryType::ResidualCriterionType;
using AndCriterionType               = ConvergenceCriteriaFactoryType::AndCriterionType;
using OrCriterionType                = ConvergenceCriteriaFactoryType::OrCriterionType;
using WaterPressureCriterionType     = ConvergenceCriteriaFactoryType::MixedGenericCriterionType;
using DisplacementAndWaterPressureCriterionType = AndCriterionType;

using namespace std::string_literals;

namespace Kratos::Testing
{

struct CreateDisplacementCriterionTest {
    using CriterionType = DisplacementCriterionType;
    static const std::string CriterionDefinition;
};

const std::string CreateDisplacementCriterionTest::CriterionDefinition = R"(
{
    "convergence_criterion": "displacement_criterion",
    "displacement_relative_tolerance": 1.0E-4,
    "displacement_absolute_tolerance": 1.0E-9
}
)"s;

struct CreateResidualCriterionTest {
    using CriterionType = ResidualCriterionType;
    static const std::string CriterionDefinition;
};

const std::string CreateResidualCriterionTest::CriterionDefinition = R"(
{
    "convergence_criterion": "residual_criterion",
    "residual_relative_tolerance": 1.0E-4,
    "residual_absolute_tolerance": 1.0E-9
}
)"s;

struct CreateAndCriterionTest {
    using CriterionType = AndCriterionType;
    static const std::string CriterionDefinition;
};

const std::string CreateAndCriterionTest::CriterionDefinition = R"(
{
    "convergence_criterion": "and_criterion",
    "displacement_relative_tolerance": 1.0E-4,
    "displacement_absolute_tolerance": 1.0E-9,
    "residual_relative_tolerance": 1.0E-4,
    "residual_absolute_tolerance": 1.0E-9
}
)"s;

struct CreateOrCriterionTest {
    using CriterionType = OrCriterionType;
    static const std::string CriterionDefinition;
};

const std::string CreateOrCriterionTest::CriterionDefinition = R"(
{
    "convergence_criterion": "or_criterion",
    "displacement_relative_tolerance": 1.0E-4,
    "displacement_absolute_tolerance": 1.0E-9,
    "residual_relative_tolerance": 1.0E-4,
    "residual_absolute_tolerance": 1.0E-9
}
)"s;

struct CreateWaterPressureCriterionTest {
    using CriterionType = WaterPressureCriterionType;
    static const std::string CriterionDefinition;
};

const std::string CreateWaterPressureCriterionTest::CriterionDefinition = R"(
{
    "convergence_criterion": "water_pressure_criterion",
    "water_pressure_relative_tolerance": 1.0E-4,
    "water_pressure_absolute_tolerance": 1.0E-9
}
)"s;

struct CreateDisplacementAndWaterPressureCriterionTest {
    using CriterionType = DisplacementAndWaterPressureCriterionType;
    static const std::string CriterionDefinition;
};

const std::string CreateDisplacementAndWaterPressureCriterionTest::CriterionDefinition = R"(
{
    "convergence_criterion": "displacement_and_water_pressure_criterion",
    "displacement_relative_tolerance": 1.0E-4,
    "displacement_absolute_tolerance": 1.0E-9,
    "water_pressure_relative_tolerance": 1.0E-4,
    "water_pressure_absolute_tolerance": 1.0E-9
}
)"s;

template <typename T>
class CreateConvergenceCriterionTest : public testing::Test
{
};

using CreateConvergenceCriterionTestTypes =
    ::testing::Types<CreateDisplacementCriterionTest, CreateResidualCriterionTest, CreateAndCriterionTest, CreateOrCriterionTest, CreateWaterPressureCriterionTest, CreateDisplacementAndWaterPressureCriterionTest>;
TYPED_TEST_SUITE(CreateConvergenceCriterionTest, CreateConvergenceCriterionTestTypes);

TYPED_TEST(CreateConvergenceCriterionTest, ConvergenceCriteriaFactoryProducesDefinedCriterionType)
{
    const auto p_convergence_criterion =
        ConvergenceCriteriaFactoryType::Create(Parameters{TypeParam::CriterionDefinition});
    KRATOS_EXPECT_NE(
        dynamic_cast<const typename TypeParam::CriterionType*>(p_convergence_criterion.get()), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(Create_Throws_WhenConvergenceCriterionDoesNotExist,
                          KratosGeoMechanicsFastSuiteWithoutKernel){
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(ConvergenceCriteriaFactoryType::Create(Parameters{"{}"}),
                                      "No convergence_criterion is defined, aborting.")}

KRATOS_TEST_CASE_IN_SUITE(Create_Throws_WhenConvergenceCriterionIsUnknown, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto invalid_parameters = Parameters{R"({"convergence_criterion" : "something_unknown" })"};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(ConvergenceCriteriaFactoryType::Create(invalid_parameters), "The convergence_criterion (something_unknown) is unknown, supported criteria are: and_criterion, displacement_and_water_pressure_criterion, displacement_criterion, or_criterion, residual_criterion, water_pressure_criterion");
}

KRATOS_TEST_CASE_IN_SUITE(ConvergenceCriteriaFactory_CombinesResidualWithSolverVariable,
                          KratosGeoMechanicsFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(WATER_PRESSURE);
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    const auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    p_node->AddDof(WATER_PRESSURE).SetEquationId(0);
    p_node->AddDof(TEMPERATURE).SetEquationId(1);
    ModelPart::DofsArrayType dofs;
    dofs.push_back(p_node->pGetDof(WATER_PRESSURE));
    dofs.push_back(p_node->pGetDof(TEMPERATURE));

    auto settings = Parameters{R"({
        "convergence_criterion": "and_criterion",
        "residual_relative_tolerance": 1.0e-4,
        "residual_absolute_tolerance": 1.0e-9,
        "water_pressure_relative_tolerance": 1.0e-4,
        "water_pressure_absolute_tolerance": 1.0e-9,
        "temperature_relative_tolerance": 1.0e-4,
        "temperature_absolute_tolerance": 1.0e-9
    })"};
    const auto matrix    = CompressedMatrix{};
    auto       increment = Vector(2, 0.0);
    increment[0]         = 1.0; // Only temperature has converged.

    // For AND let the residual converge. For OR keep it unconverged.
    for (const auto& r_name : {"and_criterion"s, "or_criterion"s}) {
        settings["convergence_criterion"].SetString(r_name);
        const auto residual = Vector(2, r_name == "and_criterion" ? 0.0 : 1.0);
        const auto p_pw     = ConvergenceCriteriaFactoryType::CreateForPw(settings);
        const auto p_t      = ConvergenceCriteriaFactoryType::CreateForT(settings);
        p_pw->InitializeSolutionStep(r_model_part, dofs, matrix, increment, residual);
        p_t->InitializeSolutionStep(r_model_part, dofs, matrix, increment, residual);
        KRATOS_EXPECT_FALSE(p_pw->PostCriteria(r_model_part, dofs, matrix, increment, residual));
        KRATOS_EXPECT_TRUE(p_t->PostCriteria(r_model_part, dofs, matrix, increment, residual));
    }
}

class CreateResidualCriterionMasterResidualTest : public ::testing::TestWithParam<std::pair<std::string, bool>>
{
};

TEST_P(CreateResidualCriterionMasterResidualTest, SelectsMasterResidualUsageFromStrategy)
{
    const auto& [settings, expected_uses_master_residuals] = GetParam();
    const auto p_criterion = std::dynamic_pointer_cast<ResidualCriterionType>(
        ConvergenceCriteriaFactoryType::Create(Parameters{settings}));

    ASSERT_NE(p_criterion, nullptr);
    KRATOS_EXPECT_EQ(p_criterion->UsesMasterResiduals(), expected_uses_master_residuals);
}

INSTANTIATE_TEST_SUITE_P(
    KratosGeoMechanicsFastSuiteWithoutKernel,
    CreateResidualCriterionMasterResidualTest,
    ::testing::Values(std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": "newton_raphson"})"s,
                                     false),
                      std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": "Quasi_Newton"})"s, true),
                      std::make_pair(R"({"convergence_criterion": "residual_criterion"})"s, false)));

} // namespace Kratos::Testing
