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

using ResidualRepresentation = ResidualCriterionType::ResidualRepresentation;

class CreateResidualCriterionRepresentationTest
    : public ::testing::TestWithParam<std::pair<std::string, ResidualRepresentation>>
{
};

TEST_P(CreateResidualCriterionRepresentationTest, SelectsExpectedRepresentation)
{
    const auto& [settings, expected_representation] = GetParam();
    const auto p_criterion = std::dynamic_pointer_cast<ResidualCriterionType>(
        ConvergenceCriteriaFactoryType::Create(Parameters{settings}));

    ASSERT_NE(p_criterion, nullptr);
    KRATOS_EXPECT_EQ(p_criterion->GetResidualRepresentation(), expected_representation);
}

INSTANTIATE_TEST_SUITE_P(
    KratosGeoMechanicsFastSuiteWithoutKernel,
    CreateResidualCriterionRepresentationTest,
    ::testing::Values(
        std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": "newton_raphson"})"s,
                       ResidualRepresentation::Raw),
        std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": "Quasi_Newton"})"s,
                       ResidualRepresentation::ConstraintReduced),
        std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": "newton_raphson", "residual_representation": "constraint_reduced"})"s,
                       ResidualRepresentation::ConstraintReduced),
        std::make_pair(R"({"convergence_criterion": "residual_criterion"})"s, ResidualRepresentation::Raw),
        std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": "Quasi_Newton", "residual_representation": "RaW"})"s,
                       ResidualRepresentation::Raw),
        std::make_pair(R"({"convergence_criterion": "residual_criterion", "strategy_type": 1, "residual_representation": "CONSTRAINT_REDUCED"})"s,
                       ResidualRepresentation::ConstraintReduced)));

KRATOS_TEST_CASE_IN_SUITE(CreateResidualCriterion_ThrowsForUnknownRepresentation, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto settings = Parameters{R"({
        "convergence_criterion": "residual_criterion",
        "strategy_type": "quasi_newton",
        "residual_representation": "UNKNOWN"
    })"};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(ConvergenceCriteriaFactoryType::Create(settings),
                                      "Unknown residual_representation (unknown), supported values "
                                      "are: raw, constraint_reduced.");
}

} // namespace Kratos::Testing
