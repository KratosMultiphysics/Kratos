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

KRATOS_TEST_CASE_IN_SUITE(CreateResidualCriterion_SelectsMaskForStrategy, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto newton_settings =
        Parameters{R"({"convergence_criterion": "residual_criterion", "strategy_type": "newton_raphson"})"};
    const auto quasi_newton_settings =
        Parameters{R"({"convergence_criterion": "residual_criterion", "strategy_type": "Quasi_Newton"})"};
    const auto reduced_newton_settings =
        Parameters{R"({"convergence_criterion": "residual_criterion", "strategy_type": "newton_raphson", "residual_representation": "constraint_reduced"})"};
    const auto default_settings = Parameters{R"({"convergence_criterion": "residual_criterion"})"};

    const auto p_newton_criterion = std::dynamic_pointer_cast<ResidualCriterionType>(
        ConvergenceCriteriaFactoryType::Create(newton_settings));
    const auto p_quasi_newton_criterion = std::dynamic_pointer_cast<ResidualCriterionType>(
        ConvergenceCriteriaFactoryType::Create(quasi_newton_settings));
    const auto p_reduced_newton_criterion = std::dynamic_pointer_cast<ResidualCriterionType>(
        ConvergenceCriteriaFactoryType::Create(reduced_newton_settings));
    const auto p_default_criterion = std::dynamic_pointer_cast<ResidualCriterionType>(
        ConvergenceCriteriaFactoryType::Create(default_settings));

    KRATOS_EXPECT_NE(p_newton_criterion, nullptr);
    KRATOS_EXPECT_NE(p_quasi_newton_criterion, nullptr);
    KRATOS_EXPECT_NE(p_reduced_newton_criterion, nullptr);
    KRATOS_EXPECT_NE(p_default_criterion, nullptr);
    KRATOS_EXPECT_TRUE(p_newton_criterion->GetResidualRepresentation() ==
                       ResidualCriterionType::ResidualRepresentation::Raw);
    KRATOS_EXPECT_TRUE(p_quasi_newton_criterion->GetResidualRepresentation() ==
                       ResidualCriterionType::ResidualRepresentation::ConstraintReduced);
    KRATOS_EXPECT_TRUE(p_reduced_newton_criterion->GetResidualRepresentation() ==
                       ResidualCriterionType::ResidualRepresentation::ConstraintReduced);
    KRATOS_EXPECT_TRUE(p_default_criterion->GetResidualRepresentation() ==
                       ResidualCriterionType::ResidualRepresentation::Raw);
}

KRATOS_TEST_CASE_IN_SUITE(CreateResidualCriterion_ExplicitRepresentationTakesPrecedence,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto settings = Parameters{R"({
        "convergence_criterion": "residual_criterion",
        "strategy_type": "Quasi_Newton",
        "residual_representation": "RaW"
    })"};
    const auto p_criterion =
        std::dynamic_pointer_cast<ResidualCriterionType>(ConvergenceCriteriaFactoryType::Create(settings));

    KRATOS_EXPECT_NE(p_criterion, nullptr);
    KRATOS_EXPECT_TRUE(p_criterion->GetResidualRepresentation() ==
                       ResidualCriterionType::ResidualRepresentation::Raw);
}

KRATOS_TEST_CASE_IN_SUITE(CreateResidualCriterion_ExplicitRepresentationDoesNotReadStrategy,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto settings = Parameters{R"({
        "convergence_criterion": "residual_criterion",
        "strategy_type": 1,
        "residual_representation": "CONSTRAINT_REDUCED"
    })"};
    const auto p_criterion =
        std::dynamic_pointer_cast<ResidualCriterionType>(ConvergenceCriteriaFactoryType::Create(settings));

    KRATOS_EXPECT_NE(p_criterion, nullptr);
    KRATOS_EXPECT_TRUE(p_criterion->GetResidualRepresentation() ==
                       ResidualCriterionType::ResidualRepresentation::ConstraintReduced);
}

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
