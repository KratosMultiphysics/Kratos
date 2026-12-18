//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

#include <limits>

#include "testing/testing.h"
#include "containers/model.h"
#include "solving_strategies/convergencecriterias/energy_criteria.h"
#include "spaces/default_spaces.h"

namespace Kratos::Testing
{
using EnergyCriteriaType = EnergyCriteria<DefaultSparseSpaceType, DefaultLocalSpaceType>;

KRATOS_TEST_CASE_IN_SUITE(EnergyCriteriaUsesSolveResidual, KratosCoreFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    ModelPart::DofsArrayType dofs;
    CompressedMatrix A;
    Vector dx(2);
    Vector b(2);
    EnergyCriteriaType criterion(0.125);
    KRATOS_EXPECT_FALSE(criterion.GetActualizeRHSflag());
    criterion.InitializeSolutionStep(r_model_part, dofs, A, dx, b);

    // The first correction does work 2 * 5 - 2 = 8.
    dx[0] = 2.0;
    dx[1] = -1.0;
    b[0] = 5.0;
    b[1] = 2.0;
    criterion.FinalizeNonLinearIteration(r_model_part, dofs, A, dx, b);
    b.clear(); // A second criterion can request a fresh residual before PostCriteria.
    KRATOS_EXPECT_FALSE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    const auto& r_info = r_model_part.GetProcessInfo();
    KRATOS_EXPECT_DOUBLE_EQ(r_info[CONVERGENCE_RATIO], 1.0);
    KRATOS_EXPECT_DOUBLE_EQ(r_info[RESIDUAL_NORM], 8.0);

    // A repeated convergence query still refers to the same correction.
    KRATOS_EXPECT_FALSE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));

    // Negative work must also satisfy the tolerance in magnitude.
    dx[0] = 0.5;
    b[1] = 2.0;
    criterion.FinalizeNonLinearIteration(r_model_part, dofs, A, dx, b);
    KRATOS_EXPECT_FALSE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    KRATOS_EXPECT_DOUBLE_EQ(r_info[CONVERGENCE_RATIO], 0.25);

    b[0] = 2.0;
    criterion.FinalizeNonLinearIteration(r_model_part, dofs, A, dx, b);
    KRATOS_EXPECT_TRUE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    KRATOS_EXPECT_DOUBLE_EQ(r_info[CONVERGENCE_RATIO], 0.125);

    // A new step uses its own reference, even if the correction is unchanged.
    criterion.InitializeSolutionStep(r_model_part, dofs, A, dx, b);
    criterion.FinalizeNonLinearIteration(r_model_part, dofs, A, dx, b);
    KRATOS_EXPECT_FALSE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    KRATOS_EXPECT_DOUBLE_EQ(r_info[CONVERGENCE_RATIO], 1.0);
}

KRATOS_TEST_CASE_IN_SUITE(EnergyCriteriaZeroAndSmallWork, KratosCoreFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    ModelPart::DofsArrayType dofs;
    CompressedMatrix A;
    Vector dx(1, 0.0);
    Vector b(1, 1.0);
    EnergyCriteriaType criterion(Parameters(R"({"energy_relative_tolerance": 0.5, "echo_level": 0})"));

    criterion.InitializeSolutionStep(r_model_part, dofs, A, dx, b);
    KRATOS_EXPECT_TRUE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    KRATOS_EXPECT_DOUBLE_EQ(r_model_part.GetProcessInfo()[CONVERGENCE_RATIO], 0.0);

    dx[0] = 1.0e-24;
    KRATOS_EXPECT_FALSE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));

    criterion.InitializeSolutionStep(r_model_part, dofs, A, dx, b);
    KRATOS_EXPECT_FALSE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    dx[0] *= 0.5;
    KRATOS_EXPECT_TRUE(criterion.PostCriteria(r_model_part, dofs, A, dx, b));
    KRATOS_EXPECT_DOUBLE_EQ(r_model_part.GetProcessInfo()[CONVERGENCE_RATIO], 0.5);
}

KRATOS_TEST_CASE_IN_SUITE(EnergyCriteriaInvalidInput, KratosCoreFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    ModelPart::DofsArrayType dofs;
    CompressedMatrix A;
    Vector dx(1, 1.0);
    Vector b;
    EnergyCriteriaType criterion;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(EnergyCriteriaType(-1.0), "finite and non-negative");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        criterion.PostCriteria(r_model_part, dofs, A, dx, b), "must have the same size");

    b = ScalarVector(1, std::numeric_limits<double>::infinity());
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        criterion.PostCriteria(r_model_part, dofs, A, dx, b), "Non-finite incremental work");
}

} // namespace Kratos::Testing
