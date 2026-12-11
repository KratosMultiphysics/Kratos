//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Zorrilla
//

// System includes
#include <cmath>
#include <vector>

// External includes

// Project includes
#include "constraints/linear_master_slave_constraint.h"
#include "containers/model.h"
#include "includes/define.h"
#include "includes/model_part.h"
#include "testing/testing.h"

#ifdef KRATOS_USE_FUTURE
#include "future/containers/define_linear_algebra_serial.h"
#include "future/linear_solvers/amgcl_solver.h"
#include "future/solving_strategies/convergence_criteria/residual_criteria.h"
#include "future/solving_strategies/convergence_criteria/solution_criteria.h"
#include "future/solving_strategies/schemes/static_scheme.h"
#include "future/solving_strategies/strategies/newton_raphson_strategy.h"
#include "test_utilities/solving_strategies_test_utilities.h"
#endif

namespace Kratos::Testing
{

#ifdef KRATOS_USE_FUTURE
namespace
{

/**
 * @brief Auxiliary static scheme that records the values of the probe nodes each time the system is built or updated
 * @details This is used to check the database state in the old-stiffness build, which cannot be
 * checked through the solution as the DOFs without elements/conditions are not part of the residual
 */
template <class TLinearAlgebra>
class BuildStateProbeStaticScheme : public Future::StaticScheme<TLinearAlgebra>
{
public:

    using BaseType = Future::StaticScheme<TLinearAlgebra>;

    using MatrixType = typename TLinearAlgebra::MatrixType;

    using VectorType = typename TLinearAlgebra::VectorType;

    using ImplicitStrategyDataType = Future::ImplicitStrategyData<TLinearAlgebra>;

    enum class ProbeEventType {
        Build,
        BuildRhsOnly,
        Update
    };

    struct ProbeEvent {
        ProbeEventType type;
        std::vector<double> values;
    };

    BuildStateProbeStaticScheme(
        ModelPart& rModelPart,
        Parameters Settings,
        const std::vector<Node::Pointer>& rProbeNodes)
        : BaseType(rModelPart, Settings),
          mProbeNodes(rProbeNodes)
    {
    }

    void Build(
        MatrixType& rLHS,
        VectorType& rRHS) override
    {
        RecordProbeEvent(ProbeEventType::Build);
        BaseType::Build(rLHS, rRHS);
    }

    void Build(VectorType& rRHS) override
    {
        RecordProbeEvent(ProbeEventType::BuildRhsOnly);
        BaseType::Build(rRHS);
    }

    void Update(ImplicitStrategyDataType& rImplicitStrategyData) override
    {
        RecordProbeEvent(ProbeEventType::Update);
        BaseType::Update(rImplicitStrategyData);
    }

    std::vector<ProbeEvent> mProbeEvents;

private:

    void RecordProbeEvent(const ProbeEventType Type)
    {
        ProbeEvent event;
        event.type = Type;
        event.values.reserve(mProbeNodes.size());
        for (auto& p_probe_node : mProbeNodes) {
            event.values.push_back(p_probe_node->GetSolutionStepValue(DISTANCE));
        }
        mProbeEvents.push_back(std::move(event));
    }

    std::vector<Node::Pointer> mProbeNodes;

};

} // namespace
#endif

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto &r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convvergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Solve the problem
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    p_strategy->SolveSolutionStep();
    p_strategy->FinalizeSolutionStep();

    // Check array sizes
    const auto &r_strategy_data_container = p_strategy->GetImplicitStrategyData();
    const auto p_lin_sys = r_strategy_data_container.pGetLinearSystem();
    const auto p_eff_lin_sys = r_strategy_data_container.pGetEffectiveLinearSystem();
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 3);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 3);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 2);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto &r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "block_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convvergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Solve the problem
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    p_strategy->SolveSolutionStep();
    p_strategy->FinalizeSolutionStep();

    // Check array sizes
    const auto &r_strategy_data_container = p_strategy->GetImplicitStrategyData();
    const auto p_lin_sys = r_strategy_data_container.pGetLinearSystem();
    const auto p_eff_lin_sys = r_strategy_data_container.pGetEffectiveLinearSystem();
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 3);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 3);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 3);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstIterationEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto &r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Activate the nonlinearity (the element reacts with the FLAG_VARIABLE)
    r_test_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, 0.02);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Solve the first solution step (from zero) and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    const double u_2_star = r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE);
    const double u_3_star = r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE);

    // Advance to a new solution step
    r_test_model_part.CloneTimeStep();
    auto p_node_2 = r_test_model_part.pGetNode(2);
    auto p_node_3 = r_test_model_part.pGetNode(3);

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the previous step's state is a solution of the problem, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the solution is brought back to the previous step's converged state
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), u_2_star, 1.0e-3);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), u_3_star, 1.0e-3);

    // Solve the same solution step without the old stiffness (i.e., with a full Newton-Raphson)
    // Note that in this case more than one iteration is needed to converge from the same bad prediction
    r_test_model_part.CloneTimeStep();

    p_strategy->SetUseOldStiffnessInFirstIteration(false);
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    KRATOS_CHECK_GREATER(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the solution converges to the same state
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), u_2_star, 1.0e-3);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), u_3_star, 1.0e-3);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstIterationBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto &r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Activate the nonlinearity (the element reacts with the FLAG_VARIABLE)
    r_test_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, 0.02);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "block_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Solve the first solution step (from zero) and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    const double u_2_star = r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE);
    const double u_3_star = r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE);

    // Advance to a new solution step
    r_test_model_part.CloneTimeStep();
    auto p_node_2 = r_test_model_part.pGetNode(2);
    auto p_node_3 = r_test_model_part.pGetNode(3);

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the previous step's state is a solution of the problem, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the solution is brought back to the previous step's converged state
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), u_2_star, 1.0e-3);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), u_3_star, 1.0e-3);

    // Solve the same solution step without the old stiffness (i.e., with a full Newton-Raphson)
    // Note that in this case more than one iteration is needed to converge from the same bad prediction
    r_test_model_part.CloneTimeStep();

    p_strategy->SetUseOldStiffnessInFirstIteration(false);
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    KRATOS_CHECK_GREATER(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the solution converges to the same state
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), u_2_star, 1.0e-3);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), u_3_star, 1.0e-3);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstIterationConstantStiffness, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto &r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Activate the nonlinearity (the element reacts with the FLAG_VARIABLE)
    r_test_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, 0.02);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Solve the first solution step (from zero) and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    const double u_2_star = r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE);
    const double u_3_star = r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE);

    // Advance to a new solution step
    r_test_model_part.CloneTimeStep();
    auto p_node_2 = r_test_model_part.pGetNode(2);
    auto p_node_3 = r_test_model_part.pGetNode(3);

    // Keep the stiffness matrix constant during the iterations
    // and linearize the first iteration on the previous step's converged state
    p_strategy->SetUpdateStiffnessAtEachIteration(false);
    p_strategy->SetUseOldStiffnessInFirstIteration(true);

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    // Note that when the stiffness matrix is kept constant during the iterations, the matrix linearized on
    // the previous step's state is kept for the entire solution step (i.e., it is not the one left from the
    // previous step, and it is not rebuilt on the current state at the second iteration)
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the previous step's state is a solution of the problem, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the solution is brought back to the previous step's converged state
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), u_2_star, 1.0e-3);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), u_3_star, 1.0e-3);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstStepEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part (note that the problem is linear)
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy and linearize the first iteration on the (zero) previous step's state
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);
    p_strategy->SetUseOldStiffnessInFirstIteration(true);

    // Solve the first solution step
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear, the correction of the fixed DOF increment must provide the exact solution in one iteration
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check the solution
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstIterationWithFixedMasterConstraint, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create a tie constraint between the last node and a fixed ("flying") master node
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    auto& r_master_node = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, 1.0, 0.0);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Apply Dirichlet BCs (the master DOF is fixed)
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->Fix(DISTANCE);
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_5->Fix(DISTANCE);

    // Solve the first solution step and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 4.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);

    // Advance to a new solution step and change the fixed master BC
    r_test_model_part.CloneTimeStep();
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear and the fixed master increment is corrected, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check the solution
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 7.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstIterationWithFreeFlyingMasterConstraint, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create a tie constraint between the last node and a free ("flying") master node
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    auto& r_master_node = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, 1.0, 0.0);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Solve the first solution step and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 3.5, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 5.5, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 5.5, 1.0e-10);

    // Advance to a new solution step and change the Dirichlet BC
    r_test_model_part.CloneTimeStep();
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();

    // Emulate a bad (but constraint-consistent) prediction on the free flying master and its slave
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    r_slave_node.FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear, a single iteration is enough to converge regardless of the prediction
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check the solution
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 4.5, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 6.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 6.5, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 6.5, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessWithEffectiveDofSetChange, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create the scheme (note that the effective DOFs are reformed at each step as the constraints change)
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        },
        "reform_effective_dofs_at_each_step" : true
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Solve the first solution step (without constraints)
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 3.5, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 5.5, 1.0e-10);

    // Advance to a new solution step and add a constraint with a new flying master
    // Note that this changes the effective DOF set with respect to the previous step
    r_test_model_part.CloneTimeStep();
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    auto& r_master_node = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, 1.0, 2.0);

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check the solution (note that the new constraint imposes u_4 = u_5 + 2)
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 3.5, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 5.5, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 3.5, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessFlyingDofBuildState, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create a tie constraint between the last node and a fixed ("flying") master node
    auto p_node_4 = r_test_model_part.CreateNewNode(4, 0.0, 0.0, 0.0);
    p_node_4->AddDof(DISTANCE);
    auto& r_slave_node = r_test_model_part.GetNode(3);
    auto& r_master_node = r_test_model_part.GetNode(4);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, 1.0, 0.0);

    // Create the scheme (note that this records the fixed flying master value each time the system is built)
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    using ProbeSchemeType = BuildStateProbeStaticScheme<Future::SerialLinearAlgebraTraits>;
    auto p_scheme = Kratos::make_shared<ProbeSchemeType>(r_test_model_part, scheme_settings, std::vector<Node::Pointer>{p_node_4});

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);
    p_node_4->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_4->Fix(DISTANCE);

    // Solve the first solution step and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    // Advance to a new solution step and change the fixed flying master BC
    r_test_model_part.CloneTimeStep();
    p_node_4->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;

    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();

    // The RHS-only build of the initialization is done at the current (predicted) state
    p_strategy->InitializeSolutionStep();
    const std::size_t n_events_before_solve = p_scheme->mProbeEvents.size();
    KRATOS_CHECK_GREATER(n_events_before_solve, 0);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents.back().type, ProbeSchemeType::ProbeEventType::BuildRhsOnly);
    KRATOS_CHECK_NEAR(p_scheme->mProbeEvents.back().values[0], 2.0, 1.0e-10);

    KRATOS_CHECK(p_strategy->SolveSolutionStep());

    // The effective-only master must be rolled back to its previous step value for the old state build
    // and restored to its current value afterward
    KRATOS_CHECK_GREATER(p_scheme->mProbeEvents.size(), n_events_before_solve + 2);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[n_events_before_solve].type, ProbeSchemeType::ProbeEventType::Update);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[n_events_before_solve + 1].type, ProbeSchemeType::ProbeEventType::Build);
    KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[n_events_before_solve + 1].values[0], 1.0, 1.0e-10);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[n_events_before_solve + 2].type, ProbeSchemeType::ProbeEventType::Update);
    KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[n_events_before_solve + 2].values[0], 2.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_4->FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessLinearizationPoint, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Activate the nonlinearity (the element reacts with the FLAG_VARIABLE)
    const double react_flag = 0.02;
    r_test_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, react_flag);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Solve the first solution step and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    auto p_node_2 = r_test_model_part.pGetNode(2);
    auto p_node_3 = r_test_model_part.pGetNode(3);
    const double u_2_star = p_node_2->FastGetSolutionStepValue(DISTANCE);
    const double u_3_star = p_node_3->FastGetSolutionStepValue(DISTANCE);

    // Advance to a new solution step
    r_test_model_part.CloneTimeStep();

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    const double prediction_increment = 1.0;
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += prediction_increment;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += prediction_increment;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the previous step's state is a solution of the problem, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);

    // Check that the standard LHS that has been solved is the tangent evaluated at the previous step's converged state
    // Note that the LHS has not been rebuilt after the first iteration as the solution converged in a single iteration
    const auto& r_strategy_data_container = p_strategy->GetImplicitStrategyData();
    const auto p_lin_sys = r_strategy_data_container.pGetLinearSystem();
    const auto& r_lhs = *(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS));
    const std::size_t eq_id_1 = p_node_1->GetDof(DISTANCE).EquationId();
    const std::size_t eq_id_2 = p_node_2->GetDof(DISTANCE).EquationId();
    const std::size_t eq_id_3 = p_node_3->GetDof(DISTANCE).EquationId();
    const double aux = 1.0 / elem_size;
    const double expected_diag_2 = 2.0 * aux + 6.0 * react_flag * u_2_star * u_2_star;
    KRATOS_CHECK_NEAR(r_lhs(eq_id_2, eq_id_2), expected_diag_2, 1.0e-10);
    const double expected_diag_3 = aux + 3.0 * react_flag * u_3_star * u_3_star;
    KRATOS_CHECK_NEAR(r_lhs(eq_id_3, eq_id_3), expected_diag_3, 1.0e-10);
    const double expected_diag_1 = aux + 3.0 * react_flag * 1.0 * 1.0;
    KRATOS_CHECK_NEAR(r_lhs(eq_id_1, eq_id_1), expected_diag_1, 1.0e-10);
    KRATOS_CHECK_NEAR(r_lhs(eq_id_2, eq_id_3), -aux, 1.0e-10);
    KRATOS_CHECK_NEAR(r_lhs(eq_id_3, eq_id_2), -aux, 1.0e-10);
    KRATOS_CHECK_NEAR(r_lhs(eq_id_1, eq_id_2), -aux, 1.0e-10);
    KRATOS_CHECK_NEAR(r_lhs(eq_id_2, eq_id_1), -aux, 1.0e-10);
    KRATOS_CHECK(!r_lhs.Has(eq_id_1, eq_id_3));
    KRATOS_CHECK(!r_lhs.Has(eq_id_3, eq_id_1));

    // Check that the assembled tangent is not the one corresponding to the (perturbed) predicted state
    const double u_2_pred = u_2_star + prediction_increment;
    const double u_3_pred = u_3_star + prediction_increment;
    KRATOS_CHECK_GREATER(std::abs(r_lhs(eq_id_2, eq_id_2) - (2.0 * aux + 6.0 * react_flag * u_2_pred * u_2_pred)), 1.0e-2);
    KRATOS_CHECK_GREATER(std::abs(r_lhs(eq_id_3, eq_id_3) - (aux + 3.0 * react_flag * u_3_pred * u_3_pred)), 1.0e-2);

    p_strategy->FinalizeSolutionStep();
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessChangedBcNonlinear, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the two test model parts (one linearized on the previous iteration and one with full Newton-Raphson)
    Model test_model;
    auto& r_old_stiffness_model_part = test_model.CreateModelPart("OldStiffnessModelPart");
    auto& r_full_newton_model_part = test_model.CreateModelPart("FullNewtonModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_old_stiffness_model_part);
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_full_newton_model_part);

    // Activate the nonlinearity (the element reacts with the FLAG_VARIABLE)
    r_old_stiffness_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, 0.02);
    r_full_newton_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, 0.02);

    // Apply Dirichlet BCs
    auto p_old_stiffness_node_1 = r_old_stiffness_model_part.pGetNode(1);
    p_old_stiffness_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_old_stiffness_node_1->Fix(DISTANCE);
    auto p_full_newton_node_1 = r_full_newton_model_part.pGetNode(1);
    p_full_newton_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_full_newton_node_1->Fix(DISTANCE);

    // Create the old stiffness scheme, solver, convergence criteria and strategy
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_old_stiffness_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_old_stiffness_model_part, scheme_settings);

    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_old_stiffness_linear_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-12,
        "relative_tolerance" : 1.0e-12
    })");
    auto p_old_stiffness_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_old_stiffness_model_part, convergence_criteria_settings);

    auto p_old_stiffness_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(
        r_old_stiffness_model_part, p_old_stiffness_scheme, p_old_stiffness_linear_solver, p_old_stiffness_conv_criteria, 30);

    // Create the full Newton-Raphson scheme, solver, convergence criteria and strategy
    auto p_full_newton_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_full_newton_model_part, scheme_settings);
    typename LinearSolverType::Pointer p_full_newton_linear_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);
    auto p_full_newton_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_full_newton_model_part, convergence_criteria_settings);

    auto p_full_newton_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(
        r_full_newton_model_part, p_full_newton_scheme, p_full_newton_linear_solver, p_full_newton_conv_criteria, 30);

    // Solve the first solution step in both strategies and check that the converged states match
    p_old_stiffness_strategy->Initialize();
    p_old_stiffness_strategy->Check();
    p_old_stiffness_strategy->Predict();
    p_old_stiffness_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_old_stiffness_strategy->SolveSolutionStep());
    p_old_stiffness_strategy->FinalizeSolutionStep();

    p_full_newton_strategy->Initialize();
    p_full_newton_strategy->Check();
    p_full_newton_strategy->Predict();
    p_full_newton_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_full_newton_strategy->SolveSolutionStep());
    p_full_newton_strategy->FinalizeSolutionStep();

    for (std::size_t i_node = 1; i_node <= num_elems + 1; ++i_node) {
        KRATOS_CHECK_NEAR(
            r_old_stiffness_model_part.GetNode(i_node).FastGetSolutionStepValue(DISTANCE),
            r_full_newton_model_part.GetNode(i_node).FastGetSolutionStepValue(DISTANCE),
            1.0e-8);
    }

    // Advance to a new solution step and change the Dirichlet BC
    r_old_stiffness_model_part.CloneTimeStep();
    r_full_newton_model_part.CloneTimeStep();
    p_old_stiffness_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;
    p_full_newton_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    // Note that in this case the previous step's state is not a solution of the new step as the BC has changed
    p_old_stiffness_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_old_stiffness_strategy->Predict();
    p_old_stiffness_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_old_stiffness_strategy->SolveSolutionStep());
    const unsigned int old_stiffness_iterations = r_old_stiffness_model_part.GetProcessInfo()[NL_ITERATION_NUMBER];
    p_old_stiffness_strategy->FinalizeSolutionStep();

    // Solve the same solution step with full Newton-Raphson as a reference
    p_full_newton_strategy->Predict();
    p_full_newton_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_full_newton_strategy->SolveSolutionStep());
    const unsigned int full_newton_iterations = r_full_newton_model_part.GetProcessInfo()[NL_ITERATION_NUMBER];
    p_full_newton_strategy->FinalizeSolutionStep();

    // Both strategies must require more than one iteration and converge to the same solution
    KRATOS_CHECK_GREATER(old_stiffness_iterations, 1);
    KRATOS_CHECK_GREATER(full_newton_iterations, 1);
    for (std::size_t i_node = 1; i_node <= num_elems + 1; ++i_node) {
        KRATOS_CHECK_NEAR(
            r_old_stiffness_model_part.GetNode(i_node).FastGetSolutionStepValue(DISTANCE),
            r_full_newton_model_part.GetNode(i_node).FastGetSolutionStepValue(DISTANCE),
            1.0e-8);
    }
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInFirstStepWithFixedMasterConstraint, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part (note that the problem is linear)
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create a tie constraint between the last node and a fixed ("flying") master node
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    auto& r_master_node = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, 1.0, 0.0);

    // Create the probe scheme (note that this records the value of the slave and fixed flying master each time the system is built or updated)
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    using ProbeSchemeType = BuildStateProbeStaticScheme<Future::SerialLinearAlgebraTraits>;
    auto p_scheme = Kratos::make_shared<ProbeSchemeType>(r_test_model_part, scheme_settings, std::vector<Node::Pointer>{r_test_model_part.pGetNode(4), p_node_5});

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy and linearize the first iteration on the (zero) previous step's state
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);
    p_strategy->SetUseOldStiffnessInFirstIteration(true);

    // Apply Dirichlet BCs (the master DOF is fixed)
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->Fix(DISTANCE);
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_5->Fix(DISTANCE);

    // Initialize the first solution step
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();

    // Clear the probe events so that only the solve ones are checked
    p_scheme->mProbeEvents.clear();

    // Solve the first solution step
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear and the fixed master increment is corrected, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the old-state build and the rollback are done at the (zero) previous step's state
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents.size(), 5);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[0].type, ProbeSchemeType::ProbeEventType::Update);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[1].type, ProbeSchemeType::ProbeEventType::Build);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[2].type, ProbeSchemeType::ProbeEventType::Update);
    for (std::size_t i_probe = 0; i_probe < 2; ++i_probe) {
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[0].values[i_probe], 0.0, 1.0e-10);
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[1].values[i_probe], 0.0, 1.0e-10);
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[2].values[i_probe], 1.0, 1.0e-10);
    }

    // Check the solution
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 4.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessWithFixedMasterConstraintBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part (note that the problem is linear)
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create a tie constraint between the last node and a fixed ("flying") master node
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    auto& r_master_node = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, 1.0, 0.0);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "block_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Apply Dirichlet BCs (the master DOF is fixed)
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->Fix(DISTANCE);
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_5->Fix(DISTANCE);

    // Solve the first solution step
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 4.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-10);

    // Advance to a new solution step and change the fixed master BC
    r_test_model_part.CloneTimeStep();
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear and the fixed master increment is corrected, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check the solution
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 7.0/3.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessBuildStateAllDofs, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part (note that the problem is linear)
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create a tie constraint between node 3 and a fixed ("flying") master node 6,
    // and another one between node 4 and a free ("flying") master node 5
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    auto p_node_6 = r_test_model_part.CreateNewNode(6, 0.0, 0.0, 0.0);
    p_node_6->AddDof(DISTANCE);
    auto& r_slave_node_3 = r_test_model_part.GetNode(3);
    auto& r_slave_node_4 = r_test_model_part.GetNode(4);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, *p_node_6, DISTANCE, r_slave_node_3, DISTANCE, 1.0, 0.0);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 2, *p_node_5, DISTANCE, r_slave_node_4, DISTANCE, 1.0, 0.0);

    // Create the probe scheme (note that this records the value of the two slaves and the two flying masters each time the system is built or updated)
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    using ProbeSchemeType = BuildStateProbeStaticScheme<Future::SerialLinearAlgebraTraits>;
    const std::vector<Node::Pointer> probe_nodes = {
        r_test_model_part.pGetNode(3),
        r_test_model_part.pGetNode(4),
        p_node_5,
        p_node_6
    };
    auto p_scheme = Kratos::make_shared<ProbeSchemeType>(r_test_model_part, scheme_settings, probe_nodes);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);
    p_node_6->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_6->Fix(DISTANCE);

    // Solve the first solution step and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    const double u_3_star = r_slave_node_3.FastGetSolutionStepValue(DISTANCE);
    const double u_4_star = r_slave_node_4.FastGetSolutionStepValue(DISTANCE);
    const double u_5_star = p_node_5->FastGetSolutionStepValue(DISTANCE);
    const double u_6_star = p_node_6->FastGetSolutionStepValue(DISTANCE);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 1.5, 1.0e-10);
    KRATOS_CHECK_NEAR(u_3_star, 1.0, 1.0e-10);
    KRATOS_CHECK_NEAR(u_4_star, 1.5, 1.0e-10);
    KRATOS_CHECK_NEAR(u_5_star, 1.5, 1.0e-10);
    KRATOS_CHECK_NEAR(u_6_star, 1.0, 1.0e-10);

    // Advance to a new solution step and change the fixed flying master BC
    r_test_model_part.CloneTimeStep();
    p_node_6->FastGetSolutionStepValue(DISTANCE, 0) = 2.0;

    // Solve the second solution step linearizing the first iteration on the previous step's converged state
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    p_strategy->Predict();

    // Emulate a bad (but constraint-consistent) prediction on the free flying master and its slave
    const double free_master_increment = 0.25;
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) += free_master_increment;
    r_slave_node_4.FastGetSolutionStepValue(DISTANCE, 0) += free_master_increment;

    p_strategy->InitializeSolutionStep();

    // Clear the probe events so that only the solve ones are checked
    p_scheme->mProbeEvents.clear();

    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // As the problem is linear and the predictions are constraint-consistent, a single iteration is enough to converge
    KRATOS_CHECK_EQUAL(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);

    // Check the event sequence of the solution step
    // Note that the old-state build must see the previous step's values for all the DOFs, while the restore
    // must see the current (predicted) values
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents.size(), 5);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[0].type, ProbeSchemeType::ProbeEventType::Update);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[1].type, ProbeSchemeType::ProbeEventType::Build);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[2].type, ProbeSchemeType::ProbeEventType::Update);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[3].type, ProbeSchemeType::ProbeEventType::Update);
    KRATOS_CHECK_EQUAL(p_scheme->mProbeEvents[4].type, ProbeSchemeType::ProbeEventType::BuildRhsOnly);

    const std::vector<double> previous_values = {u_3_star, u_4_star, u_5_star, u_6_star};
    const std::vector<double> predicted_values = {2.0, u_4_star + free_master_increment, u_5_star + free_master_increment, 2.0};
    const std::vector<double> solution_values = {2.0, 2.5, 2.5, 2.0};
    for (std::size_t i_probe = 0; i_probe < probe_nodes.size(); ++i_probe) {
        // Rollback update and old-state build
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[0].values[i_probe], previous_values[i_probe], 1.0e-10);
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[1].values[i_probe], previous_values[i_probe], 1.0e-10);
        // Restore update (note that the update is recorded before applying the increment, which is zero in this case)
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[2].values[i_probe], predicted_values[i_probe], 1.0e-10);
        // Solution update (again recorded before applying the increment)
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[3].values[i_probe], predicted_values[i_probe], 1.0e-10);
        // Residual build after the solution update
        KRATOS_CHECK_NEAR(p_scheme->mProbeEvents[4].values[i_probe], solution_values[i_probe], 1.0e-10);
    }

    // Check the final solution
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_slave_node_3.FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
    KRATOS_CHECK_NEAR(r_slave_node_4.FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_5->FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_6->FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);

    p_strategy->FinalizeSolutionStep();
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyFrozenStiffnessWithSolutionCriteria, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Activate the nonlinearity (the element reacts with the FLAG_VARIABLE)
    r_test_model_part.GetProcessInfo().SetValue(FLAG_VARIABLE, 0.02);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria (note that this one does not require rebuilding the residual)
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "variable_name" : "DISTANCE",
        "absolute_tolerance" : 1.0e-9,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::SolutionCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);

    // Solve the first solution step (from zero) and get the converged state
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    p_strategy->FinalizeSolutionStep();

    const double u_2_star = r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE);
    const double u_3_star = r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE);

    // Advance to a new solution step and keep the stiffness matrix constant during the iterations
    // Note that the old stiffness option is kept disabled so that more than one iteration is required
    r_test_model_part.CloneTimeStep();
    auto p_node_2 = r_test_model_part.pGetNode(2);
    auto p_node_3 = r_test_model_part.pGetNode(3);
    p_strategy->SetUpdateStiffnessAtEachIteration(false);
    p_strategy->SetUseOldStiffnessInFirstIteration(false);
    p_strategy->Predict();

    // Emulate a (bad) prediction on the free DOFs (note that the prediction is applied after Predict)
    p_node_2->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;
    p_node_3->FastGetSolutionStepValue(DISTANCE, 0) += 1.0;

    p_strategy->InitializeSolutionStep();
    KRATOS_CHECK(p_strategy->SolveSolutionStep());
    // The second and following iterations must use the RHS-only build of the frozen stiffness branch
    KRATOS_CHECK_GREATER(r_test_model_part.GetProcessInfo()[NL_ITERATION_NUMBER], 1);
    p_strategy->FinalizeSolutionStep();

    // Check that the solution converges back to the previous step's converged state
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), u_2_star, 1.0e-3);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), u_3_star, 1.0e-3);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyOldStiffnessInsufficientBufferSize, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_1->Fix(DISTANCE);

    // Create the scheme
    Parameters scheme_settings = Parameters(R"({
        "build_settings" : {
            "name" : "elimination_builder"
        }
    })");
    auto p_scheme = Kratos::make_shared<Future::StaticScheme<Future::SerialLinearAlgebraTraits>>(r_test_model_part, scheme_settings);

    // Create the linear solver
    Parameters amgcl_settings = Parameters(R"({
    })");
    using AMGCLSolverType = Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>;
    using LinearSolverType = Future::LinearSolver<Future::SerialLinearAlgebraTraits>;
    typename LinearSolverType::Pointer p_amgcl_solver = Kratos::make_shared<AMGCLSolverType>(amgcl_settings);

    // Create the convergence criteria
    Parameters convergence_criteria_settings = Parameters(R"({
        "echo_level" : 1,
        "absolute_tolerance" : 1.0e-4,
        "relative_tolerance" : 1.0e-6
    })");
    auto p_conv_criteria = Kratos::make_shared<Future::ResidualCriteria<Future::SerialLinearAlgebraTraits>>(r_test_model_part, convergence_criteria_settings);

    // Create the strategy (note that the old stiffness flag is set after the Check)
    auto p_strategy = Kratos::make_unique<Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver, p_conv_criteria, 30);
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();

    // Reduce the buffer size and enable the old stiffness option
    r_test_model_part.SetBufferSize(1);
    p_strategy->SetUseOldStiffnessInFirstIteration(true);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        p_strategy->SolveSolutionStep(),
        "To use the 'use_old_stiffness_in_first_iteration' option a minimum buffer size of 2 is required");
#endif
}

KRATOS_TEST_CASE_IN_SUITE(NewtonRaphsonStrategyNameAndDefaultParameters, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    using StrategyType = Future::NewtonRaphsonStrategy<Future::SerialLinearAlgebraTraits>;

    KRATOS_CHECK_EQUAL(StrategyType::Name(), "newton_raphson_strategy");

    // Note that this also checks that the default parameters raw string can be parsed
    StrategyType strategy;
    const auto default_parameters = strategy.GetDefaultParameters();
    KRATOS_CHECK_EQUAL(default_parameters["max_iteration"].GetInt(), 10);
    KRATOS_CHECK(default_parameters["update_stiffness_at_each_iteration"].GetBool());
    KRATOS_CHECK(!default_parameters["use_old_stiffness_in_first_iteration"].GetBool());
#endif
}

}  // namespace Kratos::Testing.

