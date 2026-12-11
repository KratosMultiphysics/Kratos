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
#include <limits>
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
#include "future/linear_solvers/skyline_lu_factorization_solver.h"
#include "future/solving_strategies/convergence_criteria/residual_criteria.h"
#include "future/solving_strategies/convergence_criteria/solution_criteria.h"
#include "future/solving_strategies/schemes/static_scheme.h"
#include "future/solving_strategies/strategies/linear_strategy.h"
#include "future/solving_strategies/strategies/newton_raphson_strategy.h"
#include "test_utilities/solving_strategies_test_utilities.h"
#endif

namespace Kratos::Testing
{

#ifdef KRATOS_USE_FUTURE
namespace
{

/**
 * @brief Auxiliary static scheme that records the value of a probe node each time the system is built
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

    BuildStateProbeStaticScheme(
        ModelPart& rModelPart,
        Parameters Settings,
        Node::Pointer pProbeNode)
        : BaseType(rModelPart, Settings),
          mpProbeNode(pProbeNode)
    {
    }

    void Build(
        MatrixType& rLHS,
        VectorType& rRHS) override
    {
        mBuildProbeValues.push_back(mpProbeNode->GetSolutionStepValue(DISTANCE));
        BaseType::Build(rLHS, rRHS);
    }

    void Build(VectorType& rRHS) override
    {
        mBuildProbeValues.push_back(mpProbeNode->GetSolutionStepValue(DISTANCE));
        BaseType::Build(rRHS);
    }

    std::vector<double> mBuildProbeValues;

private:

    Node::Pointer mpProbeNode;

};

} // namespace
#endif

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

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
    const auto& r_strategy_data_container = p_strategy->GetImplicitStrategyData();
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

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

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
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 3);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithJumpConstraintEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3
    // Create a constraint with jump to impose u_3 = u_1 + 2
    // Note that as u_1 is fixed to 1.0 this actually imposes the Laplacian solution
    // This checks the MPC with fixed DOF but ensuring a non-overconstrained and compatible system of equations
    const double jump = 2.0;
    const double weight = 1.0;
    auto& r_master_node = r_test_model_part.GetNode(1);
    auto& r_slave_node = r_test_model_part.GetNode(3);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, weight, jump);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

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
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 1);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 1);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 1);
    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.5, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithJumpConstraintBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 2;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3
    // Create a constraint with jump to impose u_3 = u_1 + 2
    // Note that as u_1 is fixed to 1.0 this actually imposes the Laplacian solution
    // This checks the MPC with fixed DOF but ensuring a non-overconstrained and compatible system of equations
    const double jump = 2.0;
    const double weight = 1.0;
    auto& r_master_node = r_test_model_part.GetNode(1);
    auto& r_slave_node = r_test_model_part.GetNode(3);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, weight, jump);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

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

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithPeriodicityConstraintEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3 -- u_4
    // Create a periodicity constraint with jump to impose u_4 = u_1 + 1
    const double jump = 1.0;
    const double weight = 1.0;
    auto& r_master_node = r_test_model_part.GetNode(1);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, weight, jump);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 0.0;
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
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 2);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 0.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 4.0/3.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithPeriodicityConstraintBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3 -- u_4
    // Create a periodicity constraint with jump to impose u_4 = u_1 + 1
    const double jump = 1.0;
    const double weight = 1.0;
    auto& r_master_node = r_test_model_part.GetNode(1);
    auto& r_slave_node = r_test_model_part.GetNode(4);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node, DISTANCE, r_slave_node, DISTANCE, weight, jump);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

    // Apply Dirichlet BCs
    auto p_node_1 = r_test_model_part.pGetNode(1);
    p_node_1->FastGetSolutionStepValue(DISTANCE, 0) = 0.0;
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
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 3);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 0.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 4.0/3.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 5.0/3.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithMultipleDofsConstraintsEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3 -- u_4
    // Create a constraint involving multiple master DOFs such that u_4 = 0.5*u_1 + 0.5*u_2 + 1.0
    std::vector<typename Dof<double>::Pointer> slave_dofs(1);
    std::vector<typename Dof<double>::Pointer> master_dofs(2);
    slave_dofs[0] = r_test_model_part.GetNode(4).pGetDof(DISTANCE);
    master_dofs[0] = r_test_model_part.GetNode(1).pGetDof(DISTANCE);
    master_dofs[1] = r_test_model_part.GetNode(2).pGetDof(DISTANCE);

    Vector jump_vector(1);
    jump_vector[0] = 1.0;

    Matrix relation_matrix(1, 2);
    relation_matrix(0,0) = 0.5;
    relation_matrix(0,1) = 0.5;

    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, master_dofs, slave_dofs, relation_matrix, jump_vector);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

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
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 2);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.5, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithMultipleDofsConstraintsBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3 -- u_4
    // Create a constraint involving multiple master DOFs such that u_4 = 0.5*u_1 + 0.5*u_2 + 1.0
    std::vector<typename Dof<double>::Pointer> slave_dofs(1);
    std::vector<typename Dof<double>::Pointer> master_dofs(2);
    slave_dofs[0] = r_test_model_part.GetNode(4).pGetDof(DISTANCE);
    master_dofs[0] = r_test_model_part.GetNode(1).pGetDof(DISTANCE);
    master_dofs[1] = r_test_model_part.GetNode(2).pGetDof(DISTANCE);

    Vector jump_vector(1);
    jump_vector[0] = 1.0;

    Matrix relation_matrix(1, 2);
    relation_matrix(0,0) = 0.5;
    relation_matrix(0,1) = 0.5;

    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, master_dofs, slave_dofs, relation_matrix, jump_vector);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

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
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 3);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 3);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 3.5, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 3.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithTieConstraintsEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create the nodes to apply the tie constraints
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    auto p_node_6 = r_test_model_part.CreateNewNode(6, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    p_node_6->AddDof(DISTANCE);

    // Mesh:  x    x ---- x ---- x ---- x    x
    // DOFs: u_5  u_1 -- u_2 -- u_3 -- u_4  u_6
    // Create a tie constraint at each side of the domain s.t. u_1 = u_5 and u_4 = u_6
    // Note that these nodes are not connected to the domain (i.e., are somehow "flying")
    const double jump = 0.0;
    const double weight = 1.0;

    auto& r_slave_node_a = r_test_model_part.GetNode(1);
    auto& r_master_node_a = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node_a, DISTANCE, r_slave_node_a, DISTANCE, weight, jump);

    auto& r_slave_node_b = r_test_model_part.GetNode(4);
    auto& r_master_node_b = r_test_model_part.GetNode(6);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 2, r_master_node_b, DISTANCE, r_slave_node_b, DISTANCE, weight, jump);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

    // Apply Dirichlet BCs to the tying ("flying") nodes
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_5->Fix(DISTANCE);

    p_node_6->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_6->Fix(DISTANCE);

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
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 2);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 2);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithTieConstraintsBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Create the nodes to apply the tie constraints
    auto p_node_5 = r_test_model_part.CreateNewNode(5, 0.0, 0.0, 0.0);
    auto p_node_6 = r_test_model_part.CreateNewNode(6, 0.0, 0.0, 0.0);
    p_node_5->AddDof(DISTANCE);
    p_node_6->AddDof(DISTANCE);

    // Mesh:  x    x ---- x ---- x ---- x    x
    // DOFs: u_5  u_1 -- u_2 -- u_3 -- u_4  u_6
    // Create a tie constraint at each side of the domain s.t. u_1 = u_5 and u_4 = u_6
    // Note that these nodes are not connected to the domain (i.e., are somehow "flying")
    const double jump = 0.0;
    const double weight = 1.0;

    auto& r_slave_node_a = r_test_model_part.GetNode(1);
    auto& r_master_node_a = r_test_model_part.GetNode(5);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, r_master_node_a, DISTANCE, r_slave_node_a, DISTANCE, weight, jump);

    auto& r_slave_node_b = r_test_model_part.GetNode(4);
    auto& r_master_node_b = r_test_model_part.GetNode(6);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 2, r_master_node_b, DISTANCE, r_slave_node_b, DISTANCE, weight, jump);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

    // Apply Dirichlet BCs to the tying ("flying") nodes
    p_node_5->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_5->Fix(DISTANCE);

    p_node_6->FastGetSolutionStepValue(DISTANCE, 0) = 1.0;
    p_node_6->Fix(DISTANCE);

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
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetVector(Future::LinearSystemTags::DenseVectorTag::RHS)->size(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size1(), 4);
    KRATOS_CHECK_EQUAL(p_eff_lin_sys->pGetMatrix(Future::LinearSystemTags::SparseMatrixTag::LHS)->size2(), 4);

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), 1.0, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithRigidBodyMotionConstraintEliminationBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3 -- u_4
    // Create an average constraint to enforce the average solution to be zero (i.e., no rigid body motion)
    // We do this as u_4 = - u_1 - u_2 - u_3 as u_1 + u_2 + u_3 + u_4 = u_1 + u_2 + u_3 + (- u_1 - u_2 - u_3) = 0
    typename LinearMasterSlaveConstraint::DofPointerVectorType slave_dofs(1);
    slave_dofs[0] = r_test_model_part.GetNode(4).pGetDof(DISTANCE);
    typename LinearMasterSlaveConstraint::DofPointerVectorType master_dofs(3);
    master_dofs[0] = r_test_model_part.GetNode(1).pGetDof(DISTANCE);
    master_dofs[1] = r_test_model_part.GetNode(2).pGetDof(DISTANCE);
    master_dofs[2] = r_test_model_part.GetNode(3).pGetDof(DISTANCE);
    Matrix relation_matrix(1,3);
    relation_matrix(0,0) = -1.0;
    relation_matrix(0,1) = -1.0;
    relation_matrix(0,2) = -1.0;
    Vector constant_vector = ZeroVector(1);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, master_dofs, slave_dofs, relation_matrix, constant_vector);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

    // Solve the problem
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    p_strategy->SolveSolutionStep();
    p_strategy->FinalizeSolutionStep();
    p_strategy->Clear();

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), -0.125, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 0.125, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 0.125, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), -0.125, 1.0e-12);
#endif
}

KRATOS_TEST_CASE_IN_SUITE(LinearStrategyWithRigidBodyMotionConstraintBlockBuild, KratosCoreFastSuite)
{
#ifdef KRATOS_USE_FUTURE
    // Set up the test model part
    Model test_model;
    auto& r_test_model_part = test_model.CreateModelPart("TestModelPart");
    const std::size_t num_elems = 3;
    const double elem_size = 1.0;
    SolvingStrategiesTestUtilities::SetUpTestModelPart1D(num_elems, elem_size, r_test_model_part);

    // Mesh:  x ---- x ---- x ---- x
    // DOFs: u_1 -- u_2 -- u_3 -- u_4
    // Create an average constraint to enforce the average solution to be zero (i.e., no rigid body motion)
    // We do this as u_4 = - u_1 - u_2 - u_3 as u_1 + u_2 + u_3 + u_4 = u_1 + u_2 + u_3 + (- u_1 - u_2 - u_3) = 0
    typename LinearMasterSlaveConstraint::DofPointerVectorType slave_dofs(1);
    slave_dofs[0] = r_test_model_part.GetNode(4).pGetDof(DISTANCE);
    typename LinearMasterSlaveConstraint::DofPointerVectorType master_dofs(3);
    master_dofs[0] = r_test_model_part.GetNode(1).pGetDof(DISTANCE);
    master_dofs[1] = r_test_model_part.GetNode(2).pGetDof(DISTANCE);
    master_dofs[2] = r_test_model_part.GetNode(3).pGetDof(DISTANCE);
    Matrix relation_matrix(1,3);
    relation_matrix(0,0) = -1.0;
    relation_matrix(0,1) = -1.0;
    relation_matrix(0,2) = -1.0;
    Vector constant_vector = ZeroVector(1);
    r_test_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint", 1, master_dofs, slave_dofs, relation_matrix, constant_vector);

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

    // Create the strategy
    Parameters strategy_settings = Parameters(R"({
    })");
    auto p_strategy = Kratos::make_unique<Future::LinearStrategy<Future::SerialLinearAlgebraTraits>>(r_test_model_part, p_scheme, p_amgcl_solver);

    // Solve the problem
    p_strategy->Initialize();
    p_strategy->Check();
    p_strategy->Predict();
    p_strategy->InitializeSolutionStep();
    p_strategy->SolveSolutionStep();
    p_strategy->FinalizeSolutionStep();
    p_strategy->Clear();

    // Check results
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(1).FastGetSolutionStepValue(DISTANCE), -0.125, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(2).FastGetSolutionStepValue(DISTANCE), 0.125, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(3).FastGetSolutionStepValue(DISTANCE), 0.125, 1.0e-12);
    KRATOS_CHECK_NEAR(r_test_model_part.GetNode(4).FastGetSolutionStepValue(DISTANCE), -0.125, 1.0e-12);
#endif
}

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
    auto p_scheme = Kratos::make_shared<ProbeSchemeType>(r_test_model_part, scheme_settings, p_node_4);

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
    const std::size_t n_builds_before_solve = p_scheme->mBuildProbeValues.size();
    KRATOS_CHECK_GREATER(n_builds_before_solve, 0);
    KRATOS_CHECK_NEAR(p_scheme->mBuildProbeValues.back(), 2.0, 1.0e-10);

    KRATOS_CHECK(p_strategy->SolveSolutionStep());

    // The effective-only master must be rolled back to its previous step value for the old state build
    // and restored to its current value afterward
    KRATOS_CHECK_GREATER(p_scheme->mBuildProbeValues.size(), n_builds_before_solve);
    KRATOS_CHECK_NEAR(p_scheme->mBuildProbeValues[n_builds_before_solve], 1.0, 1.0e-10);
    KRATOS_CHECK_NEAR(p_node_4->FastGetSolutionStepValue(DISTANCE), 2.0, 1.0e-10);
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

