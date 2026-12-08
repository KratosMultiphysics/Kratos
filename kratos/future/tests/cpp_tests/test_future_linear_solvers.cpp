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

// Project includes
#include "testing/testing.h"
#include "future/containers/define_linear_algebra_serial.h"
#include "future/containers/linear_system.h"
#include "future/linear_operators/linear_operator.h"
#include "future/linear_solvers/amgcl_solver.h"
#include "future/linear_solvers/cg_solver.h"
#include "future/linear_solvers/eigen_sparse_lu_solver.h"
#include "future/linear_solvers/rigid_body_mode_pinning_solver.h"
#include "future/linear_solvers/skyline_lu_factorization_solver.h"

namespace Kratos::Testing
{

namespace
{
    std::size_t SetLinearSystem(
        CsrMatrix<>& rLHS,
        SystemVector<>& rRHS)
    {
        // Set the matrix map and assign it to the provided LHS matrix
        typename CsrMatrix<double>::MatrixMapType matrix_map;
        matrix_map[{0, 0}] = 10; matrix_map[{0, 3}] = -2;
        matrix_map[{1, 1}] = 8; matrix_map[{1, 2}] = -1;
        matrix_map[{2, 2}] = 5; matrix_map[{2, 1}] = -1; matrix_map[{2, 4}] = -2;
        matrix_map[{3, 3}] = 7; matrix_map[{3, 0}] = -2; matrix_map[{3, 4}] = -1;
        matrix_map[{4, 4}] = 6; matrix_map[{4, 2}] = -2; matrix_map[{4, 3}] = -1;
        rLHS = CsrMatrix<double>(matrix_map);

        // Set the RHS vector
        DenseVector<double> aux_data(5);
        aux_data[0] = 3.0;
        aux_data[1] = 7.0;
        aux_data[2] = 2.0;
        aux_data[3] = 5.0;
        aux_data[4] = 1.0;
        rRHS = SystemVector<>(aux_data);

        // Return the system size
        return rRHS.size();
    }
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversSkylineLUFactorizationSolver, KratosCoreFutureSuite)
{
    // Set up the system to be solved
    auto p_LHS = Kratos::make_shared<CsrMatrix<> >();
    auto p_RHS = Kratos::make_shared<SystemVector<> >();
    const std::size_t system_size = SetLinearSystem(*p_LHS, *p_RHS);
    auto p_sol = Kratos::make_shared<SystemVector<> >(system_size);
    Future::LinearSystem<Future::SerialLinearAlgebraTraits> linear_system(p_LHS, p_RHS, p_sol);

    // Set the linear solver to be tested
    Future::LinearSolver<Future::SerialLinearAlgebraTraits>::UniquePointer p_linear_solver = Kratos::make_unique<Future::SkylineLUFactorizationSolver<Future::SerialLinearAlgebraTraits>>();

    // Solve the problem
    p_linear_solver->Initialize(linear_system);
    p_linear_solver->InitializeSolutionStep(linear_system);
    p_linear_solver->PerformSolutionStep(linear_system);
    p_linear_solver->FinalizeSolutionStep(linear_system);

    // Check the obtained results
    std::vector<double> ref_sol = {0.487946221604, 0.979601298099, 0.836810384794, 0.93973110802, 0.602225312935};
    KRATOS_EXPECT_VECTOR_NEAR(p_sol->data(), ref_sol, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversEigenSparseLU, KratosCoreFutureSuite)
{
    // Set up the system to be solved
    auto p_LHS = Kratos::make_shared<CsrMatrix<> >();
    auto p_RHS = Kratos::make_shared<SystemVector<> >();
    const std::size_t system_size = SetLinearSystem(*p_LHS, *p_RHS);
    auto p_sol = Kratos::make_shared<SystemVector<> >(system_size);
    Future::LinearSystem<Future::SerialLinearAlgebraTraits> linear_system(p_LHS, p_RHS, p_sol);

    // Set the linear solver to be tested
    Future::LinearSolver<Future::SerialLinearAlgebraTraits>::UniquePointer p_linear_solver = Kratos::make_unique<Future::EigenSparseLUSolver<Future::SerialLinearAlgebraTraits>>();

    // Solve the problem
    p_linear_solver->Initialize(linear_system);
    p_linear_solver->InitializeSolutionStep(linear_system);
    p_linear_solver->PerformSolutionStep(linear_system);
    p_linear_solver->FinalizeSolutionStep(linear_system);

    // Check the obtained results
    std::vector<double> ref_sol = {0.487946221604, 0.979601298099, 0.836810384794, 0.93973110802, 0.602225312935};
    KRATOS_EXPECT_VECTOR_NEAR(p_sol->data(), ref_sol, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversEigenSparseLUSingularMatrix, KratosCoreFutureSuite)
{
    // Set up a singular system: the factorization must fail with an error
    auto p_LHS = Kratos::make_shared<CsrMatrix<> >();
    typename CsrMatrix<double>::MatrixMapType matrix_map;
    matrix_map[{0, 0}] = 1.0; matrix_map[{0, 1}] = 1.0;
    matrix_map[{1, 0}] = 1.0; matrix_map[{1, 1}] = 1.0;
    *p_LHS = CsrMatrix<double>(matrix_map);
    auto p_RHS = Kratos::make_shared<SystemVector<> >(2);
    (*p_RHS)[0] = 1.0; (*p_RHS)[1] = 1.0;
    auto p_sol = Kratos::make_shared<SystemVector<> >(2);
    Future::LinearSystem<Future::SerialLinearAlgebraTraits> linear_system(p_LHS, p_RHS, p_sol);

    // Set the linear solver to be tested
    Future::LinearSolver<Future::SerialLinearAlgebraTraits>::UniquePointer p_linear_solver = Kratos::make_unique<Future::EigenSparseLUSolver<Future::SerialLinearAlgebraTraits>>();

    // The factorization of the singular matrix must raise a Kratos error in InitializeSolutionStep
    p_linear_solver->Initialize(linear_system);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_linear_solver->InitializeSolutionStep(linear_system), "the LHS matrix is singular");
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversRigidBodyModePinningParameters, KratosCoreFutureSuite)
{
    // Default construction builds the default inner solver (skyline LU)
    Future::RigidBodyModePinningSolver<Future::SerialLinearAlgebraTraits> default_solver;

    // Construction from explicit parameters (inner solver and pinning settings)
    const Parameters pinning_settings(R"({
        "solver_type" : "rigid_body_mode_pinning",
        "inner_solver_settings" : {
            "solver_type" : "eigen_sparse_lu"
        },
        "residual_tolerance" : 1.0e-4,
        "use_element_topology" : false,
        "max_svd_candidates" : 64,
        "echo_level" : 0
    })");
    Future::RigidBodyModePinningSolver<Future::SerialLinearAlgebraTraits> parameter_solver(pinning_settings);
    KRATOS_EXPECT_NEAR(parameter_solver.GetResidualTolerance(), 1.0e-4, 1e-12);
    KRATOS_EXPECT_FALSE(parameter_solver.GetUseElementTopology());

    // An unknown inner solver type must raise a Kratos error
    const Parameters bad_settings(R"({
        "inner_solver_settings" : {
            "solver_type" : "not_a_solver"
        }
    })");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        Future::RigidBodyModePinningSolver<Future::SerialLinearAlgebraTraits> bad_solver(bad_settings),
        "unknown \"solver_type\" in \"inner_solver_settings\"");
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversCGSolver, KratosCoreFutureSuite)
{
    // Set up the system to be solved
    auto p_LHS = Kratos::make_shared<CsrMatrix<> >();
    auto p_RHS = Kratos::make_shared<SystemVector<> >();
    const std::size_t system_size = SetLinearSystem(*p_LHS, *p_RHS);
    auto p_sol = Kratos::make_shared<SystemVector<> >(system_size);
    p_sol->SetValue(0.0);
    Future::LinearSystem<Future::SerialLinearAlgebraTraits> linear_system(p_LHS, p_RHS, p_sol);

    // Set the linear solver to be tested
    Parameters cg_settings(R"({
        "solver_type" : "CG",
        "max_iteration" : 100,
        "tolerance" : 1e-6
    })");
    Future::LinearSolver<Future::SerialLinearAlgebraTraits>::UniquePointer p_linear_solver = Kratos::make_unique<Future::CGSolver<Future::SerialLinearAlgebraTraits>>(cg_settings);

    // Solve the problem
    p_linear_solver->Initialize(linear_system);
    p_linear_solver->InitializeSolutionStep(linear_system);
    p_linear_solver->PerformSolutionStep(linear_system);
    p_linear_solver->FinalizeSolutionStep(linear_system);

    // Check the obtained results
    std::vector<double> ref_sol = {0.487946221604, 0.979601298099, 0.836810384794, 0.93973110802, 0.602225312935};
    KRATOS_EXPECT_VECTOR_NEAR(p_sol->data(), ref_sol, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversCGSolverMultipleRhs, KratosCoreFutureSuite)
{
    // Set up the system to be solved
    auto p_LHS = Kratos::make_shared<CsrMatrix<> >();
    auto p_RHS = Kratos::make_shared<SystemVector<> >();
    const std::size_t system_size = SetLinearSystem(*p_LHS, *p_RHS);
    auto p_sol = Kratos::make_shared<SystemVector<> >(system_size);
    p_sol->SetValue(0.0);

    // Create a fake multiple RHS system
    auto p_sol_multi = Kratos::make_shared<DenseMatrix<double>>(system_size, 2);
    auto p_RHS_multi = Kratos::make_shared<DenseMatrix<double>>(system_size, 2);
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0;  j < system_size; ++j) {
            (*p_sol_multi)(j, i) = 0.0;
            (*p_RHS_multi)(j, i) = (*p_RHS)[j];
        }
    }
    Future::LinearSystem<Future::SerialLinearAlgebraTraits> linear_system;
    linear_system.pSetMatrix(p_LHS, Future::LinearSystemTags::SparseMatrixTag::LHS);
    linear_system.pSetMatrix(p_sol_multi, Future::LinearSystemTags::DenseMatrixTag::Dx);
    linear_system.pSetMatrix(p_RHS_multi, Future::LinearSystemTags::DenseMatrixTag::RHS);

    // Set the linear solver to be tested
    Parameters cg_settings(R"({
        "solver_type" : "CG",
        "max_iteration" : 100,
        "tolerance" : 1e-6,
        "multiple_solve" : true
    })");
    Future::LinearSolver<Future::SerialLinearAlgebraTraits>::UniquePointer p_linear_solver = Kratos::make_unique<Future::CGSolver<Future::SerialLinearAlgebraTraits>>(cg_settings);

    // Solve the problem
    p_linear_solver->Initialize(linear_system);
    p_linear_solver->InitializeSolutionStep(linear_system);
    p_linear_solver->PerformSolutionStep(linear_system);
    // p_linear_solver->FinalizeSolutionStep(linear_system);

    // Check the obtained results (the same for every column of the multisolve)
    std::vector<double> ref_sol = {0.487946221604, 0.979601298099, 0.836810384794, 0.93973110802, 0.602225312935};
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < system_size; ++j) {
            (*p_sol)[j] = (*p_sol_multi)(j,i);
        }
        KRATOS_EXPECT_VECTOR_NEAR(p_sol->data(), ref_sol, 1e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(FutureLinearSolversAmgcl, KratosCoreFutureSuite)
{
    // Set up the system to be solved
    auto p_LHS = Kratos::make_shared<CsrMatrix<> >();
    auto p_RHS = Kratos::make_shared<SystemVector<> >();
    const std::size_t system_size = SetLinearSystem(*p_LHS, *p_RHS);
    auto p_sol = Kratos::make_shared<SystemVector<> >(system_size);
    Future::LinearSystem<Future::SerialLinearAlgebraTraits> linear_system(p_LHS, p_RHS, p_sol);

    // Set the linear solver to be tested
    Parameters amgcl_settings(R"({
        "solver_type"                    : "AMGCL",
        "max_iteration"                  : 100,
        "verbosity"                      : 1,
        "tolerance"                      : 1e-6
    })");
    Future::LinearSolver<Future::SerialLinearAlgebraTraits>::UniquePointer p_linear_solver = Kratos::make_unique<Future::AMGCLSolver<Future::SerialLinearAlgebraTraits>>(amgcl_settings);

    // Solve the problem
    p_linear_solver->Initialize(linear_system);
    p_linear_solver->InitializeSolutionStep(linear_system);
    p_linear_solver->PerformSolutionStep(linear_system);
    p_linear_solver->FinalizeSolutionStep(linear_system);

    // Check the obtained results
    std::vector<double> ref_sol = {0.487946221604, 0.979601298099, 0.836810384794, 0.93973110802, 0.602225312935};
    KRATOS_EXPECT_VECTOR_NEAR(p_sol->data(), ref_sol, 1e-12);
}

}