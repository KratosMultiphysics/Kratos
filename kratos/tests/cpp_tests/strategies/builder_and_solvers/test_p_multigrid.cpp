//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Máté Kelemen
//

// System includes
#include <iostream>

// Project includes
#include "testing/testing.h"
#include "containers/model.h"
#include "constraints/linear_master_slave_constraint.h"
#include "geometries/triangle_2d_6.h"
#include "spaces/ublas_space.h"
#include "tests/test_utilities/test_laplacian_element.h"
#include "utilities/math_utils.h"

// Polynomial multigrid includes
#include "solving_strategies/builder_and_solvers/p_multigrid/augmented_lagrange_constraint_assembler.hpp"
#include "solving_strategies/builder_and_solvers/p_multigrid/p_grid.hpp"
#include "solving_strategies/builder_and_solvers/p_multigrid/p_multigrid_builder_and_solver.hpp"
#include "solving_strategies/builder_and_solvers/p_multigrid/sparse_utilities.hpp"
#include "solving_strategies/builder_and_solvers/p_multigrid/status_stream.hpp"


namespace Kratos::Testing
{


namespace test_helpers
{


using SparseSpaceType = TUblasSparseSpace<double>;
using DenseSpaceType = TUblasDenseSpace<double>;
using MatrixType = typename SparseSpaceType::MatrixType;
using VectorType = typename SparseSpaceType::VectorType;


/// @brief Build a full (dense-pattern) sparse matrix with the provided diagonal value.
MatrixType MakeIdentityMatrix(std::size_t Size, double DiagonalValue = 1.0)
{
    std::vector<CSRHashSet<std::size_t>> rows(Size);
    for (std::size_t i_row=0ul; i_row<Size; ++i_row)
        for (std::size_t i_column=0ul; i_column<Size; ++i_column)
            rows[i_row].insert(i_column);

    MatrixType matrix;
    MakeSparseTopology<false,double>(rows, Size, matrix, false);

    for (std::size_t i_row=0ul; i_row<Size; ++i_row) {
        const auto i_entry_begin = matrix.index1_data()[i_row];
        const auto i_entry_end = matrix.index1_data()[i_row + 1];
        for (auto i_entry=i_entry_begin; i_entry<i_entry_end; ++i_entry) {
            matrix.value_data()[i_entry] = (matrix.index2_data()[i_entry] == i_row)
                ? DiagonalValue
                : 0.0;
        }
    }

    return matrix;
}


} // namespace test_helpers


KRATOS_TEST_CASE_IN_SUITE(PMGCoarseAugmentedLagrangePenaltyIsNotDoubled, KratosCoreFastSuite)
{
    using namespace test_helpers;

    Model model;
    ModelPart& r_model_part = model.CreateModelPart("test");
    r_model_part.SetBufferSize(1);
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    r_model_part.AddNodalSolutionStepVariable(REACTION_X);

    // A single quadratic triangle. Fine dofs 0,1,2 are the vertices and
    // fine dofs 3,4,5 are the edge midpoints (0,1), (1,2) and (2,0).
    auto p_node_1 = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_node_2 = r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto p_node_3 = r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    auto p_node_4 = r_model_part.CreateNewNode(4, 0.5, 0.0, 0.0);
    auto p_node_5 = r_model_part.CreateNewNode(5, 0.5, 0.5, 0.0);
    auto p_node_6 = r_model_part.CreateNewNode(6, 0.0, 0.5, 0.0);

    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(TEMPERATURE, REACTION_X);
    }

    auto p_geometry = make_shared<Triangle2D6<Node>>(
        p_node_1, p_node_2, p_node_3, p_node_4, p_node_5, p_node_6);
    r_model_part.AddElement(make_intrusive<TestLaplacianElement>(1ul, p_geometry));

    // Constraint: u_0 == u_1.
    r_model_part.CreateNewMasterSlaveConstraint(
        "LinearMasterSlaveConstraint",
        1ul,
        *p_node_1,
        TEMPERATURE,
        *p_node_2,
        TEMPERATURE,
        1.0,
        0.0);

    // Build the parent dof set. Dofs are numbered in the order of the node ids,
    // which coincides with the fine dof indices used by the restriction operator.
    PointerVectorSet<Dof<double>> dofs;
    for (auto& r_node : r_model_part.Nodes()) {
        dofs.insert(dofs.end(), r_node.pGetDof(TEMPERATURE));
    }
    Dof<double>::IndexType i_dof = 0;
    for (auto& r_dof : dofs) {
        r_dof.SetEquationId(i_dof++);
    }

    // Set up the parent constraint assembler and assemble the constraint equation.
    using ALAssemblerType = AugmentedLagrangeConstraintAssembler<SparseSpaceType, DenseSpaceType>;
    ALAssemblerType parent_assembler(
        Parameters(R"({
            "method" : "augmented_lagrange",
            "penalty_factor" : 1.0,
            "tolerance" : 1e-12,
            "max_iterations" : 1,
            "verbosity" : 0
        })"),
        "parent");

    parent_assembler.AllocateConstraints(
        r_model_part.MasterSlaveConstraints().begin(),
        r_model_part.MasterSlaveConstraints().end(),
        r_model_part.GetProcessInfo(),
        dofs.begin(),
        dofs.end());

    // AllocateSystem extends the LHS sparsity pattern for the penalty term and
    // initializes the Hessian as scratch storage. Assemble below fills the actual
    // geometric stiffness (zero for linear constraints).
    MatrixType dummy_lhs = MakeIdentityMatrix(dofs.size());
    VectorType dummy_vector = ZeroVector(dofs.size());
    parent_assembler.AllocateSystem(dummy_lhs, dummy_vector, dummy_vector, dofs);
    parent_assembler.Assemble(
        r_model_part.MasterSlaveConstraints(),
        r_model_part.GetProcessInfo(),
        dofs.begin(),
        dofs.end(),
        true,
        true);

    // The parent system used by the coarse grid: A = identity, r = [1, ..., 6].
    MatrixType parent_lhs = MakeIdentityMatrix(dofs.size());
    VectorType parent_solution = ZeroVector(dofs.size());
    VectorType parent_residual = ZeroVector(dofs.size());
    for (std::size_t i_component=0ul; i_component<parent_residual.size(); ++i_component) {
        parent_residual[i_component] = static_cast<double>(i_component + 1ul);
    }
    VectorType parent_update = ZeroVector(dofs.size());

    // Construct a two-grid hierarchy with augmented Lagrange constraints on the coarse grid.
    // The tolerance is set large enough to force exactly one coarse constraint iteration.
    Parameters coarse_settings = Parameters(R"({
        "max_depth" : 1,
        "precision" : "double",
        "verbosity" : 0,
        "constraint_imposition_settings" : {
            "method" : "augmented_lagrange",
            "penalty_factor" : 1.0,
            "tolerance" : 1e30,
            "max_iterations" : 1,
            "verbosity" : 0
        }
    })");
    Parameters smoother_settings = Parameters(R"({"solver_type" : "skyline_lu_factorization"})");
    Parameters leaf_settings = Parameters(R"({"solver_type" : "skyline_lu_factorization"})");
    Parameters diagonal_scaling_settings = Parameters(R"("norm")");

    PGrid<SparseSpaceType,DenseSpaceType> coarse_grid(
        coarse_settings,
        smoother_settings,
        leaf_settings,
        diagonal_scaling_settings);

    coarse_grid.Assemble<true,true,SparseSpaceType>(
        r_model_part,
        &parent_lhs,
        &parent_residual,
        parent_assembler,
        dofs);
    coarse_grid.ApplyConstraints();
    coarse_grid.ApplyDirichletConditions(dofs.begin(), dofs.end());
    coarse_grid.Initialize<SparseSpaceType>(
        r_model_part,
        parent_lhs,
        parent_solution,
        parent_residual);

    PMultigridBuilderAndSolver<SparseSpaceType,DenseSpaceType> builder;
    PMGStatusStream stream(
        std::cout,
        builder,
        r_model_part,
        parent_lhs,
        parent_solution,
        parent_residual,
        false);

    coarse_grid.ApplyCoarseCorrection<SparseSpaceType>(
        parent_update,
        parent_residual,
        parent_assembler,
        stream);

    // Expected coarse correction, computed by hand.
    // Fine restriction operator (coarse vertex rows x fine dofs):
    //   [1, 0, 0, 0.5, 0.5, 0]
    //   [0, 1, 0, 0.5, 0,   0.5]
    //   [0, 0, 1, 0,   0.5, 0.5]
    Matrix R = ZeroMatrix(3, 6);
    R(0,0) = 1.0; R(0,3) = 0.5; R(0,5) = 0.5;
    R(1,1) = 1.0; R(1,3) = 0.5; R(1,4) = 0.5;
    R(2,2) = 1.0; R(2,4) = 0.5; R(2,5) = 0.5;

    Matrix P = boost::numeric::ublas::trans(R);
    Matrix coarse_lhs = boost::numeric::ublas::prod(R, P); // parent LHS is the identity

    // Coarse constraint C_c = C_f * P with C_f = [1, -1, 0, 0, 0, 0].
    Matrix C_f = ZeroMatrix(1, 6);
    C_f(0,0) = 1.0;
    C_f(0,1) = -1.0;
    Matrix C_c = boost::numeric::ublas::prod(C_f, P);

    // The penalty must be applied exactly once.
    coarse_lhs += boost::numeric::ublas::prod(boost::numeric::ublas::trans(C_c), C_c);

    VectorType coarse_rhs = boost::numeric::ublas::prod(R, parent_residual);
    Matrix coarse_lhs_inverse;
    double determinant;
    MathUtils<double>::InvertMatrix(coarse_lhs, coarse_lhs_inverse, determinant);
    VectorType coarse_solution = boost::numeric::ublas::prod(coarse_lhs_inverse, coarse_rhs);
    VectorType expected_update = boost::numeric::ublas::prod(P, coarse_solution);

    KRATOS_EXPECT_VECTOR_NEAR(parent_update, expected_update, 1e-10);
}


} // namespace Kratos::Testing
