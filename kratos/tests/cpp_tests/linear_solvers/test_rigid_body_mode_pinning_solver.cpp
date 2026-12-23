//
//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <array>
#include <cmath>

// External includes

// Project includes
#include "testing/testing.h"
#include "containers/model.h"
#include "includes/model_part.h"
#include "includes/variables.h"
#include "spaces/default_spaces.h"
#include "utilities/variable_utils.h"
#include "linear_solvers/rigid_body_mode_pinning_solver.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"

namespace Kratos::Testing
{

using SpaceType = TDefaultSparseSpace<double>;
using LocalSpaceType = TDefaultDenseSpace<double>;

/**
 * Free-floating 2D truss triangle: the stiffness matrix has the 3 rigid body modes (2 translations
 * and 1 rotation) as null space. For a right hand side in the range of the matrix the solver must
 * return a solution of the system with no rigid body content (minimum norm solution).
 */
KRATOS_TEST_CASE_IN_SUITE(RigidBodyModePinningSolverFreeFloatingTruss, KratosCoreFastSuite)
{
    Model current_model;
    ModelPart& r_model_part = current_model.CreateModelPart("Main");
    r_model_part.GetProcessInfo()[DOMAIN_SIZE] = 2;
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    const std::array<std::array<double, 2>, 3> coordinates{{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}}};
    for (std::size_t i = 0; i < 3; ++i) {
        r_model_part.CreateNewNode(i + 1, coordinates[i][0], coordinates[i][1], 0.0);
    }
    VariableUtils().AddDof(DISPLACEMENT_X, r_model_part);
    VariableUtils().AddDof(DISPLACEMENT_Y, r_model_part);

    ModelPart::DofsArrayType dof_set;
    for (std::size_t i = 0; i < 3; ++i) {
        auto it_node = r_model_part.NodesBegin() + i;
        auto p_dof_x = it_node->pGetDof(DISPLACEMENT_X);
        auto p_dof_y = it_node->pGetDof(DISPLACEMENT_Y);
        p_dof_x->SetEquationId(2 * i);
        p_dof_y->SetEquationId(2 * i + 1);
        dof_set.push_back(p_dof_x);
        dof_set.push_back(p_dof_y);
    }

    // Dense 6x6 truss stiffness matrix (EA = 1)
    constexpr std::size_t size = 6;
    std::array<std::array<double, size>, size> k{};
    const std::array<std::array<std::size_t, 2>, 3> bars{{{0, 1}, {1, 2}, {0, 2}}};
    for (const auto& r_bar : bars) {
        const double dx = coordinates[r_bar[1]][0] - coordinates[r_bar[0]][0];
        const double dy = coordinates[r_bar[1]][1] - coordinates[r_bar[0]][1];
        const double length = std::sqrt(dx * dx + dy * dy);
        const std::array<double, 2> t{dx / length, dy / length};
        for (std::size_t a = 0; a < 2; ++a) {
            for (std::size_t b = 0; b < 2; ++b) {
                const double sign = (a == b) ? 1.0 : -1.0;
                for (std::size_t i = 0; i < 2; ++i) {
                    for (std::size_t j = 0; j < 2; ++j) {
                        k[2 * r_bar[a] + i][2 * r_bar[b] + j] += sign * t[i] * t[j] / length;
                    }
                }
            }
        }
    }

    // Write the CSR arrays directly, valid for both the uBLAS and the Eigen backend matrix
    SpaceType::MatrixType A(size, size, size * size);
    {
        auto row_ptr = A.index1_data().begin();
        auto col_ptr = A.index2_data().begin();
        auto val_ptr = A.value_data().begin();
        row_ptr[0] = 0;
        std::size_t counter = 0;
        for (std::size_t i = 0; i < size; ++i) {
            for (std::size_t j = 0; j < size; ++j) {
                col_ptr[counter] = j;
                val_ptr[counter] = k[i][j];
                ++counter;
            }
            row_ptr[i + 1] = counter;
        }
        A.set_filled(size + 1, size * size);
    }

    // Right hand side in the range of A
    const std::array<double, size> u0{0.3, -0.1, 0.7, 0.2, -0.4, 0.5};
    SpaceType::VectorType b(size), x(size);
    SpaceType::SetToZero(x);
    for (std::size_t i = 0; i < size; ++i) {
        double value = 0.0;
        for (std::size_t j = 0; j < size; ++j) {
            value += k[i][j] * u0[j];
        }
        b[i] = value;
    }
    SpaceType::VectorType b_reference(b);

    using InnerSolverType = SkylineLUFactorizationSolver<SpaceType, LocalSpaceType>;
    RigidBodyModePinningSolver<SpaceType, LocalSpaceType> solver(Kratos::make_shared<InnerSolverType>());
    solver.SetUseElementTopology(false);
    solver.ProvideAdditionalData(A, x, b, dof_set, r_model_part);

    // The pinning modifies the matrix, so keep an untouched copy for the residual
    const auto reference_k = k;
    // The steps are called one by one, as Solve clears the detected modes at the end
    solver.InitializeSolutionStep(A, x, b);
    KRATOS_EXPECT_TRUE(solver.GetKernel().HasUnconstrainedModes());
    KRATOS_EXPECT_TRUE(solver.PerformSolutionStep(A, x, b));
    solver.FinalizeSolutionStep(A, x, b);

    // The solution fulfils the original system
    double b_norm = 0.0;
    double residual_norm = 0.0;
    for (std::size_t i = 0; i < size; ++i) {
        double ax = 0.0;
        for (std::size_t j = 0; j < size; ++j) {
            ax += reference_k[i][j] * x[j];
        }
        residual_norm += std::pow(ax - b_reference[i], 2);
        b_norm += std::pow(b_reference[i], 2);
    }
    KRATOS_EXPECT_LT(std::sqrt(residual_norm), 1.0e-8 * std::sqrt(b_norm));

    // The solution has no rigid body content: no net translation, and no rotation around the centroid
    const double cx = 1.0 / 3.0;
    const double cy = 1.0 / 3.0;
    double translation_x = 0.0, translation_y = 0.0, rotation = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        translation_x += x[2 * i];
        translation_y += x[2 * i + 1];
        rotation += -(coordinates[i][1] - cy) * x[2 * i] + (coordinates[i][0] - cx) * x[2 * i + 1];
    }
    KRATOS_EXPECT_NEAR(translation_x, 0.0, 1.0e-8);
    KRATOS_EXPECT_NEAR(translation_y, 0.0, 1.0e-8);
    KRATOS_EXPECT_NEAR(rotation, 0.0, 1.0e-8);
}

} // namespace Kratos::Testing
