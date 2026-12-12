//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#include "testing/testing.h"
#include "containers/model.h"
#include "mpm_application_variables.h"
#include "spaces/default_spaces.h"
#include "utilities/quadrature_points_utility.h"
#include "custom_strategies/schemes/mpm_residual_based_bossak_scheme.hpp"

namespace Kratos::Testing {
namespace {

using BossakScheme = MPMResidualBasedBossakScheme<DefaultSparseSpaceType, DefaultLocalSpaceType>;

ModelPart& CreatePredictionModelPart(Model& rModel, const double AccelerationY)
{
    auto& r_grid = rModel.CreateModelPart("Grid", 2);
    r_grid.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_grid.AddNodalSolutionStepVariable(VELOCITY);
    r_grid.AddNodalSolutionStepVariable(ACCELERATION);
    r_grid.AddNodalSolutionStepVariable(NODAL_MASS);
    r_grid.AddNodalSolutionStepVariable(NODAL_MOMENTUM);
    r_grid.AddNodalSolutionStepVariable(NODAL_INERTIA);
    r_grid.AddNodalSolutionStepVariable(PRESSURE);
    r_grid.AddNodalSolutionStepVariable(NORMAL);

    r_grid.CreateNewNode(1, -1.0, -1.0, 0.0);
    r_grid.CreateNewNode(2,  1.0, -1.0, 0.0);
    r_grid.CreateNewNode(3,  1.0,  1.0, 0.0);
    r_grid.CreateNewNode(4, -1.0,  1.0, 0.0);
    for (auto& r_node : r_grid.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
    }

    const auto p_cell = r_grid.CreateNewGeometry("Quadrilateral2D4", 1, {1, 2, 3, 4});
    const auto p_properties = r_grid.CreateNewProperties(1);
    const auto& r_info = r_grid.GetProcessInfo();
    const array_1d<double, 3> acceleration{0.0, AccelerationY, 0.0};
    for (const double x : {-0.5, 0.5}) {
        const array_1d<double, 3> coordinates{x, 0.0, 0.0};
        const array_1d<double, 3> velocity{x, 0.0, 0.0};
        auto p_point = CreateQuadraturePointsUtility<Node>::CreateFromCoordinates(p_cell, coordinates, 1.0);
        auto p_element = r_grid.CreateNewElement("MPMUpdatedLagrangian", r_grid.NumberOfElements() + 1, p_point, p_properties);
        p_element->SetValuesOnIntegrationPoints(MP_MASS, {1.0}, r_info);
        p_element->SetValuesOnIntegrationPoints(MP_VELOCITY, {velocity}, r_info);
        p_element->SetValuesOnIntegrationPoints(MP_ACCELERATION, {acceleration}, r_info);
    }
    return r_grid;
}

void Predict(BossakScheme& rScheme, ModelPart& rGrid)
{
    BossakScheme::DofsArrayType dofs;
    BossakScheme::TSystemMatrixType lhs;
    BossakScheme::TSystemVectorType dx, rhs;
    rScheme.Predict(rGrid, dofs, lhs, dx, rhs);
}

} // unnamed namespace

KRATOS_TEST_CASE_IN_SUITE(MPMBossakPredictLinearVelocity, KratosMPMFastSuite)
{
    Model model;
    auto& r_grid = CreatePredictionModelPart(model, 0.0);
    BossakScheme scheme(r_grid, 2, 2);

    for (const double time : {0.125, 0.375}) {
        r_grid.CloneTimeStep(time);
        Predict(scheme, r_grid);

        const double dt = r_grid.GetProcessInfo()[DELTA_TIME];
        for (const auto& r_node : r_grid.Nodes()) {
            // The two equal masses contribute with shape function values 3/8 and 1/8.
            const array_1d<double, 3> velocity{0.25 * r_node.X(), 0.0, 0.0};
            const array_1d<double, 3> displacement = dt * velocity;
            const array_1d<double, 3> acceleration{0.0, 0.0, 0.0};
            KRATOS_EXPECT_VECTOR_NEAR(r_node.FastGetSolutionStepValue(VELOCITY, 1), velocity, 1e-12);
            KRATOS_EXPECT_VECTOR_NEAR(r_node.FastGetSolutionStepValue(VELOCITY), velocity, 1e-12);
            KRATOS_EXPECT_VECTOR_NEAR(r_node.FastGetSolutionStepValue(DISPLACEMENT), displacement, 1e-12);
            KRATOS_EXPECT_VECTOR_NEAR(r_node.FastGetSolutionStepValue(ACCELERATION), acceleration, 1e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(MPMBossakPredictWithFixedDisplacement, KratosMPMFastSuite)
{
    Model model;
    auto& r_grid = CreatePredictionModelPart(model, 2.0);
    auto& r_node = r_grid.GetNode(1);
    r_node.Fix(DISPLACEMENT_X);
    r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 0.125;

    BossakScheme scheme(r_grid, 2, 2, -0.3);
    r_grid.CloneTimeStep(0.25);
    Predict(scheme, r_grid);

    KRATOS_EXPECT_EQ(r_node.FastGetSolutionStepValue(DISPLACEMENT_X), 0.125);
    // For gamma = 0.8, keeping v_y constant requires 0.2 * a_n + 0.8 * a_pred = 0.
    KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(VELOCITY_Y), 0.0, 1e-12);
    KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(ACCELERATION_Y), -0.5, 1e-12);
    KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(DISPLACEMENT_Y), -0.003515625, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(MPMBossakPredictConformingSlip, KratosMPMFastSuite)
{
    Model model;
    auto& r_grid = CreatePredictionModelPart(model, 0.0);
    auto& r_node = r_grid.GetNode(2);
    r_node.Set(SLIP);
    r_node.FastGetSolutionStepValue(NORMAL) = array_1d<double, 3>{1.0, 1.0, 0.0};

    auto& r_corner = r_grid.GetNode(3);
    r_corner.Set(SLIP);
    r_corner.FastGetSolutionStepValue(NORMAL) = r_node.FastGetSolutionStepValue(NORMAL);
    r_corner.Fix(DISPLACEMENT_X);
    r_corner.FastGetSolutionStepValue(DISPLACEMENT_X) = 0.015625;

    BossakScheme scheme(r_grid, 2, 2);
    r_grid.CloneTimeStep(0.25);
    Predict(scheme, r_grid);

    // Project the increment (0.0625, 0) onto the tangent (1, -1).
    KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(DISPLACEMENT_X), 0.03125, 1e-12);
    KRATOS_EXPECT_NEAR(r_node.FastGetSolutionStepValue(DISPLACEMENT_Y), -0.03125, 1e-12);

    // Only the free Y component can enforce zero normal motion at the corner.
    KRATOS_EXPECT_EQ(r_corner.FastGetSolutionStepValue(DISPLACEMENT_X), 0.015625);
    KRATOS_EXPECT_NEAR(r_corner.FastGetSolutionStepValue(DISPLACEMENT_Y), -0.015625, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(MPMBossakPredictQuasiStatic, KratosMPMFastSuite)
{
    Model model;
    auto& r_grid = CreatePredictionModelPart(model, 2.0);
    BossakScheme scheme(r_grid, 2, 2, 0.0, 0.25, false);
    r_grid.CloneTimeStep(0.25);
    Predict(scheme, r_grid);

    for (const auto& r_node : r_grid.Nodes()) {
        KRATOS_EXPECT_EQ(r_node.FastGetSolutionStepValue(DISPLACEMENT_X), 0.0);
        KRATOS_EXPECT_EQ(r_node.FastGetSolutionStepValue(DISPLACEMENT_Y), 0.0);
    }
}

} // namespace Kratos::Testing
