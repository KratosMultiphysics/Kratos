//     |  /           |
//     ' /   __| _` | __|  _ \   __|
//     . \  |   (   | |   (   |\__ `
//    _|\_\_|  \__,_|\__|\___/ ____/
//                    Multi-Physics
//
//   Fluid Dynamics Application
//
//   License:         BSD License
//                    Kratos default license: kratos/license.txt
//
//   Main author:     Nicolò Antonelli
//

// System includes
#include <array>
#include <cmath>

// Project includes
#include "containers/model.h"
#include "integration/line_gauss_legendre_integration_points.h"
#include "utilities/gap_quadrature_utility.h"
#include "utilities/variable_utils.h"

// Application includes
#include "custom_constitutive/newtonian_2d_law.h"
#include "custom_elements/qs_vms.h"
#include "custom_elements/data_containers/qs_vms/gap_qs_vms_data.h"
#include "custom_utilities/gap_velocity_history_projection.h"
#include "custom_utilities/qsvms_gap_element_utility.h"
#include "fluid_dynamics_application_variables.h"
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(QSVMSGapFreeSurfaceDissipatesRelativeInflow, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Water", 1);
    r_part.AddNodalSolutionStepVariable(VELOCITY);
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    const array_1d<double, 3> velocity{-2.0, 3.0, 0.0};
    for (auto& r_node : r_part.Nodes()) {
        r_node.AddDof(VELOCITY_X);
        r_node.AddDof(VELOCITY_Y);
        r_node.AddDof(PRESSURE);
        r_node.FastGetSolutionStepValue(VELOCITY) = velocity;
    }
    auto p_properties = r_part.CreateNewProperties(1);
    p_properties->SetValue(DENSITY, 4.0);
    auto p_condition = r_part.CreateNewCondition(
        "SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N", 1, {1, 2, 3, 4}, p_properties);
    Matrix quadrature = ZeroMatrix(1, 7);
    quadrature(0, 0) = 1.25;
    quadrature(0, 1) = 0.5;
    quadrature(0, 3) = 1.0;
    quadrature(0, 6) = 0.5;
    p_condition->SetValue(SURROGATE_BOUNDARY_PROJECTION, quadrature);
    Matrix transport = ZeroMatrix(1, 3);
    transport(0, 0) = -1.0;
    p_condition->SetValue(SBM_BOUNDARY_VELOCITIES, transport);
    KRATOS_EXPECT_EQ(p_condition->Check(r_part.GetProcessInfo()), 0);

    Matrix lhs;
    Vector rhs;
    p_condition->CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
    double power = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        power += velocity[0] * rhs[3*i] + velocity[1] * rhs[3*i+1];
        KRATOS_EXPECT_EQ(rhs[3*i+2], 0.0);
        for (std::size_t j = 0; j < rhs.size(); ++j) {
            KRATOS_EXPECT_EQ(lhs(3*i+2, j), 0.0);
            KRATOS_EXPECT_EQ(lhs(j, 3*i+2), 0.0);
        }
    }
    KRATOS_EXPECT_NEAR(power, -13.0, 1e-12);
    KRATOS_EXPECT_NEAR(lhs(3, 3), 0.625 * 0.625, 1e-12);

    // The correction vanishes both for matching normal speeds and relative outflow.
    for (const double transport_x : {-2.0, -3.0}) {
        transport(0, 0) = transport_x;
        p_condition->SetValue(SBM_BOUNDARY_VELOCITIES, transport);
        p_condition->CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
        KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(norm_frobenius(lhs), 0.0, 1e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(QSVMSGapProjectsVelocityHistoryAfterParentSwitch, FluidDynamicsApplicationFastSuite)
{
    using Projection = GapVelocityHistoryProjection;
    using Sampler = TwoFluidPhaseVelocitySampler;
    Model model;
    auto& r_part = model.CreateModelPart("Fluid", 3);
    r_part.AddNodalSolutionStepVariable(VELOCITY);
    for (std::size_t i = 0; i < 4; ++i) {
        r_part.CreateNewNode(2*i+1, static_cast<double>(i), 0.0, 0.0);
        r_part.CreateNewNode(2*i+2, static_cast<double>(i), 1.0, 0.0);
    }
    for (auto& r_node : r_part.Nodes()) {
        r_node.AddDof(VELOCITY_X);
        r_node.AddDof(VELOCITY_Y);
        if (r_node.Y() == 0.0) r_node.Fix(VELOCITY_Y);
    }
    auto p_properties = r_part.CreateNewProperties(1);
    p_properties->SetValue(DENSITY, 1000.0);
    const auto p_old = r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 3, 4, 2}, p_properties);
    r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 2, {3, 5, 6, 4}, p_properties);
    const auto p_neighbor = r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 3, {5, 7, 8, 6}, p_properties);
    const std::vector<Projection::Piece> pieces{
        {2, {{1.0, 0.0}, {2.0, 0.0}, {2.0, 0.8}, {1.0, 0.8}}},
        {3, {{2.0, 0.0}, {3.0, 0.0}, {3.0, 1.0}, {2.0, 1.0}}}
    };
    const auto physical_velocity = [](const Node& rNode, unsigned int Slot) -> Sampler::VelocityType {
        return {Slot*(2.0+rNode.X()-rNode.Y()), Slot*rNode.Y()*(1.0+rNode.X()), 0.0};
    };
    const auto snapshot = [&](const Element& rParent, unsigned int Slot) {
        Sampler::ParentType parent;
        const auto& r_nodes = rParent.GetGeometry();
        for (std::size_t i = 0; i < 4; ++i) {
            const auto& r_node = r_nodes[i];
            parent[i] = {r_node.Id(), r_node.X(), r_node.Y(), physical_velocity(r_node, Slot)};
        }
        return parent;
    };
    for (const unsigned int slot : {1u, 2u}) {
        const Projection::HistoryCells old_history{
            {std::get<1>(pieces[0]), snapshot(*p_old, slot), "gap"},
            {std::get<1>(pieces[1]), snapshot(*p_neighbor, slot), "bulk"}
        };
        for (auto& r_node : r_part.Nodes()) {
            auto& r_value = r_node.FastGetSolutionStepValue(VELOCITY, slot);
            const auto expected = physical_velocity(r_node, slot);
            for (std::size_t d = 0; d < 3; ++d) r_value[d] = expected[d];
            if (r_node.Id() == 3 || r_node.Id() == 4 || r_node.Id() == 5) r_value.clear();
        }
        if (slot == 2) {
            // These wall traces differ from the unconstrained historical fit.
            r_part.GetNode(3).FastGetSolutionStepValue(VELOCITY, slot)[1] = -0.5;
            r_part.GetNode(6).FastGetSolutionStepValue(VELOCITY, slot)[1] += 0.75;
        }
        const auto [projected, area, converged] = Projection::Apply(
            r_part, r_part, pieces, {2, 3}, {3}, old_history, {2}, {6}, slot, std::nullopt, 1e-10);
        KRATOS_EXPECT_TRUE(converged);
        KRATOS_EXPECT_EQ(projected, 3);
        KRATOS_EXPECT_NEAR(area, 0.8, 1e-12);
        for (const auto& r_node : r_part.Nodes()) {
            const auto expected = physical_velocity(r_node, slot);
            const auto& r_value = r_node.FastGetSolutionStepValue(VELOCITY, slot);
            KRATOS_EXPECT_NEAR(r_value[0], expected[0], 1e-9);
            if (slot == 1) KRATOS_EXPECT_NEAR(r_value[1], expected[1], 1e-9);
        }
        if (slot == 2) {
            const auto& r_fixed = r_part.GetNode(3);
            const auto& r_weak_wall = r_part.GetNode(6);
            KRATOS_EXPECT_EQ(r_fixed.FastGetSolutionStepValue(VELOCITY, slot)[1], -0.5);
            KRATOS_EXPECT_EQ(r_weak_wall.FastGetSolutionStepValue(VELOCITY, slot)[1],
                             physical_velocity(r_weak_wall, slot)[1] + 0.75);
        }
        const auto [unmoved_nodes, unmoved_area, no_switch_ok] = Projection::Apply(
            r_part, r_part, pieces, {1, 3}, {3}, old_history, {2}, {}, slot, std::nullopt, 1e-10);
        KRATOS_EXPECT_TRUE(no_switch_ok);
        KRATOS_EXPECT_EQ(unmoved_nodes, 0);
        KRATOS_EXPECT_EQ(unmoved_area, 0.0);
    }
}

KRATOS_TEST_CASE_IN_SUITE(QSVMSGapOnlyVelocityHistorySeed, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid", 3);
    for (const auto* p_variable : {&VELOCITY, &MESH_VELOCITY, &ACCELERATION, &BODY_FORCE, &ADVPROJ}) {
        r_part.AddNodalSolutionStepVariable(*p_variable);
    }
    r_part.AddNodalSolutionStepVariable(PRESSURE);
    r_part.AddNodalSolutionStepVariable(DIVPROJ);
    auto& r_info = r_part.GetProcessInfo();
    r_info[DELTA_TIME] = 0.1;
    r_info[DYNAMIC_TAU] = 1.0;
    r_info[OSS_SWITCH] = 0;
    Vector bdf(3);
    bdf[0] = 15.0;
    bdf[1] = -20.0;
    bdf[2] = 5.0;
    r_info[BDF_COEFFICIENTS] = bdf;

    auto p_properties = r_part.CreateNewProperties(1);
    p_properties->SetValue(DENSITY, 1.0);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 0.1);
    p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<Newtonian2DLaw>());
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    const array_1d<double, 3> velocity{0.4, -0.2, 0.0};
    for (auto& r_node : r_part.Nodes()) {
        r_node.AddDof(VELOCITY_X);
        r_node.AddDof(VELOCITY_Y);
        r_node.AddDof(PRESSURE);
        r_node.FastGetSolutionStepValue(VELOCITY, 1) = velocity;
        r_node.FastGetSolutionStepValue(VELOCITY, 2) = velocity;
    }
    auto p_parent = r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 2, 3, 4}, p_properties);
    const QSVMSGapElementUtility::TriangleType triangle{{{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.5}}};
    auto p_gap = QSVMSGapElementUtility::CreateTriangle(2, *p_parent, triangle);
    auto& r_computing = r_part.CreateSubModelPart("Computing");
    r_computing.AddElement(p_gap);
    r_computing.AddNodes({1, 2, 3, 4});
    p_gap->Initialize(r_info);

    Matrix lhs;
    Vector rhs;
    p_gap->CalculateLocalSystem(lhs, rhs, r_info);
    KRATOS_EXPECT_GT(norm_2(rhs), 1e-6);

    VariableUtils().CopyModelPartNodalVar(VELOCITY, VELOCITY, r_computing, r_computing, 1, 0);
    p_gap->CalculateLocalSystem(lhs, rhs, r_info);
    KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-10);
    for (const auto& r_node : r_computing.Nodes()) {
        for (std::size_t step = 0; step < 3; ++step) {
            KRATOS_EXPECT_VECTOR_NEAR(r_node.FastGetSolutionStepValue(VELOCITY, step), velocity, 1e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(GeneralContourQSVMSGapTriangleQuadrature, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    auto p_properties = r_part.CreateNewProperties(1);
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    auto p_parent = r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 2, 3, 4}, p_properties);
    const std::array<std::array<double, 2>, 3> vertices{{{0.5, 0.2}, {1.2, 0.2}, {0.7, 0.8}}};
    auto p_gap = QSVMSGapElementUtility::CreateTriangle(2, *p_parent, vertices);
    KRATOS_EXPECT_TRUE(dynamic_cast<QSVMS<GapQSVMSData>*>(p_gap.get()) != nullptr);
    const auto& r_geometry = p_gap->GetGeometry();
    const auto method = r_geometry.GetDefaultIntegrationMethod();
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const auto& r_shapes = r_geometry.ShapeFunctionsValues(method);
    double area = 0.0, x_moment = 0.0, y_moment = 0.0;
    for (std::size_t g = 0; g < r_points.size(); ++g) {
        const double weight = r_points[g].Weight()*r_geometry.DeterminantOfJacobian(g, method);
        KRATOS_EXPECT_GT(weight, 0.0);
        double x = 0.0, y = 0.0, sum = 0.0;
        for (std::size_t i = 0; i < 4; ++i) {
            x += r_shapes(g, i)*r_geometry[i].X();
            y += r_shapes(g, i)*r_geometry[i].Y();
            sum += r_shapes(g, i);
        }
        KRATOS_EXPECT_NEAR(sum, 1.0, 1e-12);
        area += weight;
        x_moment += weight*x;
        y_moment += weight*y;
    }
    KRATOS_EXPECT_NEAR(area, 0.21, 1e-12);
    KRATOS_EXPECT_NEAR(x_moment, area*(0.5+1.2+0.7)/3.0, 1e-12);
    KRATOS_EXPECT_NEAR(y_moment, area*(0.2+0.2+0.8)/3.0, 1e-12);
    KRATOS_EXPECT_EQ(p_gap->GetValue(NEIGHBOUR_ELEMENTS).size(), 1);
    const std::array<std::array<double, 2>, 3> reversed{{vertices[0], vertices[2], vertices[1]}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(QSVMSGapElementUtility::CreateTriangle(3, *p_parent, reversed),
                                      "positive orientation and area");
}

KRATOS_TEST_CASE_IN_SUITE(TimeIntegratedQSVMSQ1GapQuadraturePartition, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid", 3);
    for (const auto* p_variable : {&VELOCITY, &MESH_VELOCITY, &ACCELERATION, &BODY_FORCE, &ADVPROJ}) {
        r_part.AddNodalSolutionStepVariable(*p_variable);
    }
    r_part.AddNodalSolutionStepVariable(PRESSURE);
    r_part.AddNodalSolutionStepVariable(DIVPROJ);
    r_part.GetProcessInfo()[DELTA_TIME] = 0.1;
    r_part.GetProcessInfo()[DYNAMIC_TAU] = 1.0;
    r_part.GetProcessInfo()[OSS_SWITCH] = 0;
    Vector bdf(3);
    bdf[0] = 15.0; bdf[1] = -20.0; bdf[2] = 5.0;
    r_part.GetProcessInfo()[BDF_COEFFICIENTS] = bdf;

    auto p_material = r_part.CreateNewProperties(1);
    p_material->SetValue(DENSITY, 1.0);
    p_material->SetValue(DYNAMIC_VISCOSITY, 0.1);
    p_material->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<Newtonian2DLaw>());
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    for (auto& r_node : r_part.Nodes()) {
        r_node.AddDof(VELOCITY_X);
        r_node.AddDof(VELOCITY_Y);
        r_node.AddDof(PRESSURE);
        for (std::size_t step = 0; step < 3; ++step) {
            // Constant nonzero relative convection keeps tau constant while
            // exercising the convective QSVMS operator on custom quadrature.
            // Different history values give a nonzero BDF derivative. The
            // gap must use these same fixed-background nodal histories.
            r_node.FastGetSolutionStepValue(VELOCITY, step)[0] = 0.4 - 0.03*step;
            r_node.FastGetSolutionStepValue(MESH_VELOCITY, step)[0] = 0.2;
        }
    }
    auto p_parent = r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 2, 3, 4}, p_material);
    p_parent->SetValue(C_SMAGORINSKY, 0.13);
    p_parent->Initialize(r_part.GetProcessInfo());
    Matrix expected_lhs;
    Vector expected_rhs;
    p_parent->CalculateLocalSystem(expected_lhs, expected_rhs, r_part.GetProcessInfo());

    // The two integration triangles partition the parent. The custom
    // quadrature geometries carry the same parent nodes and Q1 gradients.
    const std::array<std::array<std::array<double, 2>, 3>, 2> triangles{{
        {{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}}},
        {{{0.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}}}}};
    Matrix total_lhs = ZeroMatrix(12, 12);
    Vector total_rhs = ZeroVector(12);
    for (const auto& r_triangle : triangles) {
        Geometry<Node>::IntegrationPointsArrayType points;
        for (const auto& r_a : LineGaussLegendreIntegrationPoints3::IntegrationPoints()) {
            for (const auto& r_b : LineGaussLegendreIntegrationPoints3::IntegrationPoints()) {
                const double u = 0.5 * (1.0 + r_a.X());
                const double v = 0.5 * (1.0 + r_b.X());
                const double x = r_triangle[0][0] + u*(r_triangle[1][0]-r_triangle[0][0])
                    + (1.0-u)*v*(r_triangle[2][0]-r_triangle[0][0]);
                const double y = r_triangle[0][1] + u*(r_triangle[1][1]-r_triangle[0][1])
                    + (1.0-u)*v*(r_triangle[2][1]-r_triangle[0][1]);
                points.emplace_back(x, y, 0.0, 0.25*(1.0-u)*r_a.Weight()*r_b.Weight());
            }
        }
        auto p_geometry = GapQuadratureUtility::Create(p_parent->GetGeometry(), points);
        auto p_gap = QSVMSGapElementUtility::Create(2, *p_parent, p_geometry);
        KRATOS_EXPECT_NEAR(p_gap->GetValue(C_SMAGORINSKY), 0.13, 1e-12);
        p_gap->Initialize(r_part.GetProcessInfo());
        Matrix lhs;
        Vector rhs;
        p_gap->CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
        noalias(total_lhs) += lhs;
        noalias(total_rhs) += rhs;

        // The optional source belongs only to the gap element. It supplies
        // both the continuity equation and the divergence stabilization.
        p_gap->SetValue(CONTINUITY_SOURCE, 2.0);
        Matrix source_lhs;
        Vector source_rhs;
        p_gap->CalculateLocalSystem(source_lhs, source_rhs, r_part.GetProcessInfo());
        KRATOS_EXPECT_MATRIX_NEAR(source_lhs, lhs, 1e-12);
        double pressure_increment = 0.0;
        double velocity_increment_norm = 0.0;
        for (std::size_t i = 0; i < 4; ++i) {
            pressure_increment += source_rhs[3*i+2] - rhs[3*i+2];
            velocity_increment_norm += std::abs(source_rhs[3*i] - rhs[3*i]);
            velocity_increment_norm += std::abs(source_rhs[3*i+1] - rhs[3*i+1]);
        }
        KRATOS_EXPECT_NEAR(pressure_increment, 1.0, 1e-11); // 2 * triangle area
        KRATOS_EXPECT_GT(velocity_increment_norm, 1e-12);
        p_gap->SetValue(CONTINUITY_SOURCE, -2.0);
        Vector negative_rhs;
        p_gap->CalculateLocalSystem(source_lhs, negative_rhs, r_part.GetProcessInfo());
        for (std::size_t i = 0; i < 12; ++i) {
            KRATOS_EXPECT_NEAR(source_rhs[i] - rhs[i], rhs[i] - negative_rhs[i], 1e-11);
        }
        Matrix parent_lhs;
        Vector parent_rhs;
        p_parent->CalculateLocalSystem(parent_lhs, parent_rhs, r_part.GetProcessInfo());
        KRATOS_EXPECT_VECTOR_NEAR(parent_rhs, expected_rhs, 1e-12);
    }
    KRATOS_EXPECT_MATRIX_NEAR(total_lhs, expected_lhs, 1e-10);
    KRATOS_EXPECT_VECTOR_NEAR(total_rhs, expected_rhs, 1e-10);
}

KRATOS_TEST_CASE_IN_SUITE(GapQ1BasisRegularizationConstantVelocity, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid", 3);
    for (const auto* p_variable : {&VELOCITY, &MESH_VELOCITY, &ACCELERATION, &BODY_FORCE, &ADVPROJ})
        r_part.AddNodalSolutionStepVariable(*p_variable);
    r_part.AddNodalSolutionStepVariable(PRESSURE);
    r_part.AddNodalSolutionStepVariable(DIVPROJ);
    r_part.GetProcessInfo()[DELTA_TIME] = 0.1;
    r_part.GetProcessInfo()[DYNAMIC_TAU] = 1.0;
    r_part.GetProcessInfo()[OSS_SWITCH] = 0;
    Vector bdf(3);
    bdf[0] = 15.0; bdf[1] = -20.0; bdf[2] = 5.0;
    r_part.GetProcessInfo()[BDF_COEFFICIENTS] = bdf;
    auto p_material = r_part.CreateNewProperties(1);
    p_material->SetValue(DENSITY, 1.0);
    p_material->SetValue(DYNAMIC_VISCOSITY, 0.1);
    p_material->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<Newtonian2DLaw>());
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    for (auto& r_node : r_part.Nodes()) {
        r_node.AddDof(VELOCITY_X); r_node.AddDof(VELOCITY_Y); r_node.AddDof(PRESSURE);
        for (std::size_t step = 0; step < 3; ++step) {
            r_node.FastGetSolutionStepValue(VELOCITY, step)[0] = 0.4;
            r_node.FastGetSolutionStepValue(MESH_VELOCITY, step)[0] = 0.4;
        }
    }
    auto p_parent = r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 2, 3, 4}, p_material);
    const std::array<std::array<double, 2>, 3> triangle{{{2.2, 0.1}, {3.0, 0.1}, {2.2, 0.8}}};
    auto p_gap = QSVMSGapElementUtility::CreateTriangle(2, *p_parent, triangle);
    Vector settings(4);
    settings[0] = 0.2; settings[1] = 1.0; settings[2] = 1.0; settings[3] = 0.0;
    p_gap->SetValue(GAP_BASIS_REGULARIZATION_SETTINGS, settings);
    p_gap->Initialize(r_part.GetProcessInfo());
    Matrix lhs;
    Vector rhs;
    p_gap->CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
    KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-10);
}

} // namespace Kratos::Testing
