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

#include <array>
#include <vector>
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"
#include "containers/model.h"
#include "custom_constitutive/newtonian_2d_law.h"
#include "custom_utilities/qsvms_gap_element_utility.h"
#include "custom_utilities/general_contour_connectivity.h"
#include "fluid_dynamics_application_variables.h"

namespace Kratos::Testing {
namespace {
Condition::Pointer GapCondition(ModelPart& part, const bool Connector, double Penalty)
{
    part.AddNodalSolutionStepVariable(VELOCITY);
    part.AddNodalSolutionStepVariable(ACCELERATION);
    part.AddNodalSolutionStepVariable(PRESSURE);
    part.GetProcessInfo()[BDF_COEFFICIENTS] = ZeroVector(3);
    auto material = part.CreateNewProperties(1);
    material->SetValue(DYNAMIC_VISCOSITY, 1.3);
    material->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<Newtonian2DLaw>());
    auto properties = part.CreateNewProperties(2);
    properties->SetValue(PENALTY_COEFFICIENT, Penalty);
    const double right = Connector?1.0:0.9;
    part.CreateNewNode(1, 0, 0, 0); part.CreateNewNode(2, right, 0, 0);
    part.CreateNewNode(3, right, 1, 0); part.CreateNewNode(4, 0, 1, 0);
    part.CreateNewNode(5, 1, 0, 0); part.CreateNewNode(6, 2, 0, 0);
    part.CreateNewNode(7, 2, 1, 0); part.CreateNewNode(8, 1, 1, 0);
    auto first = part.CreateNewElement("Element2D4N", 1, {1, 2, 3, 4}, material);
    auto second = part.CreateNewElement("Element2D4N", 2, Connector?
        std::vector<ModelPart::IndexType>{2, 6, 7, 3}:std::vector<ModelPart::IndexType>{5, 6, 7, 8}, material);
    for (auto& n:part.Nodes()) {
        n.AddDof(VELOCITY_X); n.AddDof(VELOCITY_Y); n.AddDof(PRESSURE);
        n.FastGetSolutionStepValue(VELOCITY)[0] = 0.1*n.Id();
        n.FastGetSolutionStepValue(VELOCITY)[1] = -0.03*n.Id();
        n.FastGetSolutionStepValue(PRESSURE) = 0.2*n.Id();
    }
    const std::vector<ModelPart::IndexType> ids = Connector?
        std::vector<ModelPart::IndexType>{1, 2, 3, 4, 6, 7}:std::vector<ModelPart::IndexType>{1, 2, 3, 4, 5, 6, 7, 8};
    auto condition = part.CreateNewCondition(Connector?"FluidPatchGapInterfaceCondition2D":"FluidPatchGapCouplingCondition2D8N", 1, ids, properties);
    GlobalPointersVector<Element> parents;
    parents.push_back(GlobalPointer<Element>(first.get())); parents.push_back(GlobalPointer<Element>(second.get()));
    condition->SetValue(NEIGHBOUR_ELEMENTS, parents);
    Matrix segment = ZeroMatrix(2, 3);
    segment(0, 0) = segment(1, 0) = 1; segment(1, 1) = 1;
    if (Connector) { segment(0, 1) = 1; segment(1, 0) = 0.8; segment(1, 1) = 1.3; }
    condition->SetValue(Connector?SURROGATE_BOUNDARY_FACE_COORDINATES:COUPLING_INTERFACE_COORDINATES, segment);
    condition->Initialize(part.GetProcessInfo());
    return condition;
}
}

KRATOS_TEST_CASE_IN_SUITE(GapAdvectiveFluxMatchingTracesAndDefault, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    r_part.AddNodalSolutionStepVariable(MESH_VELOCITY);
    auto p_fixture = GapCondition(r_part, false, 40.0);
    auto& r_first = r_part.GetElement(1);
    auto& r_second = r_part.GetElement(2);
    r_first.GetProperties().SetValue(DENSITY, 2.0);
    auto p_connector = QSVMSGapElementUtility::CreateConnector(
        r_part, 2, r_first, r_second, p_fixture->pGetProperties(), {{{1.0, 0.0}, {1.0, 1.0}}});
    auto& r_info = r_part.GetProcessInfo();
    p_connector->Initialize(r_info);

    Matrix default_lhs, disabled_lhs, enabled_lhs;
    Vector default_rhs, disabled_rhs, enabled_rhs;
    p_connector->CalculateLocalSystem(default_lhs, default_rhs, r_info);
    p_connector->SetValue(GAP_ADVECTIVE_FLUX, false);
    p_connector->CalculateLocalSystem(disabled_lhs, disabled_rhs, r_info);
    KRATOS_EXPECT_MATRIX_NEAR(default_lhs, disabled_lhs, 1e-14);
    KRATOS_EXPECT_VECTOR_NEAR(default_rhs, disabled_rhs, 1e-14);

    for (auto& r_node : r_part.Nodes()) {
        r_node.FastGetSolutionStepValue(VELOCITY) = array_1d<double, 3>{2.0, -0.5, 0.0};
        r_node.FastGetSolutionStepValue(MESH_VELOCITY) = array_1d<double, 3>{0.25, 0.0, 0.0};
    }
    p_connector->CalculateLocalSystem(disabled_lhs, disabled_rhs, r_info);
    p_connector->SetValue(GAP_ADVECTIVE_FLUX, true);
    KRATOS_EXPECT_EQ(p_connector->Check(r_info), 0);
    p_connector->CalculateLocalSystem(enabled_lhs, enabled_rhs, r_info);
    KRATOS_EXPECT_VECTOR_NEAR(enabled_rhs, disabled_rhs, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(GapAdvectiveFluxEnergyAndOrientation, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    r_part.AddNodalSolutionStepVariable(MESH_VELOCITY);
    auto p_fixture = GapCondition(r_part, false, 40.0);
    auto& r_first = r_part.GetElement(1);
    auto& r_second = r_part.GetElement(2);
    constexpr double density = 2.0;
    r_first.GetProperties().SetValue(DENSITY, density);
    auto p_connector = QSVMSGapElementUtility::CreateConnector(
        r_part, 2, r_first, r_second, p_fixture->pGetProperties(), {{{1.0, 0.0}, {1.0, 1.0}}});
    auto p_reversed = QSVMSGapElementUtility::CreateConnector(
        r_part, 3, r_second, r_first, p_fixture->pGetProperties(), {{{1.0, 1.0}, {1.0, 0.0}}});
    auto& r_info = r_part.GetProcessInfo();
    for (auto& r_node : r_part.Nodes()) {
        const bool first_side = r_node.Id() <= 4;
        r_node.FastGetSolutionStepValue(VELOCITY) =
            array_1d<double, 3>{first_side ? 3.0 : 1.0, first_side ? 2.0 : -1.0, 0.0};
        r_node.FastGetSolutionStepValue(MESH_VELOCITY)[0] = first_side ? 0.5 : -0.5;
    }

    std::array<Matrix, 2> corrections;
    std::array<Vector, 2> residuals;
    const std::array<Condition::Pointer, 2> connectors{p_connector, p_reversed};
    for (std::size_t k = 0; k < connectors.size(); ++k) {
        auto& r_connector = *connectors[k];
        r_connector.Initialize(r_info);
        Matrix baseline_lhs, enabled_lhs;
        Vector baseline_rhs, enabled_rhs;
        r_connector.CalculateLocalSystem(baseline_lhs, baseline_rhs, r_info);
        r_connector.SetValue(GAP_ADVECTIVE_FLUX, true);
        r_connector.CalculateLocalSystem(enabled_lhs, enabled_rhs, r_info);
        const auto& r_geometry = r_connector.GetGeometry();
        const std::size_t local_size = enabled_rhs.size();
        corrections[k] = ZeroMatrix(local_size, local_size);
        residuals[k] = ZeroVector(local_size);
        for (std::size_t i = 0; i < local_size; ++i) {
            const auto row = 3 * (r_geometry[i / 3].Id() - 1) + i % 3;
            residuals[k][row] = enabled_rhs[i] - baseline_rhs[i];
            for (std::size_t j = 0; j < local_size; ++j) {
                const auto column = 3 * (r_geometry[j / 3].Id() - 1) + j % 3;
                corrections[k](row, column) = enabled_lhs(i, j) - baseline_lhs(i, j);
            }
        }
    }
    KRATOS_EXPECT_MATRIX_NEAR(corrections[0], corrections[1], 1e-12);
    KRATOS_EXPECT_VECTOR_NEAR(residuals[0], residuals[1], 1e-12);

    Vector velocity = ZeroVector(24);
    for (const auto& r_node : r_part.Nodes()) {
        const auto row = 3 * (r_node.Id() - 1);
        velocity[row] = r_node.FastGetSolutionStepValue(VELOCITY)[0];
        velocity[row + 1] = r_node.FastGetSolutionStepValue(VELOCITY)[1];
        KRATOS_EXPECT_NEAR(residuals[0][row + 2], 0.0, 1e-12);
        for (std::size_t j = 0; j < velocity.size(); ++j) {
            KRATOS_EXPECT_NEAR(corrections[0](row + 2, j), 0.0, 1e-12);
            KRATOS_EXPECT_NEAR(corrections[0](j, row + 2), 0.0, 1e-12);
        }
    }
    const Vector picard_residual = -prod(corrections[0], velocity);
    KRATOS_EXPECT_VECTOR_NEAR(residuals[0], picard_residual, 1e-12);
    constexpr double volume_face_power = -0.5 * density * (2.5 * 13.0 - 1.5 * 2.0);
    constexpr double upwind_dissipation = 0.5 * density * 2.0 * 13.0;
    KRATOS_EXPECT_NEAR(volume_face_power + inner_prod(velocity, residuals[0]), -upwind_dissipation, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(GeneralContourDisconnectedWaterParentFallback, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    auto p_properties = r_part.CreateNewProperties(1);
    for (std::size_t j = 0; j < 3; ++j) {
        for (std::size_t i = 0; i < 3; ++i) {
            r_part.CreateNewNode(j*3+i+1, 0.5*i, 0.5*j, 0.0);
        }
    }
    for (std::size_t j = 0; j < 2; ++j) {
        for (std::size_t i = 0; i < 2; ++i) {
            const auto a = j*3+i+1;
            r_part.CreateNewElement("Element2D4N", j*2+i+1, {a, a+1, a+4, a+3}, p_properties);
        }
    }
    using Connectivity = GeneralContourConnectivity;
    const std::vector<Connectivity::Piece> pieces{
        {1, {{{0., 0.}}, {{0.5, 0.}}, {{0.5, 0.5}}, {{0., 0.5}}}},
        {3, {{{0.1, 0.51}}, {{0.2, 0.51}}, {{0.2, 0.6}}, {{0.1, 0.6}}}},
        {3, {{{0.1, 0.6}}, {{0.2, 0.6}}, {{0.2, 0.7}}, {{0.1, 0.7}}}}};
    const std::map<ModelPart::IndexType, double> air{{1, 0.}, {2, 0.1}, {3, 0.1}, {4, 0.1}};
    const std::vector<Connectivity::Record> edges{{1, 2, {{{{0.1, 0.6}}, {{0.2, 0.6}}}}}};
    const auto owners = Connectivity::AssignParents(r_part, pieces, air, edges, 1e-10);
    KRATOS_EXPECT_EQ(owners.size(), 3);
    for (const auto owner : owners) KRATOS_EXPECT_EQ(owner, 1);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(Connectivity::AssignParents(r_part, pieces, air, edges, 1e-10, false),
                                      "no complete parent in its connected water component");
}

KRATOS_TEST_CASE_IN_SUITE(GeneralContourCutParentPhysicalTriangles, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    auto p_properties = r_part.CreateNewProperties(1);
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    r_part.CreateNewElement("Element2D4N", 1, {1, 2, 3, 4}, p_properties);
    using Connectivity = GeneralContourConnectivity;
    const std::vector<Connectivity::Piece> pieces{
        {1, {{{0.0, 0.0}}, {{1.0, 0.0}}, {{1.0, 0.8}}, {{0.0, 0.8}}}}};
    const std::vector<ModelPart::IndexType> parents{1};
    const std::map<ModelPart::IndexType, double> air{{1, 0.2}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        Connectivity::PrepareGapTriangles(r_part, pieces, parents, air, 1e-10),
        "no complete water parent");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        Connectivity::PrepareGapTrianglesWithCutParents(r_part, pieces, parents, air, 1e-10, {}),
        "no complete or eligible cut water parent");
    const auto triangles = Connectivity::PrepareGapTrianglesWithCutParents(
        r_part, pieces, parents, air, 1e-10, {1});
    KRATOS_EXPECT_EQ(triangles.size(), 2);
    double area = 0.0;
    for (const auto& r_record : triangles) {
        KRATOS_EXPECT_EQ(std::get<0>(r_record), 1);
        const auto& r_triangle = std::get<1>(r_record);
        const double determinant = (r_triangle[1][0]-r_triangle[0][0])*(r_triangle[2][1]-r_triangle[0][1])
            - (r_triangle[1][1]-r_triangle[0][1])*(r_triangle[2][0]-r_triangle[0][0]);
        KRATOS_EXPECT_TRUE(determinant > 0.0);
        area += 0.5*determinant;
    }
    KRATOS_EXPECT_NEAR(area, 0.8, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(GeneralContourGapConnectorFactoryMatchesExistingCondition, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    auto p_reference = GapCondition(r_part, true, 40.0);
    auto& r_parents = p_reference->GetValue(NEIGHBOUR_ELEMENTS);
    const std::array<std::array<double, 2>, 2> endpoints{{{1.0, 1.0}, {0.8, 1.3}}};
    auto& r_destination = r_part.CreateSubModelPart("Connectors");
    auto p_created = QSVMSGapElementUtility::CreateConnector(
        r_destination, 2, r_parents[0], r_parents[1], p_reference->pGetProperties(), endpoints);
    p_created->Initialize(r_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_created->Check(r_part.GetProcessInfo()), 0);
    Matrix lhs_reference, lhs_created;
    Vector rhs_reference, rhs_created;
    p_reference->CalculateLocalSystem(lhs_reference, rhs_reference, r_part.GetProcessInfo());
    p_created->CalculateLocalSystem(lhs_created, rhs_created, r_part.GetProcessInfo());
    KRATOS_EXPECT_MATRIX_NEAR(lhs_created, lhs_reference, 1e-12);
    KRATOS_EXPECT_VECTOR_NEAR(rhs_created, rhs_reference, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FluidPatchGapCouplingLinearizationAndSharedNodes, FluidDynamicsApplicationFastSuite)
{
    for (const bool connector:{false, true}) {
        for (const double penalty:{0.0, 40.0}) {
            Model model; auto& part = model.CreateModelPart("Fluid");
            auto condition = GapCondition(part, connector, penalty);
            KRATOS_EXPECT_EQ(condition->Check(part.GetProcessInfo()), 0);
            Matrix lhs; Vector rhs;
            condition->CalculateLocalSystem(lhs, rhs, part.GetProcessInfo());
            KRATOS_EXPECT_EQ(lhs.size1(), connector?18:24);
            Matrix weighted = lhs;
            // A pressure-row sign change is needed to compare symmetric
            // Stokes blocks under the q div(u) bulk convention.
            if (penalty>0) {
                for (std::size_t i = 2; i<weighted.size1(); i+=3)
                    for (std::size_t j = 0; j<weighted.size2(); ++j) weighted(i, j)*=-1.0;
            }
            const Matrix error = penalty>0?Matrix(weighted-trans(weighted)):Matrix(weighted+trans(weighted));
            KRATOS_EXPECT_NEAR(norm_frobenius(error), 0.0, 1e-12);
            const double eps = 1e-6;
            for (std::size_t j = 0; j<rhs.size(); ++j) {
                auto& node = condition->GetGeometry()[j/3];
                double& value = j%3==2?node.FastGetSolutionStepValue(PRESSURE):node.FastGetSolutionStepValue(VELOCITY)[j%3];
                value+=eps;
                Matrix perturbed_lhs; Vector perturbed_rhs;
                condition->CalculateLocalSystem(perturbed_lhs, perturbed_rhs, part.GetProcessInfo());
                value-=eps;
                for (std::size_t i = 0; i<rhs.size(); ++i)
                    KRATOS_EXPECT_NEAR((perturbed_rhs[i]-rhs[i])/eps, -lhs(i, j), 1e-7);
            }
            if (!connector) {
                auto fitted = part.CreateNewCondition("FluidPatchCouplingCondition2D8N", 2,
                    {1, 2, 3, 4, 5, 6, 7, 8}, condition->pGetProperties());
                fitted->SetValue(NEIGHBOUR_ELEMENTS, condition->GetValue(NEIGHBOUR_ELEMENTS));
                fitted->SetValue(COUPLING_INTERFACE_COORDINATES, condition->GetValue(COUPLING_INTERFACE_COORDINATES));
                KRATOS_EXPECT_EXCEPTION_IS_THROWN(fitted->Check(part.GetProcessInfo()),"Coupling endpoints");
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(GapQ1BasisRegularizationConnectorConsistency, FluidDynamicsApplicationFastSuite)
{
    for (const double regularize_pressure : {0.0, 1.0}) {
        Model model;
        auto& r_part = model.CreateModelPart("Fluid");
        auto p_condition = GapCondition(r_part, true, 40.0);
        Vector settings(4);
        settings[0] = 0.0; settings[1] = 0.4; settings[2] = 1.0; settings[3] = regularize_pressure;
        p_condition->SetValue(GAP_BASIS_REGULARIZATION_SETTINGS, settings);
        Matrix lhs;
        Vector rhs;
        p_condition->CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
        constexpr double epsilon = 1e-6;
        for (std::size_t j = 0; j < rhs.size(); ++j) {
            auto& r_node = p_condition->GetGeometry()[j / 3];
            double& r_value = j % 3 == 2 ? r_node.FastGetSolutionStepValue(PRESSURE)
                                          : r_node.FastGetSolutionStepValue(VELOCITY)[j % 3];
            r_value += epsilon;
            Matrix perturbed_lhs;
            Vector perturbed_rhs;
            p_condition->CalculateLocalSystem(perturbed_lhs, perturbed_rhs, r_part.GetProcessInfo());
            r_value -= epsilon;
            for (std::size_t i = 0; i < rhs.size(); ++i)
                KRATOS_EXPECT_NEAR((perturbed_rhs[i] - rhs[i]) / epsilon, -lhs(i, j), 1e-7);
        }
        for (auto& r_node : r_part.Nodes()) {
            r_node.FastGetSolutionStepValue(VELOCITY)[0] = 0.2;
            r_node.FastGetSolutionStepValue(VELOCITY)[1] = -0.1;
            r_node.FastGetSolutionStepValue(PRESSURE) = 0.0;
        }
        p_condition->CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
        KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-10);
    }
}
} // namespace Kratos::Testing
