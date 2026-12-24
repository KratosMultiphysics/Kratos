//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "testing/testing.h"
#include "test_creation_utility.h"
#include "custom_conditions/coupling_nitsche_condition.h"
#include "custom_utilities/iga_flags.h"
#include "geometries/coupling_geometry.h"
#include "geometries/nurbs_curve_on_surface_geometry.h"

namespace Kratos::Testing
{
namespace
{
    typedef std::size_t SizeType;
    typedef std::size_t IndexType;

    typedef Node NodeType;
    typedef PointerVector<NodeType> NodeVector;
    typedef Geometry<NodeType> GeometryType;
    typedef NurbsSurfaceGeometry<3, NodeVector> NurbsSurfaceType;

    // Isotropic plane stress law, since the StructuralMechanicsApplication is not linked to these tests.
    class TestPlaneStressLaw : public ConstitutiveLaw
    {
    public:
        KRATOS_CLASS_POINTER_DEFINITION(TestPlaneStressLaw);

        ConstitutiveLaw::Pointer Clone() const override
        {
            return Kratos::make_shared<TestPlaneStressLaw>(*this);
        }

        SizeType WorkingSpaceDimension() override { return 2; }
        SizeType GetStrainSize() const override { return 3; }

        void CalculateMaterialResponsePK2(Parameters& rValues) override
        {
            const double young_modulus = 210000.0;
            const double poisson_ratio = 0.3;
            const double c1 = young_modulus / (1.0 - poisson_ratio * poisson_ratio);

            Matrix& r_C = rValues.GetConstitutiveMatrix();
            r_C = ZeroMatrix(3, 3);
            r_C(0, 0) = c1;
            r_C(1, 1) = c1;
            r_C(0, 1) = c1 * poisson_ratio;
            r_C(1, 0) = c1 * poisson_ratio;
            r_C(2, 2) = c1 * (1.0 - poisson_ratio) / 2.0;

            noalias(rValues.GetStressVector()) = prod(r_C, rValues.GetStrainVector());
        }
    };

    // Surface with p = 3 and q = 1, shifted in x-direction.
    typename NurbsSurfaceType::Pointer GenerateShiftedNurbsSurface(
        ModelPart& rModelPart,
        IndexType NodeIdOffset,
        double XShift)
    {
        const SizeType p = 3;
        const SizeType q = 1;

        Vector knot_u = ZeroVector(2 * (p + 1));
        for (IndexType index = knot_u.size() / 2; index < knot_u.size(); ++index) {
            knot_u[index] = 1.0;
        }

        array_1d<double, 4> knot_v;
        knot_v[0] = 0.0; knot_v[1] = 0.0; knot_v[2] = 1.0; knot_v[3] = 1.0;

        NodeVector points((p + 1) * (q + 1));
        const double xs[4] = {0.0, 0.333333333333333, 0.666666666666667, 1.0};
        for (IndexType j = 0; j < 2; ++j) {
            const double y = (j == 0) ? -0.05 : 0.05;
            for (IndexType i = 0; i < 4; ++i) {
                points(j * 4 + i) = rModelPart.CreateNewNode(
                    NodeIdOffset + j * 4 + i + 1, xs[i] + XShift, y, 0.0);
            }
        }

        return Kratos::make_shared<NurbsSurfaceType>(points, p, q, knot_u, knot_v);
    }

    // Quadrature point on a curve on the surface. The curvature derivatives need shape function derivatives up to order 4.
    typename Geometry<NodeType>::Pointer GetCouplingSideGeometry(
        ModelPart& rModelPart,
        IndexType NodeIdOffset,
        IndexType SurfaceGeomId,
        IndexType CurveGeomId,
        double XShift,
        IntegrationPoint<3> rIntegrationPoint)
    {
        typedef typename GeometryType::IntegrationPointsArrayType IntegrationPointsArrayType;
        IntegrationPointsArrayType integration_points(1);
        integration_points[0] = rIntegrationPoint;
        typedef typename Geometry<NodeType>::GeometriesArrayType GeometriesArrayType;
        GeometriesArrayType result_geometries;

        // curve in the parameter space of the surface
        PointerVector<Node> points_curve;
        points_curve.push_back(Node::Pointer(new Node(1, 0.0, 0.5)));
        points_curve.push_back(Node::Pointer(new Node(2, 1.0, 0.5)));
        Vector knot_vector_curve = ZeroVector(4);
        knot_vector_curve[2] = 1.0;
        knot_vector_curve[3] = 1.0;
        auto curve = Kratos::make_shared<NurbsCurveGeometry<2, PointerVector<Node>>>(
            points_curve, 1, knot_vector_curve);

        auto p_nurbs_surface = GenerateShiftedNurbsSurface(rModelPart, NodeIdOffset, XShift);
        p_nurbs_surface->SetId(SurfaceGeomId);
        IntegrationInfo integration_info_surface = p_nurbs_surface->GetDefaultIntegrationInfo();
        p_nurbs_surface->CreateQuadraturePointGeometries(
            result_geometries, 4, integration_points, integration_info_surface);

        auto p_curve_nurbs_surface = Kratos::make_shared<
            NurbsCurveOnSurfaceGeometry<3, PointerVector<NodeType>, PointerVector<NodeType>>>(
                p_nurbs_surface, curve);
        p_curve_nurbs_surface->SetId(CurveGeomId);
        IntegrationInfo integration_info = p_curve_nurbs_surface->GetDefaultIntegrationInfo();
        p_curve_nurbs_surface->CreateQuadraturePointGeometries(
            result_geometries, 4, integration_points, integration_info);

        rModelPart.AddGeometry(p_nurbs_surface);
        rModelPart.AddGeometry(p_curve_nurbs_surface);

        return result_geometries(0);
    }

    // IdBase avoids equal ids if several conditions are created in one model part.
    Condition::Pointer GetCouplingNitscheTestCondition(ModelPart& rModelPart, IndexType IdBase = 0)
    {
        IntegrationPoint<3> integration_point(0.333333333333333, 0.5, 0.0, 0.086963711284364);

        auto p_master_geometry = GetCouplingSideGeometry(rModelPart, IdBase, 1 + IdBase, 2 + IdBase, 0.0, integration_point);
        auto p_slave_geometry = GetCouplingSideGeometry(rModelPart, 100 + IdBase, 3 + IdBase, 4 + IdBase, 2.0, integration_point);

        auto p_coupling_geometry = Kratos::make_shared<CouplingGeometry<NodeType>>(
            p_master_geometry, p_slave_geometry);

        auto p_properties = rModelPart.CreateNewProperties(1 + IdBase);
        p_properties->SetValue(NITSCHE_STABILIZATION_FACTOR, 1.0e8);
        p_properties->SetValue(NITSCHE_STABILIZATION_ROTATION_FACTOR, 1.0e4);

        auto p_sub_properties_master = Kratos::make_shared<Properties>(1 + IdBase);
        p_sub_properties_master->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<TestPlaneStressLaw>());
        p_sub_properties_master->SetValue(THICKNESS, 0.1);

        auto p_sub_properties_slave = Kratos::make_shared<Properties>(2 + IdBase);
        p_sub_properties_slave->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<TestPlaneStressLaw>());
        p_sub_properties_slave->SetValue(THICKNESS, 0.1);

        p_properties->AddSubProperties(p_sub_properties_master);
        p_properties->AddSubProperties(p_sub_properties_slave);

        auto p_condition = Kratos::make_intrusive<CouplingNitscheCondition>(
            1 + IdBase, p_coupling_geometry, p_properties);

        // activates the rotation coupling and the bending moments
        p_condition->Set(IgaFlags::FIX_ROTATION_X, true);

        return p_condition;
    }

    ModelPart& CreateTestModelPart(Model& rModel)
    {
        auto& r_model_part = rModel.CreateModelPart("ModelPart");
        r_model_part.SetBufferSize(2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 3);
        r_model_part.GetProcessInfo().SetValue(BUILD_LEVEL, 0);
        return r_model_part;
    }

    // Membrane, bending and twisting deformation. The curvature is computed from the current coordinates, which are
    // therefore updated together with the displacements.
    void SetDisplacementField(ModelPart& rModelPart)
    {
        for (auto& r_node : rModelPart.Nodes()) {
            array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);
            r_disp[0] = 0.002 * r_node.X0();
            r_disp[1] = 0.001 * r_node.Y0();
            r_disp[2] = 0.01 * r_node.X0() * r_node.X0() + 0.02 * r_node.X0() * r_node.Y0();
            r_node.Coordinates() += r_disp;
        }
    }

    // Curved and sheared reference geometry with a larger displacement field.
    void SetCurvedDeformedState(ModelPart& rModelPart)
    {
        for (auto& r_node : rModelPart.Nodes()) {
            const double x = r_node.X0();
            const double y = r_node.Y0();
            r_node.X0() = 1.7 * x + 0.6 * y;
            r_node.Y0() = 0.8 * y - 0.2 * x;
            r_node.Z0() = 0.15 * x * x - 0.1 * x * y + 0.05 * y * y;
            r_node.Coordinates() = r_node.GetInitialPosition().Coordinates();
        }
        for (auto& r_node : rModelPart.Nodes()) {
            array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);
            r_disp[0] = 0.02 * r_node.X0() + 0.01 * r_node.Y0() * r_node.Y0();
            r_disp[1] = -0.015 * r_node.Y0() + 0.01 * r_node.X0() * r_node.Y0();
            r_disp[2] = 0.05 * r_node.X0() * r_node.X0() + 0.04 * r_node.X0() * r_node.Y0() - 0.03 * r_node.Y0() * r_node.Y0();
            r_node.Coordinates() += r_disp;
        }
    }
} // namespace

// Tangent matrix against the finite difference of the residual, flat patches.
KRATOS_TEST_CASE_IN_SUITE(CouplingNitscheConditionFiniteDifferenceCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition = GetCouplingNitscheTestCondition(r_model_part);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    Matrix lhs_original;
    Vector rhs_original;
    p_condition->CalculateLocalSystem(lhs_original, rhs_original, r_process_info);

    auto& r_geometry_master = p_condition->GetGeometry().GetGeometryPart(0);
    auto& r_geometry_slave = p_condition->GetGeometry().GetGeometryPart(1);
    const SizeType number_of_nodes_master = r_geometry_master.PointsNumber();
    const SizeType number_of_nodes_slave = r_geometry_slave.PointsNumber();
    const SizeType mat_size = 3 * (number_of_nodes_master + number_of_nodes_slave);

    KRATOS_EXPECT_EQ(rhs_original.size(), mat_size);
    KRATOS_EXPECT_EQ(lhs_original.size1(), mat_size);
    KRATOS_EXPECT_EQ(lhs_original.size2(), mat_size);

    const double delta = 1.0e-5;
    double max_relative_error = 0.0;

    for (SizeType dof = 0; dof < mat_size; ++dof) {
        const SizeType node_index = dof / 3;
        const SizeType direction = dof % 3;

        Node& r_node = (node_index < number_of_nodes_master)
            ? r_geometry_master[node_index]
            : r_geometry_slave[node_index - number_of_nodes_master];

        array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);

        r_disp[direction] += delta;
        r_node.Coordinates()[direction] += delta;
        Matrix lhs_pinged;
        Vector rhs_pinged;
        p_condition->CalculateLocalSystem(lhs_pinged, rhs_pinged, r_process_info);
        r_disp[direction] -= delta;
        r_node.Coordinates()[direction] -= delta;

        for (SizeType row = 0; row < mat_size; ++row) {
            const double sensitivity_fd = -(rhs_pinged[row] - rhs_original[row]) / delta;
            const double sensitivity_an = 0.5 * (lhs_original(row, dof) + lhs_pinged(row, dof));
            const double scale = std::max(1.0, std::abs(sensitivity_an));
            max_relative_error = std::max(
                max_relative_error, std::abs(sensitivity_fd - sensitivity_an) / scale);
        }
    }

    const double tolerance = 1.0e-4;
    KRATOS_EXPECT_LT(max_relative_error, tolerance);
}

// Same check on curved and sheared patches, which also covers the terms with the metric and the initial curvature.
// No stabilization, since its large entries would hide errors in the other terms.
KRATOS_TEST_CASE_IN_SUITE(CouplingNitscheConditionFiniteDifferenceCheckCurved, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition = GetCouplingNitscheTestCondition(r_model_part);
    TestCreationUtility::AddDisplacementDofs(r_model_part);
    p_condition->GetProperties().SetValue(NITSCHE_STABILIZATION_FACTOR, 0.0);
    p_condition->GetProperties().SetValue(NITSCHE_STABILIZATION_ROTATION_FACTOR, 0.0);
    SetCurvedDeformedState(r_model_part);

    auto& r_geometry_master = p_condition->GetGeometry().GetGeometryPart(0);
    auto& r_geometry_slave = p_condition->GetGeometry().GetGeometryPart(1);
    const SizeType number_of_nodes_master = r_geometry_master.PointsNumber();
    const SizeType number_of_nodes_slave = r_geometry_slave.PointsNumber();
    const SizeType mat_size = 3 * (number_of_nodes_master + number_of_nodes_slave);

    std::vector<Node*> nodes;
    for (SizeType i = 0; i < number_of_nodes_master; ++i) nodes.push_back(&r_geometry_master[i]);
    for (SizeType i = 0; i < number_of_nodes_slave; ++i) nodes.push_back(&r_geometry_slave[i]);

    const auto& r_process_info = r_model_part.GetProcessInfo();
    Matrix lhs_original;
    Vector rhs_original;
    p_condition->CalculateLocalSystem(lhs_original, rhs_original, r_process_info);

    const double delta = 1.0e-6;
    double max_relative_error = 0.0;
    for (SizeType dof = 0; dof < mat_size; ++dof) {
        Node& r_node = *nodes[dof / 3];
        const SizeType direction = dof % 3;
        array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);
        Matrix lhs_plus, lhs_minus;
        Vector rhs_plus, rhs_minus;
        r_disp[direction] += delta; r_node.Coordinates()[direction] += delta;
        p_condition->CalculateLocalSystem(lhs_plus, rhs_plus, r_process_info);
        r_disp[direction] -= 2.0 * delta; r_node.Coordinates()[direction] -= 2.0 * delta;
        p_condition->CalculateLocalSystem(lhs_minus, rhs_minus, r_process_info);
        r_disp[direction] += delta; r_node.Coordinates()[direction] += delta;
        for (SizeType row = 0; row < mat_size; ++row) {
            const double sensitivity_fd = -(rhs_plus[row] - rhs_minus[row]) / (2.0 * delta);
            const double sensitivity_an = lhs_original(row, dof);
            const double scale = std::max(1.0, std::abs(sensitivity_an));
            max_relative_error = std::max(max_relative_error, std::abs(sensitivity_fd - sensitivity_an) / scale);
        }
    }
    KRATOS_EXPECT_LT(max_relative_error, 1.0e-4);
}

// Stabilization matrix of the rotation (BUILD_LEVEL 3). The surface is linear in the direction normal to the interface, so
// M_nn is zero and only the product of the first variations remains, a matrix of rank one. The twisting moment is not zero
// here, so the test fails if the moment is projected onto the wrong direction.
KRATOS_TEST_CASE_IN_SUITE(CouplingNitscheConditionStabilizationRotationMatrixIsRankOne, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);
    r_model_part.GetProcessInfo().SetValue(BUILD_LEVEL, 3);

    auto p_condition = GetCouplingNitscheTestCondition(r_model_part);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    Matrix lhs;
    Vector rhs;
    p_condition->CalculateLocalSystem(lhs, rhs, r_process_info);

    const SizeType mat_size = lhs.size1();
    KRATOS_EXPECT_EQ(lhs.size2(), mat_size);

    double frobenius_norm_squared = 0.0;
    double trace = 0.0;
    for (SizeType i = 0; i < mat_size; ++i) {
        trace += lhs(i, i);
        for (SizeType j = 0; j < mat_size; ++j) {
            frobenius_norm_squared += lhs(i, j) * lhs(i, j);
        }
    }

    // the matrix is not zero
    KRATOS_EXPECT_GT(frobenius_norm_squared, 1.0e-20);
    KRATOS_EXPECT_GT(std::abs(trace), 1.0e-10);

    // K = c v v^T: ||K||_F^2 = trace(K)^2
    const double rank_one_ratio = frobenius_norm_squared / (trace * trace);
    KRATOS_EXPECT_NEAR(rank_one_ratio, 1.0, 1.0e-8);
}

// Dofs of a corner condition (its own, then those of the neighbour) and variations of the twisting moment M_nt.
KRATOS_TEST_CASE_IN_SUITE(CouplingNitscheConditionCornerNeighbourDofListAndMntFDCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_a = GetCouplingNitscheTestCondition(r_model_part, 0);
    auto p_condition_b = GetCouplingNitscheTestCondition(r_model_part, 1000);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    // without neighbour
    Condition::EquationIdVectorType own_eq_ids_a, own_eq_ids_b;
    p_condition_a->EquationIdVector(own_eq_ids_a, r_process_info);
    p_condition_b->EquationIdVector(own_eq_ids_b, r_process_info);
    KRATOS_EXPECT_EQ(own_eq_ids_a.size(), 3 * (8 + 8)); // 8 control points per patch
    KRATOS_EXPECT_EQ(own_eq_ids_b.size(), 3 * (8 + 8));

    // with neighbour
    p_condition_a->SetValue(NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({p_condition_b}));
    p_condition_b->SetValue(NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({p_condition_a}));

    Condition::EquationIdVectorType extended_eq_ids_a;
    Condition::DofsVectorType extended_dofs_a;
    p_condition_a->EquationIdVector(extended_eq_ids_a, r_process_info);
    p_condition_a->GetDofList(extended_dofs_a, r_process_info);

    KRATOS_EXPECT_EQ(extended_eq_ids_a.size(), own_eq_ids_a.size() + own_eq_ids_b.size());
    KRATOS_EXPECT_EQ(extended_dofs_a.size(), own_eq_ids_a.size() + own_eq_ids_b.size());
    for (SizeType i = 0; i < own_eq_ids_a.size(); ++i)
        KRATOS_EXPECT_EQ(extended_eq_ids_a[i], own_eq_ids_a[i]);
    for (SizeType i = 0; i < own_eq_ids_b.size(); ++i)
        KRATOS_EXPECT_EQ(extended_eq_ids_a[own_eq_ids_a.size() + i], own_eq_ids_b[i]);

    SetDisplacementField(r_model_part);

    auto* p_coupling_condition_a = dynamic_cast<CouplingNitscheCondition*>(p_condition_a.get());

    auto& r_geometry_master_a = p_condition_a->GetGeometry().GetGeometryPart(0);
    const SizeType number_of_nodes_master_a = r_geometry_master_a.PointsNumber();
    const SizeType mat_size_master_a = 3 * number_of_nodes_master_a;

    double mnt_original;
    Vector first_variation_mnt_original;
    Matrix second_variation_mnt_original;
    p_coupling_condition_a->CalculatePatchTwistingMoment(0, mnt_original, first_variation_mnt_original,
        second_variation_mnt_original, r_process_info,
            CouplingNitscheCondition::PatchType::Master, nullptr);

    KRATOS_EXPECT_EQ(first_variation_mnt_original.size(), mat_size_master_a);
    KRATOS_EXPECT_EQ(second_variation_mnt_original.size1(), mat_size_master_a);
    KRATOS_EXPECT_EQ(second_variation_mnt_original.size2(), mat_size_master_a);

    const double delta = 1.0e-7;
    double max_relative_error = 0.0;

    for (SizeType dof = 0; dof < mat_size_master_a; ++dof) {
        const SizeType node_index = dof / 3;
        const SizeType direction = dof % 3;
        Node& r_node = r_geometry_master_a[node_index];
        array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);

        r_disp[direction] += delta;
        r_node.Coordinates()[direction] += delta;
        double mnt_pinged;
        Vector first_variation_mnt_pinged;
        Matrix second_variation_mnt_pinged;
        p_coupling_condition_a->CalculatePatchTwistingMoment(0, mnt_pinged, first_variation_mnt_pinged,
            second_variation_mnt_pinged, r_process_info,
            CouplingNitscheCondition::PatchType::Master, nullptr);
        r_disp[direction] -= delta;
        r_node.Coordinates()[direction] -= delta;

        // first variation
        const double fd_first = (mnt_pinged - mnt_original) / delta;
        const double an_first = 0.5 * (first_variation_mnt_original[dof] + first_variation_mnt_pinged[dof]);
        const double scale_first = std::max(1.0, std::abs(an_first));
        max_relative_error = std::max(max_relative_error, std::abs(fd_first - an_first) / scale_first);

        // second variation
        for (SizeType s = 0; s < mat_size_master_a; ++s) {
            const double fd_second = (first_variation_mnt_pinged[s] - first_variation_mnt_original[s]) / delta;
            const double an_second = 0.5 * (second_variation_mnt_original(dof, s) + second_variation_mnt_pinged(dof, s));
            const double scale_second = std::max(1.0, std::abs(an_second));
            max_relative_error = std::max(max_relative_error, std::abs(fd_second - an_second) / scale_second);
        }
    }

    const double tolerance = 1.0e-4;
    KRATOS_EXPECT_LT(max_relative_error, tolerance);
}

// Tangent matrix with the corner term. Condition A (smaller id) assembles it for both conditions, condition B does not.
KRATOS_TEST_CASE_IN_SUITE(CouplingNitscheConditionCornerAssemblyFiniteDifferenceCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_a = GetCouplingNitscheTestCondition(r_model_part, 0);
    auto p_condition_b = GetCouplingNitscheTestCondition(r_model_part, 1000);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    p_condition_a->SetValue(NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({p_condition_b}));
    p_condition_b->SetValue(NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({p_condition_a}));

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    // Condition B: no corner term, since it is already assembled by condition A
    Matrix lhs_b;
    Vector rhs_b;
    p_condition_b->CalculateLocalSystem(lhs_b, rhs_b, r_process_info);

    auto& r_geometry_master_b = p_condition_b->GetGeometry().GetGeometryPart(0);
    auto& r_geometry_slave_b = p_condition_b->GetGeometry().GetGeometryPart(1);
    const SizeType own_mat_size_b = 3 * (r_geometry_master_b.PointsNumber() + r_geometry_slave_b.PointsNumber());

    KRATOS_EXPECT_EQ(lhs_b.size1(), own_mat_size_b * 2);
    KRATOS_EXPECT_EQ(rhs_b.size(), own_mat_size_b * 2);
    for (SizeType i = own_mat_size_b; i < lhs_b.size1(); ++i) {
        KRATOS_EXPECT_DOUBLE_EQ(rhs_b[i], 0.0);
        for (SizeType j = 0; j < lhs_b.size2(); ++j) {
            KRATOS_EXPECT_DOUBLE_EQ(lhs_b(i, j), 0.0);
        }
    }
    for (SizeType i = 0; i < own_mat_size_b; ++i) {
        for (SizeType j = own_mat_size_b; j < lhs_b.size2(); ++j) {
            KRATOS_EXPECT_DOUBLE_EQ(lhs_b(i, j), 0.0);
        }
    }

    // Condition A: all dofs, its own and those of the neighbour
    Matrix lhs_a_original;
    Vector rhs_a_original;
    p_condition_a->CalculateLocalSystem(lhs_a_original, rhs_a_original, r_process_info);

    auto& r_geometry_master_a = p_condition_a->GetGeometry().GetGeometryPart(0);
    auto& r_geometry_slave_a = p_condition_a->GetGeometry().GetGeometryPart(1);
    const SizeType number_of_nodes_master_a = r_geometry_master_a.PointsNumber();
    const SizeType number_of_nodes_slave_a = r_geometry_slave_a.PointsNumber();
    const SizeType own_mat_size_a = 3 * (number_of_nodes_master_a + number_of_nodes_slave_a);
    const SizeType number_of_nodes_master_b = r_geometry_master_b.PointsNumber();

    const SizeType extended_mat_size = lhs_a_original.size1();
    KRATOS_EXPECT_EQ(extended_mat_size, own_mat_size_a + own_mat_size_b);

    const double delta = 1.0e-5;
    double max_relative_error = 0.0;

    for (SizeType dof = 0; dof < extended_mat_size; ++dof) {
        Node* p_node = nullptr;
        SizeType local_direction = dof % 3;
        if (dof < 3 * number_of_nodes_master_a) {
            p_node = &r_geometry_master_a[dof / 3];
        } else if (dof < own_mat_size_a) {
            p_node = &r_geometry_slave_a[(dof - 3 * number_of_nodes_master_a) / 3];
        } else if (dof < own_mat_size_a + 3 * number_of_nodes_master_b) {
            p_node = &r_geometry_master_b[(dof - own_mat_size_a) / 3];
        } else {
            p_node = &r_geometry_slave_b[(dof - own_mat_size_a - 3 * number_of_nodes_master_b) / 3];
        }

        array_1d<double, 3>& r_disp = p_node->FastGetSolutionStepValue(DISPLACEMENT);
        r_disp[local_direction] += delta;
        p_node->Coordinates()[local_direction] += delta;

        Matrix lhs_pinged;
        Vector rhs_pinged;
        p_condition_a->CalculateLocalSystem(lhs_pinged, rhs_pinged, r_process_info);

        r_disp[local_direction] -= delta;
        p_node->Coordinates()[local_direction] -= delta;

        for (SizeType row = 0; row < extended_mat_size; ++row) {
            const double sensitivity_fd = -(rhs_pinged[row] - rhs_a_original[row]) / delta;
            const double sensitivity_an = 0.5 * (lhs_a_original(row, dof) + lhs_pinged(row, dof));
            const double scale = std::max(1.0, std::abs(sensitivity_an));
            max_relative_error = std::max(max_relative_error, std::abs(sensitivity_fd - sensitivity_an) / scale);
        }
    }

    const double tolerance = 1.0e-4;
    KRATOS_EXPECT_LT(max_relative_error, tolerance);
}

} // namespace Kratos::Testing
