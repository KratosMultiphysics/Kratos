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
#include "custom_conditions/support_nitsche_condition.h"
#include "custom_utilities/iga_flags.h"
#include "geometries/nurbs_surface_geometry.h"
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
    class TestSupportPlaneStressLaw : public ConstitutiveLaw
    {
    public:
        KRATOS_CLASS_POINTER_DEFINITION(TestSupportPlaneStressLaw);

        ConstitutiveLaw::Pointer Clone() const override
        {
            return Kratos::make_shared<TestSupportPlaneStressLaw>(*this);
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

    // Surface with p = 3 and q = 1.
    typename NurbsSurfaceType::Pointer GenerateSupportNurbsSurface(
        ModelPart& rModelPart,
        IndexType NodeIdOffset)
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
                    NodeIdOffset + j * 4 + i + 1, xs[i], y, 0.0);
            }
        }

        return Kratos::make_shared<NurbsSurfaceType>(points, p, q, knot_u, knot_v);
    }

    // Quadrature point on a curve on the surface. The curvature derivatives need shape function derivatives up to order 4.
    typename Geometry<NodeType>::Pointer GetSupportTestGeometry(
        ModelPart& rModelPart,
        IntegrationPoint<3> rIntegrationPoint,
        IndexType IdBase = 0)
    {
        typedef typename GeometryType::IntegrationPointsArrayType IntegrationPointsArrayType;
        IntegrationPointsArrayType integration_points(1);
        integration_points[0] = rIntegrationPoint;
        typedef typename Geometry<NodeType>::GeometriesArrayType GeometriesArrayType;
        GeometriesArrayType result_geometries;

        // curve in the parameter space of the surface
        PointerVector<Node> points_curve;
        points_curve.push_back(Node::Pointer(new Node(1 + IdBase, 0.0, 0.5)));
        points_curve.push_back(Node::Pointer(new Node(2 + IdBase, 1.0, 0.5)));
        Vector knot_vector_curve = ZeroVector(4);
        knot_vector_curve[2] = 1.0;
        knot_vector_curve[3] = 1.0;
        auto curve = Kratos::make_shared<NurbsCurveGeometry<2, PointerVector<Node>>>(
            points_curve, 1, knot_vector_curve);

        auto p_nurbs_surface = GenerateSupportNurbsSurface(rModelPart, IdBase);
        p_nurbs_surface->SetId(1 + IdBase);
        IntegrationInfo integration_info_surface = p_nurbs_surface->GetDefaultIntegrationInfo();
        p_nurbs_surface->CreateQuadraturePointGeometries(
            result_geometries, 4, integration_points, integration_info_surface);

        auto p_curve_nurbs_surface = Kratos::make_shared<
            NurbsCurveOnSurfaceGeometry<3, PointerVector<NodeType>, PointerVector<NodeType>>>(
                p_nurbs_surface, curve);
        p_curve_nurbs_surface->SetId(2 + IdBase);
        IntegrationInfo integration_info = p_curve_nurbs_surface->GetDefaultIntegrationInfo();
        p_curve_nurbs_surface->CreateQuadraturePointGeometries(
            result_geometries, 4, integration_points, integration_info);

        rModelPart.AddGeometry(p_nurbs_surface);
        rModelPart.AddGeometry(p_curve_nurbs_surface);

        return result_geometries(0);
    }

    Condition::Pointer GetSupportNitscheTestCondition(ModelPart& rModelPart, IndexType IdBase = 0)
    {
        IntegrationPoint<3> integration_point(0.333333333333333, 0.5, 0.0, 0.086963711284364);

        auto p_geometry = GetSupportTestGeometry(rModelPart, integration_point, IdBase);

        auto p_properties = rModelPart.CreateNewProperties(1 + IdBase);
        p_properties->SetValue(NITSCHE_STABILIZATION_FACTOR, 1.0e8);
        p_properties->SetValue(NITSCHE_STABILIZATION_ROTATION_FACTOR, 1.0e4);

        auto p_sub_properties = Kratos::make_shared<Properties>(2 + IdBase);
        p_sub_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<TestSupportPlaneStressLaw>());
        p_sub_properties->SetValue(THICKNESS, 0.1);

        p_properties->AddSubProperties(p_sub_properties);

        auto p_condition = Kratos::make_intrusive<SupportNitscheCondition>(
            1 + IdBase, p_geometry, p_properties);

        // activates the rotation support and the bending moments
        p_condition->Set(IgaFlags::FIX_ROTATION_X, true);

        // prescribed displacement, without it the condition is not computed
        array_1d<double, 3> prescribed_displacement = ZeroVector(3);
        prescribed_displacement[0] = 0.0005;
        prescribed_displacement[1] = -0.0003;
        prescribed_displacement[2] = 0.0002;
        p_condition->SetValue(DISPLACEMENT, prescribed_displacement);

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

// Tangent matrix against the finite difference of the residual, flat patch.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionFiniteDifferenceCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition = GetSupportNitscheTestCondition(r_model_part);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    Matrix lhs_original;
    Vector rhs_original;
    p_condition->CalculateLocalSystem(lhs_original, rhs_original, r_process_info);

    auto& r_geometry = p_condition->GetGeometry();
    const SizeType number_of_nodes = r_geometry.PointsNumber();
    const SizeType mat_size = 3 * number_of_nodes;

    KRATOS_EXPECT_EQ(rhs_original.size(), mat_size);
    KRATOS_EXPECT_EQ(lhs_original.size1(), mat_size);
    KRATOS_EXPECT_EQ(lhs_original.size2(), mat_size);

    const double delta = 1.0e-5;
    double max_relative_error = 0.0;

    for (SizeType dof = 0; dof < mat_size; ++dof) {
        const SizeType node_index = dof / 3;
        const SizeType direction = dof % 3;

        Node& r_node = r_geometry[node_index];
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

// Same check on a curved and sheared patch, which also covers the terms with the metric and the initial curvature.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionFiniteDifferenceCheckCurved, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition = GetSupportNitscheTestCondition(r_model_part);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    // no stabilization, since its large entries would hide errors in the other terms
    p_condition->GetProperties().SetValue(NITSCHE_STABILIZATION_FACTOR, 0.0);
    p_condition->GetProperties().SetValue(NITSCHE_STABILIZATION_ROTATION_FACTOR, 0.0);
    p_condition->GetProperties().SetValue(NITSCHE_STABILIZATION_FACTOR_T3, 0.0);

    SetCurvedDeformedState(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    Matrix lhs_original;
    Vector rhs_original;
    p_condition->CalculateLocalSystem(lhs_original, rhs_original, r_process_info);

    auto& r_geometry = p_condition->GetGeometry();
    const SizeType mat_size = 3 * r_geometry.PointsNumber();

    const double delta = 1.0e-5;
    double max_relative_error = 0.0;
    for (SizeType dof = 0; dof < mat_size; ++dof) {
        Node& r_node = r_geometry[dof / 3];
        const SizeType direction = dof % 3;
        array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);

        r_disp[direction] += delta;
        r_node.Coordinates()[direction] += delta;
        Matrix lhs_plus;
        Vector rhs_plus;
        p_condition->CalculateLocalSystem(lhs_plus, rhs_plus, r_process_info);
        r_disp[direction] -= 2.0 * delta;
        r_node.Coordinates()[direction] -= 2.0 * delta;
        Matrix lhs_minus;
        Vector rhs_minus;
        p_condition->CalculateLocalSystem(lhs_minus, rhs_minus, r_process_info);
        r_disp[direction] += delta;
        r_node.Coordinates()[direction] += delta;

        for (SizeType row = 0; row < mat_size; ++row) {
            const double sensitivity_fd = -(rhs_plus[row] - rhs_minus[row]) / (2.0 * delta);
            const double sensitivity_an = lhs_original(row, dof);
            const double scale = std::max(1.0, std::abs(sensitivity_an));
            max_relative_error = std::max(
                max_relative_error, std::abs(sensitivity_fd - sensitivity_an) / scale);
        }
    }

    const double tolerance = 1.0e-4;
    KRATOS_EXPECT_LT(max_relative_error, tolerance);
}

// Stabilization matrices of the displacement (BUILD_LEVEL 2 and 4). Their sum is the Hessian of the squared traction,
// which is computed here by finite differences.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionStabilizationMatrixHessianCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_base = GetSupportNitscheTestCondition(r_model_part);
    auto* p_condition = dynamic_cast<SupportNitscheCondition*>(p_condition_base.get());
    KRATOS_EXPECT_NE(p_condition, nullptr);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    Matrix lhs_Q_hat, lhs_Q_t3;
    Vector rhs_Q;
    p_condition->CalculateNitscheStabilizationMatrix(lhs_Q_hat, rhs_Q, r_process_info);
    p_condition->CalculateNitscheStabilizationMatrixT3(lhs_Q_t3, rhs_Q, r_process_info);
    Matrix lhs_Q = lhs_Q_hat + lhs_Q_t3;

    auto& r_geometry = p_condition->GetGeometry();
    const SizeType number_of_nodes = r_geometry.PointsNumber();
    const SizeType mat_size = 3 * number_of_nodes;

    KRATOS_EXPECT_EQ(lhs_Q.size1(), mat_size);
    KRATOS_EXPECT_EQ(lhs_Q.size2(), mat_size);

    // the matrices are integrated, the traction is a value at the integration point
    Vector determinant_jacobian_vector_initial(r_geometry.IntegrationPoints().size());
    p_condition->DeterminantOfJacobianInitial(r_geometry, determinant_jacobian_vector_initial);
    const double weight_scale = r_geometry.IntegrationPoints()[0].Weight() * determinant_jacobian_vector_initial[0];

    auto f_value = [&]() -> double {
        array_1d<double, 3> traction;
        p_condition->CalculateOwnTraction(0, traction, r_process_info);
        return inner_prod(traction, traction) * weight_scale;
    };

    auto perturb = [&](SizeType dof, double amount) {
        const SizeType node_index = dof / 3;
        const SizeType direction = dof % 3;
        Node& r_node = r_geometry[node_index];
        r_node.FastGetSolutionStepValue(DISPLACEMENT)[direction] += amount;
        r_node.Coordinates()[direction] += amount;
    };

    const double delta = 1.0e-4;
    const double f0 = f_value();

    double max_relative_error = 0.0;
    for (SizeType i = 0; i < mat_size; ++i) {
        for (SizeType j = i; j < mat_size; ++j) {
            double hessian_fd;
            if (i == j) {
                perturb(i, delta);
                const double f_plus = f_value();
                perturb(i, -2.0 * delta);
                const double f_minus = f_value();
                perturb(i, delta);
                hessian_fd = (f_plus - 2.0 * f0 + f_minus) / (delta * delta);
            } else {
                perturb(i, delta); perturb(j, delta);
                const double f_pp = f_value();
                perturb(j, -2.0 * delta);
                const double f_pm = f_value();
                perturb(i, -2.0 * delta);
                const double f_mm = f_value();
                perturb(j, 2.0 * delta);
                const double f_mp = f_value();
                perturb(i, delta); perturb(j, -delta);
                hessian_fd = (f_pp - f_pm - f_mp + f_mm) / (4.0 * delta * delta);
            }

            const double scale = std::max(1.0, std::abs(lhs_Q(i, j)));
            const double relative_error = std::abs(hessian_fd - lhs_Q(i, j)) / scale;
            max_relative_error = std::max(max_relative_error, relative_error);
        }
    }

    const double tolerance = 1.0e-2;
    KRATOS_EXPECT_LT(max_relative_error, tolerance);
}

// Stabilization matrix of the rotation (BUILD_LEVEL 3), the Hessian of the squared bending moment M_nn.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionStabilizationRotationMatrixHessianCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_base = GetSupportNitscheTestCondition(r_model_part);
    auto* p_condition = dynamic_cast<SupportNitscheCondition*>(p_condition_base.get());
    KRATOS_EXPECT_NE(p_condition, nullptr);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    Matrix lhs_Q;
    Vector rhs_Q;
    p_condition->CalculateNitscheStabilizationRotationMatrix(lhs_Q, rhs_Q, r_process_info);

    auto& r_geometry = p_condition->GetGeometry();
    const SizeType number_of_nodes = r_geometry.PointsNumber();
    const SizeType mat_size = 3 * number_of_nodes;

    KRATOS_EXPECT_EQ(lhs_Q.size1(), mat_size);
    KRATOS_EXPECT_EQ(lhs_Q.size2(), mat_size);

    // the matrix is integrated, the moment is a value at the integration point
    Vector determinant_jacobian_vector_initial(r_geometry.IntegrationPoints().size());
    p_condition->DeterminantOfJacobianInitial(r_geometry, determinant_jacobian_vector_initial);
    const double weight_scale = r_geometry.IntegrationPoints()[0].Weight()
        * determinant_jacobian_vector_initial[0];

    auto f_value = [&]() -> double {
        double moment_t2;
        Vector first_variation;
        Matrix second_variation;
        p_condition->CalculateOwnMomentT2WithVariations(0, moment_t2, first_variation, second_variation, r_process_info);
        return moment_t2 * moment_t2 * weight_scale;
    };

    auto perturb = [&](SizeType dof, double amount) {
        const SizeType node_index = dof / 3;
        const SizeType direction = dof % 3;
        Node& r_node = r_geometry[node_index];
        r_node.FastGetSolutionStepValue(DISPLACEMENT)[direction] += amount;
        r_node.Coordinates()[direction] += amount;
    };

    const double delta = 1.0e-4;
    const double f0 = f_value();

    double max_relative_error = 0.0;
    for (SizeType i = 0; i < mat_size; ++i) {
        for (SizeType j = i; j < mat_size; ++j) {
            double hessian_fd;
            if (i == j) {
                perturb(i, delta);
                const double f_plus = f_value();
                perturb(i, -2.0 * delta);
                const double f_minus = f_value();
                perturb(i, delta);
                hessian_fd = (f_plus - 2.0 * f0 + f_minus) / (delta * delta);
            } else {
                perturb(i, delta); perturb(j, delta);
                const double f_pp = f_value();
                perturb(j, -2.0 * delta);
                const double f_pm = f_value();
                perturb(i, -2.0 * delta);
                const double f_mm = f_value();
                perturb(j, 2.0 * delta);
                const double f_mp = f_value();
                perturb(i, delta); perturb(j, -delta);
                hessian_fd = (f_pp - f_pm - f_mp + f_mm) / (4.0 * delta * delta);
            }

            const double scale = std::max(1.0, std::abs(lhs_Q(i, j)));
            const double relative_error = std::abs(hessian_fd - lhs_Q(i, j)) / scale;
            max_relative_error = std::max(max_relative_error, relative_error);
        }
    }

    const double tolerance = 1.0e-2;
    KRATOS_EXPECT_LT(max_relative_error, tolerance);
}

// First and second variation of the bending moment M_nn on the curved patch.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionMomentT2VariationsFD, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_base = GetSupportNitscheTestCondition(r_model_part);
    auto* p_condition = dynamic_cast<SupportNitscheCondition*>(p_condition_base.get());
    KRATOS_EXPECT_NE(p_condition, nullptr);
    TestCreationUtility::AddDisplacementDofs(r_model_part);
    SetCurvedDeformedState(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();
    auto& r_geometry = p_condition->GetGeometry();
    const SizeType mat_size = 3 * r_geometry.PointsNumber();

    double m0;
    Vector dm0;
    Matrix ddm0;
    p_condition->CalculateOwnMomentT2WithVariations(0, m0, dm0, ddm0, r_process_info);

    const double delta = 1.0e-6;
    double err1 = 0.0, err2 = 0.0, scale1 = 1e-30, scale2 = 1e-30;
    for (SizeType dof = 0; dof < mat_size; ++dof) {
        Node& r_node = r_geometry[dof / 3];
        const SizeType direction = dof % 3;
        array_1d<double, 3>& r_disp = r_node.FastGetSolutionStepValue(DISPLACEMENT);
        double m_plus, m_minus;
        Vector dm_plus, dm_minus;
        Matrix dummy;
        r_disp[direction] += delta; r_node.Coordinates()[direction] += delta;
        p_condition->CalculateOwnMomentT2WithVariations(0, m_plus, dm_plus, dummy, r_process_info);
        r_disp[direction] -= 2.0 * delta; r_node.Coordinates()[direction] -= 2.0 * delta;
        p_condition->CalculateOwnMomentT2WithVariations(0, m_minus, dm_minus, dummy, r_process_info);
        r_disp[direction] += delta; r_node.Coordinates()[direction] += delta;

        scale1 = std::max(scale1, std::abs(dm0[dof]));
        err1 = std::max(err1, std::abs((m_plus - m_minus) / (2.0 * delta) - dm0[dof]));
        for (SizeType r = 0; r < mat_size; ++r) {
            scale2 = std::max(scale2, std::abs(ddm0(r, dof)));
            err2 = std::max(err2, std::abs((dm_plus[r] - dm_minus[r]) / (2.0 * delta) - ddm0(r, dof)));
        }
    }

    KRATOS_EXPECT_LT(err1 / scale1, 1.0e-6);
    KRATOS_EXPECT_LT(err2 / scale2, 1.0e-6);
}

// First and second variation of the unit normal T1 of the boundary.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionT1SecondVariationCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_base = GetSupportNitscheTestCondition(r_model_part);
    auto* p_condition = dynamic_cast<SupportNitscheCondition*>(p_condition_base.get());
    KRATOS_EXPECT_NE(p_condition, nullptr);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    SetDisplacementField(r_model_part);

    auto& r_geometry = p_condition->GetGeometry();
    const SizeType number_of_nodes = r_geometry.PointsNumber();
    const SizeType mat_size = 3 * number_of_nodes;

    array_1d<double, 3> T1_0;
    Matrix dT1_0;
    std::vector<std::vector<array_1d<double, 3>>> d2T1_0;
    p_condition->CalculateOwnT1WithVariations(0, T1_0, dT1_0, d2T1_0);

    auto perturb = [&](SizeType dof, double amount) {
        const SizeType node_index = dof / 3;
        const SizeType direction = dof % 3;
        Node& r_node = r_geometry[node_index];
        r_node.FastGetSolutionStepValue(DISPLACEMENT)[direction] += amount;
        r_node.Coordinates()[direction] += amount;
    };

    auto t1_value = [&]() -> array_1d<double, 3> {
        array_1d<double, 3> t1;
        Matrix dummy1;
        std::vector<std::vector<array_1d<double, 3>>> dummy2;
        p_condition->CalculateOwnT1WithVariations(0, t1, dummy1, dummy2);
        return t1;
    };

    const double delta = 1.0e-6;

    // first variation
    double max_rel_error_first = 0.0;
    for (SizeType i = 0; i < mat_size; ++i) {
        perturb(i, delta);
        const array_1d<double, 3> t1_plus = t1_value();
        perturb(i, -2.0 * delta);
        const array_1d<double, 3> t1_minus = t1_value();
        perturb(i, delta);
        for (SizeType d = 0; d < 3; ++d) {
            const double fd = (t1_plus[d] - t1_minus[d]) / (2.0 * delta);
            const double scale = std::max(1.0, std::abs(dT1_0(d, i)));
            const double rel_err = std::abs(fd - dT1_0(d, i)) / scale;
            max_rel_error_first = std::max(max_rel_error_first, rel_err);
        }
    }
    KRATOS_EXPECT_LT(max_rel_error_first, 1.0e-8);

    // second variation
    const double delta2 = 1.0e-4;
    double max_rel_error_second = 0.0;
    for (SizeType i = 0; i < mat_size; ++i) {
        for (SizeType j = i; j < mat_size; ++j) {
            array_1d<double, 3> hessian_fd;
            if (i == j) {
                perturb(i, delta2);
                const array_1d<double, 3> t1_plus = t1_value();
                perturb(i, -2.0 * delta2);
                const array_1d<double, 3> t1_minus = t1_value();
                perturb(i, delta2);
                hessian_fd = (t1_plus - 2.0 * T1_0 + t1_minus) / (delta2 * delta2);
            } else {
                perturb(i, delta2); perturb(j, delta2);
                const array_1d<double, 3> t1_pp = t1_value();
                perturb(j, -2.0 * delta2);
                const array_1d<double, 3> t1_pm = t1_value();
                perturb(i, -2.0 * delta2);
                const array_1d<double, 3> t1_mm = t1_value();
                perturb(j, 2.0 * delta2);
                const array_1d<double, 3> t1_mp = t1_value();
                perturb(i, delta2); perturb(j, -delta2);
                hessian_fd = (t1_pp - t1_pm - t1_mp + t1_mm) / (4.0 * delta2 * delta2);
            }
            for (SizeType d = 0; d < 3; ++d) {
                const double scale = std::max(1.0, std::abs(d2T1_0[i][j][d]));
                max_rel_error_second = std::max(max_rel_error_second, std::abs(hessian_fd[d] - d2T1_0[i][j][d]) / scale);
            }
        }
    }
    KRATOS_EXPECT_LT(max_rel_error_second, 1.0e-5);
}

// Tangent matrix with the corner term. Condition A (smaller id) assembles it for both conditions, condition B does not.
KRATOS_TEST_CASE_IN_SUITE(SupportNitscheConditionCornerAssemblyFiniteDifferenceCheck, KratosIgaFastSuite)
{
    Model model;
    auto& r_model_part = CreateTestModelPart(model);

    auto p_condition_a = GetSupportNitscheTestCondition(r_model_part, 0);
    auto p_condition_b = GetSupportNitscheTestCondition(r_model_part, 1000);
    TestCreationUtility::AddDisplacementDofs(r_model_part);

    p_condition_a->SetValue(NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({p_condition_b}));
    p_condition_b->SetValue(NEIGHBOUR_CONDITIONS, GlobalPointersVector<Condition>({p_condition_a}));

    SetDisplacementField(r_model_part);

    const auto& r_process_info = r_model_part.GetProcessInfo();

    // Condition B: no corner term, since it is already assembled by condition A
    Matrix lhs_b;
    Vector rhs_b;
    p_condition_b->CalculateLocalSystem(lhs_b, rhs_b, r_process_info);

    auto& r_geometry_b = p_condition_b->GetGeometry();
    const SizeType own_mat_size_b = 3 * r_geometry_b.PointsNumber();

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

    auto& r_geometry_a = p_condition_a->GetGeometry();
    const SizeType number_of_nodes_a = r_geometry_a.PointsNumber();
    const SizeType own_mat_size_a = 3 * number_of_nodes_a;

    const SizeType extended_mat_size = lhs_a_original.size1();
    KRATOS_EXPECT_EQ(extended_mat_size, own_mat_size_a + own_mat_size_b);

    const double delta = 1.0e-5;
    double max_relative_error = 0.0;

    for (SizeType dof = 0; dof < extended_mat_size; ++dof) {
        Node* p_node = nullptr;
        SizeType local_direction = dof % 3;
        if (dof < own_mat_size_a) {
            p_node = &r_geometry_a[dof / 3];
        } else {
            p_node = &r_geometry_b[(dof - own_mat_size_a) / 3];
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
