// BSD License, Kratos default license: kratos/license.txt

#include <limits>

#include "containers/model.h"
#include "geometries/point_2d.h"
#include "custom_utilities/qsvms_free_dof_residual_criteria.h"
#include "solving_strategies/convergencecriterias/and_criteria.h"
#include "solving_strategies/convergencecriterias/displacement_criteria.h"
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"

namespace Kratos::Testing {
namespace {

class ResidualProbeCondition : public Condition
{
public:
    ResidualProbeCondition(IndexType Id, GeometryType::Pointer pGeometry, double Factor)
        : Condition(Id, pGeometry), mFactor(Factor) {}

    void CalculateLocalSystem(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo&) override
    {
        rLHS = ZeroMatrix(3, 3);
        rRHS = ZeroVector(3);
        const auto& r_node = GetGeometry()[0];
        rRHS[0] = mFactor*r_node.FastGetSolutionStepValue(VELOCITY)[0];
        rRHS[1] = mFactor*r_node.FastGetSolutionStepValue(VELOCITY)[1];
        rRHS[2] = mFactor*r_node.FastGetSolutionStepValue(PRESSURE);
    }

private:
    double mFactor;
};

} // namespace

KRATOS_TEST_CASE_IN_SUITE(QsvmsPicardRequiresUpdatedResidualAndIncrement, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    r_part.AddNodalSolutionStepVariable(VELOCITY);
    r_part.AddNodalSolutionStepVariable(PRESSURE);
    auto p_node = r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    p_node->AddDof(VELOCITY_X).SetEquationId(0);
    p_node->AddDof(VELOCITY_Y);
    p_node->AddDof(PRESSURE);
    p_node->Fix(VELOCITY_Y);
    p_node->Fix(PRESSURE);
    p_node->FastGetSolutionStepValue(VELOCITY)[0] = 0.1;
    p_node->FastGetSolutionStepValue(VELOCITY)[1] = 100.0;
    p_node->FastGetSolutionStepValue(PRESSURE) = 200.0;
    auto p_geometry = Kratos::make_shared<Point2D<Node>>(p_node);
    r_part.AddCondition(Kratos::make_intrusive<ResidualProbeCondition>(1, p_geometry, 1.0));
    r_part.AddCondition(Kratos::make_intrusive<ResidualProbeCondition>(2, p_geometry, 2.0));

    using SparseSpace = DefaultSparseSpaceType;
    using LocalSpace = DefaultLocalSpaceType;
    auto p_increment = Kratos::make_shared<DisplacementCriteria<SparseSpace, LocalSpace>>(0.1, 1e-6);
    auto p_residual = Kratos::make_shared<QsvmsFreeDofResidualCriteria>(0.1);
    And_Criteria<SparseSpace, LocalSpace> combined(p_increment, p_residual);
    ModelPart::DofsArrayType dofs;
    dofs.push_back(p_node->pGetDof(VELOCITY_X));
    CompressedMatrix matrix;
    Vector dx(1), rhs;
    combined.Initialize(r_part);
    combined.InitializeSolutionStep(r_part, dofs, matrix, dx, rhs);

    // Small update alone is insufficient: the two local residuals sum to 0.3.
    dx[0] = 0.001;
    KRATOS_EXPECT_FALSE(combined.PostCriteria(r_part, dofs, matrix, dx, rhs));
    KRATOS_EXPECT_NEAR(p_residual->GetLastResidual(), 0.3, 1e-12);
    // A converged residual alone is also insufficient when the update is large.
    p_node->FastGetSolutionStepValue(VELOCITY)[0] = 0.02;
    dx[0] = 0.1;
    KRATOS_EXPECT_FALSE(combined.PostCriteria(r_part, dofs, matrix, dx, rhs));
    KRATOS_EXPECT_NEAR(p_residual->GetLastResidual(), 0.06, 1e-12);
    dx[0] = 0.001;
    KRATOS_EXPECT_TRUE(combined.PostCriteria(r_part, dofs, matrix, dx, rhs));
    KRATOS_EXPECT_EQ(p_residual->GetHistory().size(), 3);
    KRATOS_EXPECT_NEAR(p_residual->GetHistory().back()[1], 0.06, 1e-12);
    KRATOS_EXPECT_NEAR(p_residual->GetHistory().back()[2], 100.00000199999998, 1e-8);
    KRATOS_EXPECT_NEAR(p_residual->GetHistory().back()[3], 0.001, 1e-12);
    // Non-finite residuals must not satisfy the criterion.
    p_node->FastGetSolutionStepValue(VELOCITY)[0] = std::numeric_limits<double>::quiet_NaN();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(combined.PostCriteria(r_part, dofs, matrix, dx, rhs),
                                     "Non-finite QSVMS solution update");
}

} // namespace Kratos::Testing
