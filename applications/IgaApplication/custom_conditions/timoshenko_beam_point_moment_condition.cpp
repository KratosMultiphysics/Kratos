#include "custom_conditions/timoshenko_beam_point_moment_condition.h"
#include "custom_utilities/timoshenko_beam_kinematics.h"
#include "includes/checks.h"
#include "includes/variables.h"

namespace Kratos
{
namespace
{
const std::array<const Variable<double>*, 3> rotation_dofs = {&ROTATION_X, &ROTATION_Y, &ROTATION_Z};
}

void TimoshenkoBeamPointMomentCondition::EquationIdVector(
    EquationIdVectorType& rResult, const ProcessInfo& rInfo) const
{
    rResult.resize(3, false);
    for (IndexType i = 0; i < 3; ++i) {
        rResult[i] = GetGeometry()[0].GetDof(*rotation_dofs[i]).EquationId();
    }
}

void TimoshenkoBeamPointMomentCondition::GetDofList(
    DofsVectorType& rDofs, const ProcessInfo& rInfo) const
{
    rDofs.resize(3);
    for (IndexType i = 0; i < 3; ++i) {
        rDofs[i] = GetGeometry()[0].pGetDof(*rotation_dofs[i]);
    }
}

void TimoshenkoBeamPointMomentCondition::CalculateLocalSystem(
    MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo)
{
    KRATOS_TRY
    const auto& r_rotation = GetGeometry()[0].FastGetSolutionStepValue(ROTATION);
    KRATOS_ERROR_IF(norm_2(r_rotation) >= Globals::Pi) << "Trial rotation increment must remain below pi radians.";
    const auto& r_moment = GetValue(MOMENT);
    TimoshenkoBeamKinematics::Vector3 theta{}, moment{};
    for (IndexType i = 0; i < 3; ++i) {
        theta[i] = TimoshenkoBeamKinematics::Jet::Independent(r_rotation[i], i);
        moment[i] = TimoshenkoBeamKinematics::Jet(r_moment[i]);
    }
    const auto coefficients = TimoshenkoBeamKinematics::rotation_coefficients(theta);
    // Q=D Qc, delta(Q) Q^T=delta(D) D^T: committed orientation cancels.
    // Spatial virtual spin = Jl(Delta w) delta(Delta w), so f_increment=Jr M.
    const auto generalized_moment = TimoshenkoBeamKinematics::apply_polynomial(
        theta, moment, coefficients[1], coefficients[2]);
    rLHS = ZeroMatrix(3, 3);
    rRHS = ZeroVector(3);
    for (IndexType i = 0; i < 3; ++i) {
        rRHS[i] = generalized_moment[i].Value;
        for (IndexType j = 0; j < 3; ++j) {
            // External-force derivative enters the Newton tangent with a minus sign.
            rLHS(i, j) = -generalized_moment[i].Gradient[j];
        }
    }
    KRATOS_CATCH("")
}

void TimoshenkoBeamPointMomentCondition::CalculateRightHandSide(VectorType& rRHS, const ProcessInfo& rInfo)
{
    Matrix unused;
    CalculateLocalSystem(unused, rRHS, rInfo);
}

void TimoshenkoBeamPointMomentCondition::CalculateLeftHandSide(MatrixType& rLHS, const ProcessInfo& rInfo)
{
    Vector unused;
    CalculateLocalSystem(rLHS, unused, rInfo);
}

int TimoshenkoBeamPointMomentCondition::Check(const ProcessInfo& rInfo) const
{
    KRATOS_ERROR_IF(GetGeometry().size() != 1) << "Point moment condition needs exactly one node.";
    KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ROTATION, GetGeometry()[0]);
    for (const auto* p_variable : rotation_dofs) {
        KRATOS_CHECK_DOF_IN_NODE((*p_variable), GetGeometry()[0]);
    }
    KRATOS_ERROR_IF(!Has(MOMENT)) << "Set the physical GLOBAL moment on the condition using MOMENT.";
    for (IndexType i = 0; i < 3; ++i) {
        KRATOS_ERROR_IF(!std::isfinite(GetValue(MOMENT)[i])) << "MOMENT must be finite.";
    }
    return 0;
}
} // namespace Kratos
