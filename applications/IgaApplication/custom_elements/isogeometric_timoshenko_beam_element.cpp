#include "custom_elements/isogeometric_timoshenko_beam_element.h"
#include "includes/checks.h"
#include "utilities/math_utils.h"

namespace Kratos
{
namespace
{
// Never assume that different variables occupy consecutive positions in a node.
const std::array<const Variable<double>*, 6> beam_dofs = {
    &DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z,
    &ROTATION_X, &ROTATION_Y, &ROTATION_Z};
}

Element::Pointer IsogeometricTimoshenkoBeamElement::Create(
    IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<IsogeometricTimoshenkoBeamElement>(NewId, pGeometry, pProperties);
}

Element::Pointer IsogeometricTimoshenkoBeamElement::Create(
    IndexType NewId, const NodesArrayType& rNodes, PropertiesType::Pointer pProperties) const
{
    return Create(NewId, GetGeometry().Create(rNodes), pProperties);
}

Element::Pointer IsogeometricTimoshenkoBeamElement::Clone(
    IndexType NewId, const NodesArrayType& rNodes) const
{
    ValidateProjectionConfiguration();
    // Copy the quadrature data explicitly when rebuilding the geometry on the supplied nodes.
    KRATOS_ERROR_IF(rNodes.size() != GetGeometry().size()) << "Clone needs the same control-point count.";
    auto p_geometry = GetGeometry().Create(NewId, rNodes);
    p_geometry->SetGeometryShapeFunctionContainer(
        GetGeometry().GetGeometryData().GetGeometryShapeFunctionContainer());
    p_geometry->SetData(GetGeometry().GetData());
    KRATOS_ERROR_IF(mStepActive) << "Clone the beam only between accepted solution steps.";
    auto p_element = Kratos::make_intrusive<IsogeometricTimoshenkoBeamElement>(NewId, p_geometry, pGetProperties());
    p_element->mCommitted = mCommitted;
    p_element->SetData(GetData());
    p_element->SetFlags(GetFlags());
    p_element->mProjectionModeCaptured = mProjectionModeCaptured;
    p_element->mProjectionExpected = mProjectionExpected;
    p_element->ValidateProjectionConfiguration();
    return p_element;
}

void IsogeometricTimoshenkoBeamElement::Initialize(const ProcessInfo& rInfo)
{
    ValidateProjectionConfiguration();
    mProjectionModeCaptured = true;
    mProjectionExpected = Has(TIMOSHENKO_PROJECTION_BASIS);
    if (mCommitted.empty()) {
        mCommitted.resize(GetGeometry().IntegrationPointsNumber());
    }
    KRATOS_ERROR_IF(mCommitted.size() != GetGeometry().IntegrationPointsNumber())
        << "Beam quadrature cannot change after rotation history has been initialized.";
}

void IsogeometricTimoshenkoBeamElement::InitializeSolutionStep(const ProcessInfo& rInfo)
{
    KRATOS_ERROR_IF_NOT(mStepActive)
        << "Use timoshenko_beam_step_controller.TimoshenkoBeamStepController.solve_step(); "
        << "the iteration-level beam requires TimoshenkoBeamNewtonRaphsonStrategy.";
    KRATOS_ERROR_IF(mWorking.size() != mCommitted.size()) << "Working rotation state is not initialized.";
    KRATOS_ERROR_IF(mStepInitialized) << "Beam solution step already initialized.";
    mStepInitialized = true;
}

void IsogeometricTimoshenkoBeamElement::FinalizeSolutionStep(const ProcessInfo& rInfo)
{
    KRATOS_ERROR_IF_NOT(mStepActive && mStepInitialized)
        << "Beam solution step must be managed by TimoshenkoBeamStepController.";
    // Finalize is not an acceptance decision. The controller commits afterwards.
    mStepFinalized = true;
}

const IsogeometricTimoshenkoBeamElement::RotationState&
IsogeometricTimoshenkoBeamElement::CommittedState(IndexType Point) const
{
    static const RotationState initial_state;
    return mCommitted.empty() ? initial_state : mCommitted.at(Point);
}

const IsogeometricTimoshenkoBeamElement::RotationState&
IsogeometricTimoshenkoBeamElement::EvaluationState(IndexType Point) const
{
    return mStepActive ? mWorking.at(Point) : CommittedState(Point);
}

void IsogeometricTimoshenkoBeamElement::EquationIdVector(
    EquationIdVectorType& rResult, const ProcessInfo& rInfo) const
{
    rResult.resize(6 * GetGeometry().size(), false);
    for (IndexType i = 0; i < GetGeometry().size(); ++i) {
        for (IndexType a = 0; a < 6; ++a) {
            rResult[6 * i + a] = GetGeometry()[i].GetDof(*beam_dofs[a]).EquationId();
        }
    }
}

void IsogeometricTimoshenkoBeamElement::GetDofList(
    DofsVectorType& rDofs, const ProcessInfo& rInfo) const
{
    rDofs.resize(6 * GetGeometry().size());
    for (IndexType i = 0; i < GetGeometry().size(); ++i) {
        for (IndexType a = 0; a < 6; ++a) {
            rDofs[6 * i + a] = GetGeometry()[i].pGetDof(*beam_dofs[a]);
        }
    }
}

void IsogeometricTimoshenkoBeamElement::GetValuesVector(Vector& rValues, int Step) const
{
    rValues.resize(6 * GetGeometry().size(), false);
    for (IndexType i = 0; i < GetGeometry().size(); ++i) {
        for (IndexType a = 0; a < 6; ++a) {
            rValues[6 * i + a] = GetGeometry()[i].FastGetSolutionStepValue(*beam_dofs[a], Step);
        }
    }
}

std::array<double, 6> IsogeometricTimoshenkoBeamElement::SectionStiffness() const
{
    const auto& r_properties = GetProperties();
    const double young = r_properties[YOUNG_MODULUS];
    const double shear = young / (2.0 * (1.0 + r_properties[POISSON_RATIO]));
    // Order: axial, shear along n, shear along v, twist, bending about n, bending about v.
    return {young * r_properties[CROSS_AREA],
            shear * r_properties[TIMOSHENKO_SHEAR_AREA_2],
            shear * r_properties[TIMOSHENKO_SHEAR_AREA_3],
            shear * r_properties[I_T], young * r_properties[I_N], young * r_properties[I_V]};
}

IsogeometricTimoshenkoBeamElement::Frame IsogeometricTimoshenkoBeamElement::ReferenceFrame(
    IndexType Point, const array_1d<double, 3>& rTangent) const
{
    array_1d<double, 3> normal = ZeroVector(3);
    const auto& r_properties = GetProperties();
    if (r_properties.Has(LOCAL_AXIS_ORIENTATION)) {
        const Matrix& r_table = r_properties[LOCAL_AXIS_ORIENTATION];
        const double parameter = GetGeometry().IntegrationPoints()[Point][0];
        KRATOS_ERROR_IF(parameter < r_table(0, 0) - 1e-12 ||
                        parameter > r_table(r_table.size1() - 1, 0) + 1e-12)
            << "LOCAL_AXIS_ORIENTATION does not cover the beam parameter domain.";
        IndexType upper = 1;
        while (upper + 1 < r_table.size1() && parameter > r_table(upper, 0)) {
            ++upper;
        }
        const double fraction = (parameter - r_table(upper - 1, 0)) /
            (r_table(upper, 0) - r_table(upper - 1, 0));
        for (IndexType a = 0; a < 3; ++a) {
            normal[a] = (1.0 - fraction) * r_table(upper - 1, a + 1)
                        + fraction * r_table(upper, a + 1);
        }
    } else {
        const Vector& r_normal = r_properties[N_0];
        for (IndexType a = 0; a < 3; ++a) {
            normal[a] = r_normal[a];
        }
    }
    const double original_norm = norm_2(normal);
    normal -= inner_prod(normal, rTangent) * rTangent;
    const double normal_norm = norm_2(normal);
    KRATOS_ERROR_IF(!std::isfinite(normal_norm) || original_norm == 0.0 ||
                    normal_norm < 1e-10 * original_norm)
        << "Reference section normal is zero or parallel to the tangent in element " << Id();
    normal /= normal_norm;
    const array_1d<double, 3> binormal = MathUtils<double>::CrossProduct(rTangent, normal);
    Frame frame{};
    for (IndexType a = 0; a < 3; ++a) {
        frame[a] = {rTangent[a], normal[a], binormal[a]};
    }
    return frame;
}

std::array<double, 9> IsogeometricTimoshenkoBeamElement::ReadPoint(
    IndexType Point, Matrix& rFieldMap, double& rWeight, Frame& rReference) const
{
    const auto& r_geometry = GetGeometry();
    const Matrix& r_n = r_geometry.ShapeFunctionsValues();
    const Matrix& r_dn = r_geometry.ShapeFunctionDerivatives(1, Point);
    array_1d<double, 3> reference_derivative = ZeroVector(3);
    for (IndexType i = 0; i < r_geometry.size(); ++i) {
        reference_derivative += r_dn(i, 0) * r_geometry[i].GetInitialPosition();
    }
    const double jacobian = norm_2(reference_derivative);
    KRATOS_ERROR_IF(!std::isfinite(jacobian) || jacobian <= 0.0)
        << "Degenerate reference curve in element " << Id();
    const array_1d<double, 3> tangent = reference_derivative / jacobian;
    rWeight = r_geometry.IntegrationPoints()[Point].Weight() * jacobian;
    KRATOS_ERROR_IF(!std::isfinite(rWeight) || rWeight <= 0.0)
        << "Timoshenko beam requires positive quadrature weights.";
    rFieldMap = ZeroMatrix(TimoshenkoBeamKinematics::FieldSize, 6 * r_geometry.size());
    std::array<double, TimoshenkoBeamKinematics::FieldSize> fields{};
    for (IndexType i = 0; i < r_geometry.size(); ++i) {
        const double derivative_s = r_dn(i, 0) / jacobian;
        const auto& r_displacement = r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT);
        const auto& r_rotation = r_geometry[i].FastGetSolutionStepValue(ROTATION);
        for (IndexType a = 0; a < 3; ++a) {
            KRATOS_ERROR_IF(!std::isfinite(r_displacement[a]) || !std::isfinite(r_rotation[a]))
                << "DISPLACEMENT and ROTATION must be finite in element " << Id();
        }
        // Only the current Newton trial is restricted; accumulated orientation has no pi limit.
        KRATOS_ERROR_IF(norm_2(r_rotation) >= Globals::Pi)
            << "Trial rotation increment must remain below pi radians; retry with a smaller load step.";
        for (IndexType a = 0; a < 3; ++a) {
            fields[a] += derivative_s * r_displacement[a];
            fields[3 + a] += r_n(Point, i) * r_rotation[a];
            fields[6 + a] += derivative_s * r_rotation[a];
            rFieldMap(a, 6 * i + a) = derivative_s;
            rFieldMap(3 + a, 6 * i + 3 + a) = r_n(Point, i);
            rFieldMap(6 + a, 6 * i + 3 + a) = derivative_s;
        }
    }
    rReference = ReferenceFrame(Point, tangent);
    return fields;
}

IsogeometricTimoshenkoBeamElement::Strains IsogeometricTimoshenkoBeamElement::EvaluatePoint(
    IndexType Point, Matrix& rFieldMap, double& rWeight) const
{
    Frame reference{};
    const auto fields = ReadPoint(Point, rFieldMap, rWeight, reference);
    return TimoshenkoBeamKinematics::evaluate_strains(fields, reference, EvaluationState(Point));
}

void IsogeometricTimoshenkoBeamElement::CalculateAll(
    MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo,
    bool ComputeLHS, bool ComputeRHS) const
{
    KRATOS_TRY
    ValidateProjectionConfiguration();
    if (Has(TIMOSHENKO_PROJECTION_BASIS)) {
        CalculateProjected(rLHS, rRHS, rInfo, ComputeLHS, ComputeRHS);
        return;
    }
    const SizeType size = 6 * GetGeometry().size();
    if (ComputeLHS) {
        rLHS = ZeroMatrix(size, size);
    }
    if (ComputeRHS) {
        rRHS = ZeroVector(size);
    }
    const int build_level = rInfo.Has(BUILD_LEVEL) ? rInfo[BUILD_LEVEL] : 0;
    KRATOS_ERROR_IF(build_level < 0 || build_level > 2) << "BUILD_LEVEL must be 0, 1, or 2.";
    const auto stiffness = SectionStiffness();
    for (IndexType q = 0; q < GetGeometry().IntegrationPointsNumber(); ++q) {
        Matrix field_map;
        double weight = 0.0;
        const auto strains = EvaluatePoint(q, field_map, weight);
        Vector field_force = ZeroVector(9);
        Matrix field_tangent = ZeroMatrix(9, 9);
        for (IndexType a = 0; a < 6; ++a) {
            const double stress = stiffness[a] * strains[a].Value;
            for (IndexType i = 0; i < 9; ++i) {
                if (ComputeRHS) {
                    field_force[i] += stress * strains[a].Gradient[i];
                }
                if (ComputeLHS) {
                    for (IndexType j = 0; j < 9; ++j) {
                        if (build_level != 2) {
                            field_tangent(i, j) += stiffness[a] * strains[a].Gradient[i] * strains[a].Gradient[j];
                        }
                        if (build_level != 1) {
                            field_tangent(i, j) += stress * strains[a].Hessian[9 * i + j];
                        }
                    }
                }
            }
        }
        if (ComputeLHS) {
            const Matrix mapped_tangent = prod(field_tangent, field_map);
            noalias(rLHS) += weight * prod(trans(field_map), mapped_tangent);
        }
        if (ComputeRHS) {
            // Kratos residual is external minus internal force; loads are separate conditions.
            noalias(rRHS) -= weight * prod(trans(field_map), field_force);
        }
    }
    KRATOS_CATCH("")
}

void IsogeometricTimoshenkoBeamElement::CalculateLocalSystem(
    MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo)
{
    CalculateAll(rLHS, rRHS, rInfo, true, true);
}

void IsogeometricTimoshenkoBeamElement::CalculateLeftHandSide(MatrixType& rLHS, const ProcessInfo& rInfo)
{
    Vector unused;
    CalculateAll(rLHS, unused, rInfo, true, false);
}

void IsogeometricTimoshenkoBeamElement::CalculateRightHandSide(VectorType& rRHS, const ProcessInfo& rInfo)
{
    Matrix unused;
    CalculateAll(unused, rRHS, rInfo, false, true);
}

int IsogeometricTimoshenkoBeamElement::Check(const ProcessInfo& rInfo) const
{
    KRATOS_TRY
    ValidateProjectionConfiguration();
    const int base_result = Element::Check(rInfo);
    KRATOS_ERROR_IF(GetGeometry().WorkingSpaceDimension() != 3 || GetGeometry().LocalSpaceDimension() != 1)
        << "IsogeometricTimoshenkoBeamElement requires a 3D curve quadrature geometry.";
    KRATOS_ERROR_IF(GetGeometry().size() < 2 || GetGeometry().IntegrationPointsNumber() == 0)
        << "Beam needs at least two control points and one quadrature point.";
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node);
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ROTATION, r_node);
        for (const auto* p_dof : beam_dofs) {
            KRATOS_CHECK_DOF_IN_NODE((*p_dof), r_node);
        }
    }
    const auto& r_properties = GetProperties();
    for (const auto* p_variable : {&YOUNG_MODULUS, &CROSS_AREA, &I_T, &I_N, &I_V,
                                   &TIMOSHENKO_SHEAR_AREA_2, &TIMOSHENKO_SHEAR_AREA_3}) {
        KRATOS_ERROR_IF(!r_properties.Has(*p_variable)) << "Missing " << p_variable->Name();
        KRATOS_ERROR_IF(!std::isfinite(r_properties[*p_variable]) || r_properties[*p_variable] <= 0.0)
            << p_variable->Name() << " must be finite and positive.";
    }
    KRATOS_ERROR_IF(!r_properties.Has(POISSON_RATIO)) << "Missing POISSON_RATIO.";
    const double poisson = r_properties[POISSON_RATIO];
    KRATOS_ERROR_IF(!std::isfinite(poisson) || poisson <= -1.0 || poisson >= 0.5)
        << "Isotropic linear elasticity requires -1 < POISSON_RATIO < 0.5.";
    KRATOS_ERROR_IF(r_properties.Has(CONSTITUTIVE_LAW))
        << "This element uses the elastic section properties directly; remove CONSTITUTIVE_LAW.";
    if (r_properties.Has(LOCAL_AXIS_ORIENTATION)) {
        const Matrix& r_table = r_properties[LOCAL_AXIS_ORIENTATION];
        KRATOS_ERROR_IF(r_table.size1() < 2 || r_table.size2() != 4)
            << "LOCAL_AXIS_ORIENTATION requires at least two [parameter,nx,ny,nz] rows.";
        for (IndexType i = 0; i < r_table.size1(); ++i) {
            for (IndexType j = 0; j < 4; ++j) {
                KRATOS_ERROR_IF(!std::isfinite(r_table(i, j))) << "Nonfinite reference orientation.";
            }
            KRATOS_ERROR_IF(i > 0 && r_table(i, 0) <= r_table(i - 1, 0))
                << "Reference orientation parameters must be strictly increasing.";
        }
    } else {
        KRATOS_ERROR_IF(!r_properties.Has(N_0)) << "Provide LOCAL_AXIS_ORIENTATION or a three-component N_0.";
        KRATOS_ERROR_IF(r_properties[N_0].size() != 3) << "N_0 must have three components.";
    }
    for (IndexType q = 0; q < GetGeometry().IntegrationPointsNumber(); ++q) {
        Matrix field_map;
        double weight = 0.0;
        EvaluatePoint(q, field_map, weight);
    }
    return base_result;
    KRATOS_CATCH("")
}

void IsogeometricTimoshenkoBeamElement::CalculateOnIntegrationPoints(
    const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rInfo)
{
    ValidateProjectionConfiguration();
    KRATOS_ERROR_IF(rVariable != TIMOSHENKO_GENERALIZED_STRAIN && rVariable != TIMOSHENKO_GENERALIZED_STRESS &&
        rVariable != TIMOSHENKO_RAW_GENERALIZED_STRAIN)
        << "Unsupported beam output: " << rVariable.Name();
    rOutput.resize(GetGeometry().IntegrationPointsNumber());
    if (Has(TIMOSHENKO_PROJECTION_BASIS) && rVariable != TIMOSHENKO_RAW_GENERALIZED_STRAIN) {
        const auto response = EvaluateProjected(false, false);
        for (IndexType q = 0; q < rOutput.size(); ++q) {
            rOutput[q].resize(6, false);
            for (IndexType a = 0; a < 6; ++a)
                rOutput[q][a] = rVariable == TIMOSHENKO_GENERALIZED_STRESS ?
                    response.Stresses[q][a] : response.Strains[q][a].Value;
        }
        return;
    }
    const auto stiffness = SectionStiffness();
    for (IndexType q = 0; q < rOutput.size(); ++q) {
        Matrix field_map;
        double weight = 0.0;
        const auto strains = EvaluatePoint(q, field_map, weight);
        rOutput[q].resize(6, false);
        for (IndexType a = 0; a < 6; ++a) {
            rOutput[q][a] = strains[a].Value * (rVariable == TIMOSHENKO_GENERALIZED_STRESS ? stiffness[a] : 1.0);
        }
    }
}

void IsogeometricTimoshenkoBeamElement::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rInfo)
{
    ValidateProjectionConfiguration();
    KRATOS_ERROR_IF(rVariable != STRAIN_ENERGY) << "Unsupported beam output: " << rVariable.Name();
    if (Has(TIMOSHENKO_PROJECTION_BASIS)) {
        rOutput = EvaluateProjected(false, false).EnergyDensity;
        return;
    }
    rOutput.assign(GetGeometry().IntegrationPointsNumber(), 0.0);
    const auto stiffness = SectionStiffness();
    for (IndexType q = 0; q < rOutput.size(); ++q) {
        Matrix field_map;
        double weight = 0.0;
        const auto strains = EvaluatePoint(q, field_map, weight);
        for (IndexType a = 0; a < 6; ++a) {
            // Energy per reference length; quadrature weight is applied by the caller.
            rOutput[q] += 0.5 * stiffness[a] * strains[a].Value * strains[a].Value;
        }
    }
}

void IsogeometricTimoshenkoBeamElement::CalculateOnIntegrationPoints(
    const Variable<Matrix>& rVariable, std::vector<Matrix>& rOutput, const ProcessInfo& rInfo)
{
    ValidateProjectionConfiguration();
    KRATOS_ERROR_IF(rVariable != LOCAL_AXES_MATRIX) << "Unsupported beam output: " << rVariable.Name();
    rOutput.resize(GetGeometry().IntegrationPointsNumber());
    for (IndexType q = 0; q < rOutput.size(); ++q) {
        Matrix field_map;
        double weight = 0.0;
        Frame reference{};
        const auto fields = ReadPoint(q, field_map, weight, reference);
        const auto trial = TimoshenkoBeamKinematics::trial_state(fields, EvaluationState(q));
        const Frame directors = TimoshenkoBeamKinematics::multiply(trial.Lambda, reference);
        rOutput[q].resize(3, 3, false);
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                rOutput[q](i, j) = directors[i][j]; // Physical directors are COLUMNS.
            }
        }
    }
}

void IsogeometricTimoshenkoBeamElement::CalculateMassMatrix(MatrixType& rMass, const ProcessInfo& rInfo)
{
    KRATOS_ERROR << "IsogeometricTimoshenkoBeamElement currently supports static analysis only.";
}

void IsogeometricTimoshenkoBeamElement::CalculateDampingMatrix(MatrixType& rDamping, const ProcessInfo& rInfo)
{
    KRATOS_ERROR << "IsogeometricTimoshenkoBeamElement has no dynamic damping formulation.";
}
} // namespace Kratos
