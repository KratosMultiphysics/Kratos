// Six-DOF extension of the IgaApplication spatial beam interface.
#pragma once

#include "includes/element.h"
#include "iga_application_variables.h"
#include "custom_utilities/timoshenko_beam_kinematics.h"
#include "custom_utilities/timoshenko_beam_strain_projection.h"

namespace Kratos
{
/** Static, elastic, geometrically nonlinear Timoshenko beam on NURBS quadrature geometry.
 * ROTATION is a GLOBAL trial increment relative to the current Newton state.
 * The controlled Strategy accepts/re-centers each Newton correction, then rebuilds
 * the residual. Accepted solution-step history is immutable until final commit.
 * Section resultants use reference arc length and material axes (t,n,v).
 * Finite physical point moments require TimoshenkoBeamPointMomentCondition3D1N.
 */
class KRATOS_API(IGA_APPLICATION) IsogeometricTimoshenkoBeamElement final : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(IsogeometricTimoshenkoBeamElement);

    IsogeometricTimoshenkoBeamElement() = default;
    IsogeometricTimoshenkoBeamElement(IndexType NewId, GeometryType::Pointer pGeometry)
        : Element(NewId, pGeometry) {}
    IsogeometricTimoshenkoBeamElement(IndexType NewId, GeometryType::Pointer pGeometry,
                                    PropertiesType::Pointer pProperties)
        : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry,
                            PropertiesType::Pointer pProperties) const override;
    Element::Pointer Create(IndexType NewId, const NodesArrayType& rNodes,
                            PropertiesType::Pointer pProperties) const override;
    Element::Pointer Clone(IndexType NewId, const NodesArrayType& rNodes) const override;

    // Configure the projection before rotation history is initialized.
    // Element data stores the reference signature separately from the committed rotations.
    void CheckProjectionSetupAllowed() const;
    void SetProjectionBasis(const Matrix& rBasis);

    void Initialize(const ProcessInfo& rInfo) override;
    void InitializeSolutionStep(const ProcessInfo& rInfo) override;
    void FinalizeSolutionStep(const ProcessInfo& rInfo) override;
    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rInfo) const override;
    void GetDofList(DofsVectorType& rDofs, const ProcessInfo& rInfo) const override;
    void GetValuesVector(Vector& rValues, int Step = 0) const override;
    int Check(const ProcessInfo& rInfo) const override;

    void CalculateLocalSystem(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo) override;
    void CalculateLeftHandSide(MatrixType& rLHS, const ProcessInfo& rInfo) override;
    void CalculateRightHandSide(VectorType& rRHS, const ProcessInfo& rInfo) override;
    void CalculateMassMatrix(MatrixType& rMass, const ProcessInfo& rInfo) override;
    void CalculateDampingMatrix(MatrixType& rDamping, const ProcessInfo& rInfo) override;
    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
        std::vector<Vector>& rOutput, const ProcessInfo& rInfo) override;
    void CalculateOnIntegrationPoints(const Variable<double>& rVariable,
        std::vector<double>& rOutput, const ProcessInfo& rInfo) override;

    void CalculateOnIntegrationPoints(const Variable<Matrix>& rVariable,
        std::vector<Matrix>& rOutput, const ProcessInfo& rInfo) override;

    std::string Info() const override { return "IsogeometricTimoshenkoBeamElement"; }

private:
    using Frame = TimoshenkoBeamKinematics::Frame;
    using Strains = std::array<TimoshenkoBeamKinematics::Jet, 6>;

    using RotationState = TimoshenkoBeamKinematics::RotationState;
    std::vector<RotationState> mCommitted;
    std::vector<RotationState> mWorking; // Transient; never serialized as accepted history.
    bool mStepActive = false;
    bool mStepInitialized = false;
    bool mStepFinalized = false;

    bool mProjectionModeCaptured = false;
    bool mProjectionExpected = false;
    void ValidateProjectionConfiguration() const;
    std::string ProjectionReferenceSignature() const;
    TimoshenkoBeamStrainProjection::Result EvaluateProjected(bool Gradient, bool Hessian) const;
    void CalculateProjected(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo,
        bool ComputeLHS, bool ComputeRHS) const;

    friend class TimoshenkoBeamRotationStateUtility;
    const RotationState& CommittedState(IndexType Point) const;
    const RotationState& EvaluationState(IndexType Point) const;
    std::array<double, 9> ReadPoint(IndexType Point, Matrix& rFieldMap,
        double& rWeight, Frame& rReference) const;
    std::array<double, 6> SectionStiffness() const;
    Frame ReferenceFrame(IndexType Point, const array_1d<double, 3>& rTangent) const;
    Strains EvaluatePoint(IndexType Point, Matrix& rFieldMap, double& rWeight) const;
    void CalculateAll(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo,
                      bool ComputeLHS, bool ComputeRHS) const;

    friend class Serializer;
    void save(Serializer& rSerializer) const override
    {
        ValidateProjectionConfiguration();
        KRATOS_ERROR_IF(mStepActive) << "Restart is supported only between accepted beam solution steps.";
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element);
        rSerializer.save("RotationHistorySize", mCommitted.size());
        for (const auto& r_state : mCommitted) {
            rSerializer.save("LambdaCommitted", r_state.Lambda);
            rSerializer.save("LambdaCommittedDerivative", r_state.Derivative);
        }
    }
    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
        SizeType size = 0;
        rSerializer.load("RotationHistorySize", size);
        mCommitted.resize(size);
        for (auto& r_state : mCommitted) {
            rSerializer.load("LambdaCommitted", r_state.Lambda);
            rSerializer.load("LambdaCommittedDerivative", r_state.Derivative);
        }
        mWorking.clear();
        mStepActive = mStepInitialized = mStepFinalized = false;
        mProjectionModeCaptured = true;
        mProjectionExpected = Has(TIMOSHENKO_PROJECTION_BASIS);
        ValidateProjectionConfiguration();
    }
};
} // namespace Kratos
