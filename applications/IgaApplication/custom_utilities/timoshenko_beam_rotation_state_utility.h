#pragma once

#include "includes/model_part.h"
#include "custom_elements/isogeometric_timoshenko_beam_element.h"

namespace Kratos
{
/** Accepted-step / working-iteration transaction, owned by the custom Strategy.
 * Serial/shared-memory root ModelParts only. Python history access is read-only.
 */
class KRATOS_API(IGA_APPLICATION) TimoshenkoBeamRotationStateUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(TimoshenkoBeamRotationStateUtility);
    explicit TimoshenkoBeamRotationStateUtility(ModelPart& rModelPart) : mrModelPart(rModelPart) {}
    ~TimoshenkoBeamRotationStateUtility() { Rollback(); }
    TimoshenkoBeamRotationStateUtility(const TimoshenkoBeamRotationStateUtility&) = delete;
    TimoshenkoBeamRotationStateUtility& operator=(const TimoshenkoBeamRotationStateUtility&) = delete;

    void Begin(int PlanarRotationAxis);
    void ApplyBoundaryLift();
    void AcceptCorrection();
    void PrepareCommit();
    void VerifyPrepared() const;
    void Commit();
    void Rollback();
    void CheckZeroIncrements() const;
    bool IsActive() const { return mActive; }
    std::size_t Generation() const { return mGeneration; }
    std::size_t BoundaryLiftCount() const { return mBoundaryLiftCount; }
    std::size_t NonzeroBoundaryLiftCount() const { return mNonzeroBoundaryLiftCount; }
    double CommittedChange() const;
    std::vector<double> CopyWorkingValues() const;
    double WorkingChange(const std::vector<double>& rReference) const;
    bool IsTrialAdmissible() const;
    static Matrix GetCommittedState(const Element& rElement, std::size_t Point);
    static Matrix GetWorkingState(const Element& rElement, std::size_t Point);

private:
    using Beam = IsogeometricTimoshenkoBeamElement;
    using RotationState = TimoshenkoBeamKinematics::RotationState;
    struct DofSnapshot {
        Dof<double>* pDof;
        double Value;
        double Reaction;
        bool Fixed;
    };
    struct NodeSnapshot {
        Node* pNode;
        array_1d<double, 3> Coordinates;
    };
    ModelPart& mrModelPart;
    std::vector<Beam*> mBeams;
    std::vector<Node*> mBeamNodes;
    std::vector<DofSnapshot> mDofs;
    std::vector<NodeSnapshot> mNodes;
    std::vector<std::vector<RotationState>> mInitialCommitted;
    std::vector<std::vector<RotationState>> mCandidates;
    std::vector<DofSnapshot> mPreparedDofs;
    std::vector<array_1d<double, 3>> mPreparedCoordinates;
    std::vector<double> mPreparedPhysical;
    bool mActive = false;
    bool mPrepared = false;
    int mPlanarRotationAxis = -1;
    std::size_t mGeneration = 0;
    std::size_t mBoundaryLiftCount = 0;
    std::size_t mNonzeroBoundaryLiftCount = 0;
    bool mHadIteration = false;
    bool mHadRatio = false;
    bool mHadResidual = false;
    int mSavedIteration = 0;
    double mSavedRatio = 0.0;
    double mSavedResidual = 0.0;

    void ValidateInterface();
    void CheckPlanarIncrements() const;
    void PrepareWorkingUpdate();
    void PublishWorkingUpdate();
    std::vector<double> CapturePhysicalState() const;
    static void CheckState(const RotationState& rState);
    static Matrix StateMatrix(const RotationState& rState);
};
} // namespace Kratos
