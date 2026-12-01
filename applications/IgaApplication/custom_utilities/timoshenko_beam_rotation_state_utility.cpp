#include "custom_utilities/timoshenko_beam_rotation_state_utility.h"
#include "custom_conditions/timoshenko_beam_point_moment_condition.h"
#include "custom_conditions/load_condition.h"
#include <unordered_set>
#include <typeinfo>

namespace Kratos
{
void TimoshenkoBeamRotationStateUtility::ValidateInterface()
{
    KRATOS_ERROR_IF(mrModelPart.IsSubModelPart() || mrModelPart.IsDistributed())
        << "TimoshenkoBeamStepController requires the serial/shared-memory root ModelPart.";
    mBeams.clear();
    mBeamNodes.clear();
    std::unordered_set<std::size_t> node_ids;
    for (auto& r_element : mrModelPart.Elements()) {
        if (auto* p_beam = dynamic_cast<Beam*>(&r_element)) {
            KRATOS_ERROR_IF(p_beam->mStepActive) << "A beam controller transaction is already active.";
            mBeams.push_back(p_beam);
            for (auto& r_node : p_beam->GetGeometry()) {
                if (node_ids.insert(r_node.Id()).second) {
                    mBeamNodes.push_back(&r_node);
                }
            }
        }
    }
    KRATOS_ERROR_IF(mBeams.empty()) << "No IsogeometricTimoshenkoBeamElement in the controller ModelPart.";
    const auto shares_node = [&node_ids](const auto& rEntity) {
        for (const auto& r_node : rEntity.GetGeometry()) {
            if (node_ids.count(r_node.Id()) != 0) return true;
        }
        return false;
    };
    // Conservative allow-list: unknown entities may READ total ROTATION even without
    // listing a rotational DOF. An explicit adapter/audit is required for such coupling.
    for (const auto& r_element : mrModelPart.Elements()) {
        KRATOS_ERROR_IF(shares_node(r_element) && dynamic_cast<const Beam*>(&r_element) == nullptr)
            << "Unsupported shared beam node with element " << r_element.Id()
            << ": ROTATION is an iteration increment, not a total rotation.";
    }
    for (const auto& r_condition : mrModelPart.Conditions()) {
        const bool moment = dynamic_cast<const TimoshenkoBeamPointMomentCondition*>(&r_condition) != nullptr;
        KRATOS_ERROR_IF(shares_node(r_condition) && !moment && typeid(r_condition) != typeid(LoadCondition))
            << "Unsupported shared beam node with condition " << r_condition.Id()
            << ": audit/adapter required for iteration-increment ROTATION.";
        KRATOS_ERROR_IF(moment && !shares_node(r_condition))
            << "Timoshenko point moment must act on a controlled beam node.";
    }
    for (const auto& r_constraint : mrModelPart.MasterSlaveConstraints()) {
        MasterSlaveConstraint::DofPointerVectorType slaves, masters;
        r_constraint.GetDofList(slaves, masters, mrModelPart.GetProcessInfo());
        for (const auto* p_list : {&slaves, &masters}) {
            for (const auto& p_dof : *p_list) {
                const auto& r_variable = p_dof->GetVariable();
                KRATOS_ERROR_IF(node_ids.count(p_dof->Id()) != 0 &&
                    (r_variable == ROTATION_X || r_variable == ROTATION_Y || r_variable == ROTATION_Z))
                    << "Rotational master/slave constraints on beam nodes require an increment-aware adapter.";
            }
        }
    }
}

void TimoshenkoBeamRotationStateUtility::CheckState(const RotationState& rState)
{
    using namespace TimoshenkoBeamKinematics;
    const auto metric = multiply(transpose(rState.Lambda), rState.Lambda);
    const auto spin = multiply(transpose(rState.Lambda), rState.Derivative);
    double derivative_scale = 1.0;
    for (const auto& r_row : rState.Derivative) {
        for (const double value : r_row) {
            KRATOS_ERROR_IF(!std::isfinite(value)) << "Nonfinite committed rotation derivative.";
            derivative_scale = std::max(derivative_scale, std::abs(value));
        }
    }
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            KRATOS_ERROR_IF(!std::isfinite(metric[i][j]) ||
                std::abs(metric[i][j] - (i == j ? 1.0 : 0.0)) > 1e-10)
                << "Committed rotation violates Lambda^T Lambda=I.";
            KRATOS_ERROR_IF(std::abs(spin[i][j] + spin[j][i]) > 1e-10 * derivative_scale)
                << "Committed rotation derivative violates d(Lambda^T Lambda)/ds=0.";
        }
    }
    const auto& r = rState.Lambda;
    const double determinant = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
    KRATOS_ERROR_IF(!std::isfinite(determinant) || std::abs(determinant - 1.0) > 1e-10)
        << "Committed rotation violates det(Lambda)=+1.";
}


void TimoshenkoBeamRotationStateUtility::Begin(int PlanarRotationAxis)
{
    KRATOS_ERROR_IF(mActive) << "Beam transaction already active.";
    KRATOS_ERROR_IF(PlanarRotationAxis < -1 || PlanarRotationAxis > 2) << "Invalid planar_rotation_axis.";
    mPlanarRotationAxis = PlanarRotationAxis;
    ValidateInterface();
    mInitialCommitted.clear();
    mCandidates.clear();
    for (auto* p_beam : mBeams) {
        p_beam->Check(mrModelPart.GetProcessInfo());
        p_beam->Initialize(mrModelPart.GetProcessInfo());
        for (const auto& r_state : p_beam->mCommitted) CheckState(r_state);
        mInitialCommitted.push_back(p_beam->mCommitted);
        mCandidates.push_back(p_beam->mCommitted);
    }
    for (const auto* p_node : mBeamNodes) {
        KRATOS_ERROR_IF(norm_2(p_node->FastGetSolutionStepValue(ROTATION)) != 0.0)
            << "Start each beam step with zero ROTATION; prescribe nonzero step increments "
            << "inside the controller's apply_step callback.";
    }
    mDofs.clear();
    mNodes.clear();
    for (auto& r_node : mrModelPart.Nodes()) {
        mNodes.push_back({&r_node, r_node.Coordinates()});
        for (auto& p_dof : r_node.GetDofs()) {
            mDofs.push_back({p_dof.get(), p_dof->GetSolutionStepValue(),
                p_dof->HasReaction() ? p_dof->GetSolutionStepReactionValue() : 0.0, p_dof->IsFixed()});
        }
    }
    const auto& r_info = mrModelPart.GetProcessInfo();
    mHadIteration = r_info.Has(NL_ITERATION_NUMBER);
    mHadRatio = r_info.Has(CONVERGENCE_RATIO);
    mHadResidual = r_info.Has(RESIDUAL_NORM);
    mSavedIteration = mHadIteration ? r_info[NL_ITERATION_NUMBER] : 0;
    mSavedRatio = mHadRatio ? r_info[CONVERGENCE_RATIO] : 0.0;
    mSavedResidual = mHadResidual ? r_info[RESIDUAL_NORM] : 0.0;
    // Allocate/validate before arming; install all transient copies by nonthrowing swaps.
    mActive = true;
    mPrepared = false;
    mGeneration = mBoundaryLiftCount = mNonzeroBoundaryLiftCount = 0;
    for (std::size_t i = 0; i < mBeams.size(); ++i) {
        mBeams[i]->mWorking.swap(mCandidates[i]);
        mBeams[i]->mStepActive = true;
        mBeams[i]->mStepInitialized = mBeams[i]->mStepFinalized = false;
    }
    mCandidates.clear();
}

void TimoshenkoBeamRotationStateUtility::CheckZeroIncrements() const
{
    KRATOS_ERROR_IF_NOT(mActive) << "No controlled beam transaction.";
    for (const auto* p_node : mBeamNodes) {
        KRATOS_ERROR_IF(norm_2(p_node->FastGetSolutionStepValue(ROTATION)) != 0.0)
            << "Newton iteration must start in the re-centered zero-ROTATION chart.";
    }
}

void TimoshenkoBeamRotationStateUtility::CheckPlanarIncrements() const
{
    if (mPlanarRotationAxis < 0) return;
    const std::size_t axis = static_cast<std::size_t>(mPlanarRotationAxis);
    const double plane_coordinate = mBeamNodes.front()->GetInitialPosition()[axis];
    for (const auto* p_node : mBeamNodes) {
        KRATOS_ERROR_IF(std::abs(p_node->GetInitialPosition()[axis] - plane_coordinate) > 1e-12 ||
            std::abs(p_node->FastGetSolutionStepValue(DISPLACEMENT)[axis]) > 1e-12)
            << "Declared planar rotation requires planar geometry/displacement.";
        for (std::size_t a = 0; a < 3; ++a) {
            KRATOS_ERROR_IF(a != axis && std::abs(p_node->FastGetSolutionStepValue(ROTATION)[a]) > 1e-12)
                << "Correction leaves the declared planar rotational constraint.";
        }
    }
    for (const auto* p_beam : mBeams) {
        for (const auto& r_state : p_beam->mWorking) {
            for (std::size_t a = 0; a < 3; ++a) {
                KRATOS_ERROR_IF(std::abs(r_state.Lambda[a][axis] - (a == axis ? 1.0 : 0.0)) > 1e-10)
                    << "Working orientation is incompatible with the declared plane.";
            }
        }
    }
}

void TimoshenkoBeamRotationStateUtility::ApplyBoundaryLift()
{
    KRATOS_ERROR_IF_NOT(mActive) << "No controlled beam transaction.";
    KRATOS_ERROR_IF(mBoundaryLiftCount != 0) << "Prescribed rotation lift was already applied.";
    const std::array<const Variable<double>*, 3> variables{&ROTATION_X, &ROTATION_Y, &ROTATION_Z};
    bool nonzero = false;
    for (const auto* p_node : mBeamNodes) {
        int fixed = 0;
        for (const auto* p_variable : variables) {
            const auto& r_dof = p_node->GetDof(*p_variable);
            fixed += r_dof.IsFixed() ? 1 : 0;
            KRATOS_ERROR_IF(r_dof.IsFree() && r_dof.GetSolutionStepValue() != 0.0)
                << "Only fixed rotational DOFs may carry a prescribed step increment.";
            nonzero = nonzero || r_dof.GetSolutionStepValue() != 0.0;
        }
        KRATOS_ERROR_IF(fixed != 0 && fixed != 3 &&
            (mPlanarRotationAxis < 0 || fixed != 1 ||
             !p_node->GetDof(*variables[mPlanarRotationAxis]).IsFixed()))
            << "Partial 3D rotational constraints need an orientation adapter; "
            << "declare planar_rotation_axis only for the verified planar prescription.";
    }
    CheckPlanarIncrements();
    PrepareWorkingUpdate();
    PublishWorkingUpdate(); // A zero prescribed increment also consumes the step's boundary lift.
    mBoundaryLiftCount = 1;
    mNonzeroBoundaryLiftCount = nonzero ? 1 : 0;
}

void TimoshenkoBeamRotationStateUtility::PrepareWorkingUpdate()
{
    KRATOS_ERROR_IF_NOT(mActive) << "No active beam transaction.";
    KRATOS_ERROR_IF(CommittedChange() != 0.0) << "Accepted rotation history changed during Newton.";
    mPrepared = false;
    mCandidates.clear();
    CheckPlanarIncrements();
    for (const auto* p_beam : mBeams) {
        KRATOS_ERROR_IF_NOT(p_beam->mStepInitialized) << "Beam solution step was not initialized.";
        std::vector<RotationState> candidates;
        candidates.reserve(p_beam->mWorking.size());
        for (std::size_t q = 0; q < p_beam->mWorking.size(); ++q) {
            Matrix field_map;
            double weight = 0.0;
            TimoshenkoBeamKinematics::Frame reference{};
            const auto fields = p_beam->ReadPoint(q, field_map, weight, reference);
            auto candidate = TimoshenkoBeamKinematics::trial_state(fields, p_beam->mWorking[q]);
            CheckState(candidate);
            candidates.push_back(candidate);
        }
        mCandidates.push_back(std::move(candidates));
    }
}

void TimoshenkoBeamRotationStateUtility::PublishWorkingUpdate()
{
    KRATOS_ERROR_IF(mCandidates.size() != mBeams.size()) << "Incomplete working-state preparation.";
    // No allocations/checks: publish ALL points, then reset each shared node ONCE.
    for (std::size_t i = 0; i < mBeams.size(); ++i) mBeams[i]->mWorking.swap(mCandidates[i]);
    for (auto* p_node : mBeamNodes) p_node->FastGetSolutionStepValue(ROTATION).clear();
    ++mGeneration;
}

void TimoshenkoBeamRotationStateUtility::AcceptCorrection()
{
    KRATOS_ERROR_IF(mBoundaryLiftCount != 1) << "Apply the prescribed lift before Newton.";
    PrepareWorkingUpdate();
    PublishWorkingUpdate();
}

double TimoshenkoBeamRotationStateUtility::CommittedChange() const
{
    KRATOS_ERROR_IF_NOT(mActive) << "No controlled beam transaction.";
    double change = 0.0;
    for (std::size_t e = 0; e < mBeams.size(); ++e) {
        const auto& r_current = mBeams[e]->mCommitted;
        KRATOS_ERROR_IF(r_current.size() != mInitialCommitted[e].size()) << "Accepted history size changed.";
        for (std::size_t q = 0; q < r_current.size(); ++q) {
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) {
                    change = std::max(change, std::abs(r_current[q].Lambda[a][b] - mInitialCommitted[e][q].Lambda[a][b]));
                    change = std::max(change, std::abs(r_current[q].Derivative[a][b] - mInitialCommitted[e][q].Derivative[a][b]));
                }
            }
        }
    }
    return change;
}

std::vector<double> TimoshenkoBeamRotationStateUtility::CopyWorkingValues() const
{
    KRATOS_ERROR_IF_NOT(mActive) << "No controlled beam transaction.";
    std::vector<double> values;
    for (const auto* p_beam : mBeams)
        for (const auto& r_state : p_beam->mWorking)
            for (const auto* p_matrix : {&r_state.Lambda, &r_state.Derivative})
                for (const auto& r_row : *p_matrix)
                    for (double value : r_row) values.push_back(value);
    return values;
}

double TimoshenkoBeamRotationStateUtility::WorkingChange(const std::vector<double>& rReference) const
{
    const auto values = CopyWorkingValues();
    KRATOS_ERROR_IF(values.size() != rReference.size()) << "Working history size changed during a probe.";
    double change = 0.0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        KRATOS_ERROR_IF(!std::isfinite(values[i])) << "Nonfinite working history during a probe.";
        change = std::max(change, std::abs(values[i] - rReference[i]));
    }
    return change;
}

bool TimoshenkoBeamRotationStateUtility::IsTrialAdmissible() const
{
    KRATOS_ERROR_IF_NOT(mActive) << "No controlled beam transaction.";
    for (const auto* p_node : mBeamNodes) {
        const auto& r_rotation = p_node->FastGetSolutionStepValue(ROTATION);
        const auto& r_displacement = p_node->FastGetSolutionStepValue(DISPLACEMENT);
        for (std::size_t a = 0; a < 3; ++a)
            if (!std::isfinite(r_rotation[a]) || !std::isfinite(r_displacement[a])) return false;
        if (norm_2(r_rotation) >= Globals::Pi) return false;
    }
    return true;
}

std::vector<double> TimoshenkoBeamRotationStateUtility::CapturePhysicalState() const
{
    std::vector<double> result;
    for (const auto* p_beam : mBeams) {
        const auto stiffness = p_beam->SectionStiffness();
        for (std::size_t q = 0; q < p_beam->mWorking.size(); ++q) {
            const auto& r_state = p_beam->mWorking[q];
            CheckState(r_state);
            Matrix field_map;
            double weight = 0.0;
            TimoshenkoBeamKinematics::Frame reference{};
            const auto fields = p_beam->ReadPoint(q, field_map, weight, reference);
            const auto physical = TimoshenkoBeamKinematics::multiply(r_state.Lambda, reference);
            const auto strains = TimoshenkoBeamKinematics::evaluate_strains(fields, reference, r_state);
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) {
                    result.push_back(r_state.Lambda[a][b]);
                    result.push_back(r_state.Derivative[a][b]);
                    result.push_back(physical[a][b]);
                }
            }
            double energy = 0.0;
            for (std::size_t a = 0; a < 6; ++a) {
                result.push_back(strains[a].Value);
                energy += 0.5 * stiffness[a] * strains[a].Value * strains[a].Value;
            }
            result.push_back(energy);
        }
    }
    return result;
}

void TimoshenkoBeamRotationStateUtility::PrepareCommit()
{
    CheckZeroIncrements();
    KRATOS_ERROR_IF(CommittedChange() != 0.0) << "Accepted history changed before finalization.";
    mPrepared = false;
    mPreparedDofs.clear();
    mPreparedCoordinates.clear();
    for (const auto& r_snapshot : mDofs) {
        auto* p_dof = r_snapshot.pDof;
        mPreparedDofs.push_back({p_dof, p_dof->GetSolutionStepValue(),
            p_dof->HasReaction() ? p_dof->GetSolutionStepReactionValue() : 0.0, p_dof->IsFixed()});
    }
    for (const auto& r_snapshot : mNodes) mPreparedCoordinates.push_back(r_snapshot.pNode->Coordinates());
    mPreparedPhysical = CapturePhysicalState();
    mPrepared = true;
}

void TimoshenkoBeamRotationStateUtility::VerifyPrepared() const
{
    CheckZeroIncrements();
    KRATOS_ERROR_IF_NOT(mPrepared) << "Prepare the converged working state before finalization.";
    KRATOS_ERROR_IF(CommittedChange() != 0.0) << "Accepted history changed during finalization.";
    for (const auto& r_snapshot : mPreparedDofs) {
        KRATOS_ERROR_IF(r_snapshot.pDof->GetSolutionStepValue() != r_snapshot.Value ||
            r_snapshot.pDof->IsFixed() != r_snapshot.Fixed ||
            (r_snapshot.pDof->HasReaction() && r_snapshot.pDof->GetSolutionStepReactionValue() != r_snapshot.Reaction))
            << "FinalizeSolutionStep changed a DOF, reaction or fixity.";
    }
    for (std::size_t i = 0; i < mNodes.size(); ++i) {
        KRATOS_ERROR_IF(norm_2(mNodes[i].pNode->Coordinates() - mPreparedCoordinates[i]) != 0.0)
            << "FinalizeSolutionStep changed nodal coordinates.";
    }
    const auto physical = CapturePhysicalState();
    KRATOS_ERROR_IF(physical.size() != mPreparedPhysical.size()) << "Physical state size changed.";
    for (std::size_t i = 0; i < physical.size(); ++i) {
        KRATOS_ERROR_IF(!std::isfinite(physical[i]) ||
            std::abs(physical[i] - mPreparedPhysical[i]) > 1e-12 * (1.0 + std::abs(mPreparedPhysical[i])))
            << "FinalizeSolutionStep changed orientation, rotation derivative, strain or energy.";
    }
}

void TimoshenkoBeamRotationStateUtility::Commit()
{
    VerifyPrepared();
    for (const auto* p_beam : mBeams) {
        KRATOS_ERROR_IF_NOT(p_beam->mStepFinalized) << "Finalize a successful beam step before committing.";
    }
    // The working rotations already include the final correction. Swapping the
    // histories commits them without another rotation update or allocation.
    for (auto* p_beam : mBeams) {
        p_beam->mCommitted.swap(p_beam->mWorking);
        p_beam->mWorking.clear();
        p_beam->mStepActive = p_beam->mStepInitialized = p_beam->mStepFinalized = false;
    }
    mActive = mPrepared = false;
    mCandidates.clear();
    mInitialCommitted.clear();
}

void TimoshenkoBeamRotationStateUtility::Rollback()
{
    if (!mActive) return;
    for (auto& r_snapshot : mDofs) {
        r_snapshot.pDof->GetSolutionStepValue() = r_snapshot.Value;
        if (r_snapshot.pDof->HasReaction()) r_snapshot.pDof->GetSolutionStepReactionValue() = r_snapshot.Reaction;
        if (r_snapshot.Fixed) r_snapshot.pDof->FixDof();
        else r_snapshot.pDof->FreeDof();
    }
    for (auto& r_snapshot : mNodes) r_snapshot.pNode->Coordinates() = r_snapshot.Coordinates;
    for (auto* p_beam : mBeams) {
        p_beam->mWorking.clear();
        p_beam->mStepActive = p_beam->mStepInitialized = p_beam->mStepFinalized = false;
    }
    auto& r_info = mrModelPart.GetProcessInfo();
    if (mHadIteration) r_info[NL_ITERATION_NUMBER] = mSavedIteration;
    else r_info.Erase(NL_ITERATION_NUMBER);
    if (mHadRatio) r_info[CONVERGENCE_RATIO] = mSavedRatio;
    else r_info.Erase(CONVERGENCE_RATIO);
    if (mHadResidual) r_info[RESIDUAL_NORM] = mSavedResidual;
    else r_info.Erase(RESIDUAL_NORM);
    mActive = mPrepared = false;
    mCandidates.clear();
    mInitialCommitted.clear();
}

Matrix TimoshenkoBeamRotationStateUtility::StateMatrix(const RotationState& rState)
{
    Matrix result(6, 3);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            result(i, j) = rState.Lambda[i][j];
            result(i + 3, j) = rState.Derivative[i][j];
        }
    }
    return result;
}

Matrix TimoshenkoBeamRotationStateUtility::GetCommittedState(const Element& rElement, std::size_t Point)
{
    const auto* p_beam = dynamic_cast<const Beam*>(&rElement);
    KRATOS_ERROR_IF(p_beam == nullptr) << "Expected IsogeometricTimoshenkoBeamElement.";
    KRATOS_ERROR_IF(Point >= rElement.GetGeometry().IntegrationPointsNumber()) << "Invalid integration point.";
    return StateMatrix(p_beam->CommittedState(Point)); // Copy; never expose mutable history.
}

Matrix TimoshenkoBeamRotationStateUtility::GetWorkingState(const Element& rElement, std::size_t Point)
{
    const auto* p_beam = dynamic_cast<const Beam*>(&rElement);
    KRATOS_ERROR_IF(p_beam == nullptr || !p_beam->mStepActive) << "Expected an active controlled beam.";
    return StateMatrix(p_beam->mWorking.at(Point));
}
} // namespace Kratos
