#pragma once

#include "solving_strategies/strategies/residualbased_newton_raphson_strategy.h"
#include "solving_strategies/convergencecriterias/residual_criteria.h"
#include "custom_strategies/custom_schemes/timoshenko_beam_incremental_rotation_scheme.hpp"

namespace Kratos
{
/** Newton strategy with an optional Armijo line search in a fixed rotation chart.
 * Each accepted correction updates the working rotations and resets their increments
 * before the residual is assembled. The step controller commits the rotation history
 * after finalization.
 */
template<class TSparseSpace, class TDenseSpace, class TLinearSolver>
class TimoshenkoBeamNewtonRaphsonStrategy
    : public ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(TimoshenkoBeamNewtonRaphsonStrategy);
    using BaseType = ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;
    using RotationScheme = TimoshenkoBeamIncrementalRotationScheme<TSparseSpace, TDenseSpace>;
    using ResidualCriterion = ResidualCriteria<TSparseSpace, TDenseSpace>;
    using typename BaseType::TSystemVectorType;

    TimoshenkoBeamNewtonRaphsonStrategy(ModelPart& rModelPart,
        typename TLinearSolver::Pointer pLinearSolver, Parameters Settings)
        : TimoshenkoBeamNewtonRaphsonStrategy(rModelPart, pLinearSolver, Validated(Settings), ValidatedTag{})
    {
    }

    ~TimoshenkoBeamNewtonRaphsonStrategy() override { mpState->Rollback(); }

    double Solve() override
    {
        KRATOS_ERROR << "Use TimoshenkoBeamStepController.solve_step(); unchecked strategy.Solve() is disabled.";
        return 0.0;
    }

    virtual void BeginStep()
    {
        KRATOS_ERROR_IF(mPhase != Phase::Idle) << "A controlled solution step is already active.";
        CheckSolverConfiguration();
        mpState->Begin(mPlanarRotationAxis);
        mPhase = Phase::Begun;
        mCriterionInitializations = 0;
        mInitialResidualNorm = 0.0;
        mLastIteration = 0;
        mLastAcceptedAlpha = 1.0;
        mTrace.clear();
        mProbeTrace.clear();
        InvalidateResidual();
    }

    /** Defer convergence criterion initialization until after the boundary lift,
     * displacement prediction and optional mesh update. */
    void InitializeSolutionStep() override
    {
        RequirePhase(Phase::Begun);
        try {
            this->Initialize();
            CheckSolverConfiguration();
            auto p_builder = this->GetBuilderAndSolver();
            auto p_scheme = this->GetScheme();
            auto& r_part = this->GetModelPart();
            if (!p_builder->GetDofSetIsInitializedFlag() || this->mReformDofSetAtEachStep) {
                p_builder->SetUpDofSet(p_scheme, r_part);
                p_builder->SetUpSystem(r_part);
                p_builder->ResizeAndInitializeVectors(p_scheme, this->mpA, this->mpDx, this->mpb, r_part);
            }
            p_builder->InitializeSolutionStep(r_part, *this->mpA, *this->mpDx, *this->mpb);
            p_scheme->InitializeSolutionStep(r_part, *this->mpA, *this->mpDx, *this->mpb);
            mpState->ApplyBoundaryLift();
            mPhase = Phase::Initialized;
        } catch (...) {
            RollbackStep();
            throw;
        }
    }

    void Predict() override
    {
        RequirePhase(Phase::Initialized);
        try {
            BaseType::Predict(); // Ordinary displacement prediction/constraints and optional MoveMesh.
            mpState->CheckZeroIncrements();
            mPhase = Phase::Predicted;
        } catch (...) {
            RollbackStep();
            throw;
        }
    }

    bool SolveSolutionStep() override
    {
        RequirePhase(Phase::Predicted);
        try {
            CheckSolverConfiguration();
            mPhase = Phase::Solving;
            auto& r_part = this->GetModelPart();
            auto& r_info = r_part.GetProcessInfo();
            auto p_builder = this->GetBuilderAndSolver();
            auto p_scheme = this->GetScheme();
            auto& r_dofs = p_builder->GetDofSet();
            auto& r_a = *this->mpA;
            auto& r_dx = *this->mpDx;
            auto& r_b = *this->mpb;
            r_info[NL_ITERATION_NUMBER] = 0;
            TSparseSpace::SetToZero(r_dx);
            RebuildResidual();
            mInitialResidualNorm = FreeResidualNorm(r_b);
            KRATOS_ERROR_IF(mCriterionInitializations != 0) << "Residual reference already initialized.";
            this->mpConvergenceCriteria->InitializeSolutionStep(r_part, r_dofs, r_a, r_dx, r_b);
            ++mCriterionInitializations;
            if (CheckEquilibrium(0, 0)) {
                mPhase = Phase::Converged;
                return true;
            }

            for (unsigned int iteration = 1; iteration <= this->mMaxIterationNumber; ++iteration) {
                mLastIteration = iteration;
                r_info[NL_ITERATION_NUMBER] = iteration;
                mpState->CheckZeroIncrements();
                p_scheme->InitializeNonLinIteration(r_part, r_a, r_dx, r_b);
                this->mpConvergenceCriteria->InitializeNonLinearIteration(r_part, r_dofs, r_a, r_dx, r_b);
                this->mpConvergenceCriteria->PreCriteria(r_part, r_dofs, r_a, r_dx, r_b);
                // Assemble the tangent in the current rotation chart.
                TSparseSpace::SetToZero(r_a);
                TSparseSpace::SetToZero(r_dx);
                TSparseSpace::SetToZero(r_b);
                p_builder->BuildAndSolve(p_scheme, r_part, r_a, r_dx, r_b);
                for (std::size_t i = 0; i < r_dx.size(); ++i) {
                    KRATOS_ERROR_IF(!std::isfinite(r_dx[i])) << "Nonfinite Newton correction.";
                }
                if (mUseLineSearch) {
                    if (!SelectLineSearchCorrection(iteration)) {
                        RollbackStep();
                        return false;
                    }
                } else {
                    BaseType::UpdateDatabase(r_a, r_dx, r_b, this->MoveMeshFlag());
                    mLastAcceptedAlpha = 1.0;
                }
                mpState->AcceptCorrection(); // Update working rotations and reset nodal increments.
                this->mStiffnessMatrixIsBuilt = false;
                InvalidateResidual();
                p_scheme->FinalizeNonLinIteration(r_part, r_a, r_dx, r_b);
                this->mpConvergenceCriteria->FinalizeNonLinearIteration(r_part, r_dofs, r_a, r_dx, r_b);
                RebuildResidual(); // Check equilibrium in the updated chart after the callbacks.
                if (CheckEquilibrium(iteration, 1)) {
                    mPhase = Phase::Converged;
                    return true;
                }
            }
            RollbackStep();
            return false;
        } catch (...) {
            RollbackStep();
            throw;
        }
    }

    void FinalizeSolutionStep() override
    {
        RequirePhase(Phase::Converged);
        try {
            auto& r_part = this->GetModelPart();
            auto p_builder = this->GetBuilderAndSolver();
            auto p_scheme = this->GetScheme();
            auto& r_dofs = p_builder->GetDofSet();
            auto& r_a = *this->mpA;
            auto& r_dx = *this->mpDx;
            auto& r_b = *this->mpb;
            mpState->CheckZeroIncrements();
            if (this->mCalculateReactionsFlag) {
                // Reaction assembly must not overwrite the converged free RHS.
                TSystemVectorType reaction_rhs(r_b);
                TSparseSpace::SetToZero(reaction_rhs);
                p_builder->CalculateReactions(p_scheme, r_part, r_a, r_dx, reaction_rhs);
                for (const auto& r_dof : r_dofs) {
                    KRATOS_ERROR_IF(r_dof.HasReaction() && !std::isfinite(r_dof.GetSolutionStepReactionValue()))
                        << "Nonfinite converged reaction.";
                }
            }
            mpState->PrepareCommit(); // Capture the converged state after computing reactions.
            p_scheme->FinalizeSolutionStep(r_part, r_a, r_dx, r_b);
            p_builder->FinalizeSolutionStep(r_part, r_a, r_dx, r_b);
            this->mpConvergenceCriteria->FinalizeSolutionStep(r_part, r_dofs, r_a, r_dx, r_b);
            InvalidateResidual();
            RebuildResidual();
            KRATOS_ERROR_IF_NOT(CheckEquilibrium(mLastIteration, 2))
                << "Post-finalization zero-chart residual failed the original convergence criterion.";
            mpState->VerifyPrepared();
            mPhase = Phase::Finalized;
        } catch (...) {
            RollbackStep();
            throw;
        }
    }

    virtual void CommitSolutionStep()
    {
        RequirePhase(Phase::Finalized);
        try {
            // Revalidate across the Python finalization/commit boundary, without changing the chart.
            RebuildResidual();
            KRATOS_ERROR_IF_NOT(CheckEquilibrium(mLastIteration, 3))
                << "Prepared step is no longer in equilibrium.";
            mpState->VerifyPrepared();
            this->GetScheme()->Clean();
            if (this->mReformDofSetAtEachStep) BaseType::Clear();
            mpState->Commit(); // Promote the prepared rotations without applying another increment.
            mPhase = Phase::Idle;
            mHasAcceptedStep = true;
            mHasAcceptedReactions = this->mCalculateReactionsFlag;
        } catch (...) {
            RollbackStep();
            throw;
        }
    }

    virtual void RollbackStep()
    {
        mpState->Rollback();
        mPhase = Phase::Idle;
        this->mStiffnessMatrixIsBuilt = false;
        InvalidateResidual();
    }

    double GetInitialResidualNorm() const { return mInitialResidualNorm; }
    std::size_t GetCriterionInitializationCount() const { return mCriterionInitializations; }
    std::size_t GetBoundaryLiftCount() const { return mpState->BoundaryLiftCount(); }
    std::size_t GetNonzeroBoundaryLiftCount() const { return mpState->NonzeroBoundaryLiftCount(); }
    bool IsStepActive() const { return mpState->IsActive(); }
    bool HasAcceptedStep() const { return mHasAcceptedStep; }
    bool HasAcceptedReactions() const { return mHasAcceptedReactions; }
    Vector GetConvergedResidual() const { return mCheckedResidual; }
    Matrix GetIterationHistory() const
    {
        Matrix result(mTrace.size(), 13);
        for (std::size_t i = 0; i < mTrace.size(); ++i)
            for (std::size_t j = 0; j < 13; ++j) result(i, j) = mTrace[i][j];
        return result;
    }
    Matrix GetLineSearchHistory() const
    {
        Matrix result(mProbeTrace.size(), 13);
        for (std::size_t i = 0; i < mProbeTrace.size(); ++i)
            for (std::size_t j = 0; j < 13; ++j) result(i, j) = mProbeTrace[i][j];
        return result;
    }

protected:
    struct ValidatedTag {};
    enum class Phase { Idle, Begun, Initialized, Predicted, Solving, Converged, Finalized };
    TimoshenkoBeamRotationStateUtility::Pointer mpState;
    Phase mPhase = Phase::Idle;
    int mPlanarRotationAxis = -1;
    double mAbsoluteTolerance = 0.0;
    double mInitialResidualNorm = 0.0;
    std::size_t mCriterionInitializations = 0;
    std::size_t mResidualGeneration = std::numeric_limits<std::size_t>::max();
    unsigned int mLastIteration = 0;
    bool mHasAcceptedStep = false;
    bool mHasAcceptedReactions = false;
    Vector mCheckedResidual;
    std::vector<std::array<double, 13>> mTrace;
    std::vector<std::array<double, 13>> mProbeTrace;
    bool mUseLineSearch = false;
    unsigned int mMaximumProbes = 30;
    double mArmijoConstant = 1e-4;
    double mReductionFactor = 0.5;
    double mMinimumAlpha = 1e-8;
    double mLastAcceptedAlpha = 1.0;

    TimoshenkoBeamNewtonRaphsonStrategy(ModelPart& rModelPart,
        typename TLinearSolver::Pointer pLinearSolver, Parameters Settings, ValidatedTag)
        : BaseType(rModelPart, Kratos::make_shared<RotationScheme>(), pLinearSolver,
            Kratos::make_shared<ResidualCriterion>(Settings["relative_tolerance"].GetDouble(),
                Settings["absolute_tolerance"].GetDouble()),
            Settings["max_iteration"].GetInt(), Settings["compute_reactions"].GetBool(),
            Settings["reform_dofs_at_each_step"].GetBool(), Settings["move_mesh"].GetBool()),
          mpState(Kratos::make_shared<TimoshenkoBeamRotationStateUtility>(rModelPart)),
          mPlanarRotationAxis(Settings["planar_rotation_axis"].GetInt()),
          mAbsoluteTolerance(Settings["absolute_tolerance"].GetDouble())
    {
        dynamic_cast<RotationScheme&>(*this->GetScheme()).BindRotationState(mpState);
        this->SetRebuildLevel(2);
        this->SetEchoLevel(Settings["echo_level"].GetInt());
        this->mpConvergenceCriteria->SetEchoLevel(Settings["echo_level"].GetInt());
        const auto line_search = Settings["line_search"];
        mUseLineSearch = line_search["enabled"].GetBool();
        mMaximumProbes = line_search["max_probes"].GetInt();
        mArmijoConstant = line_search["armijo_constant"].GetDouble();
        mReductionFactor = line_search["reduction_factor"].GetDouble();
        mMinimumAlpha = line_search["min_alpha"].GetDouble();
    }

    static Parameters Validated(Parameters Settings)
    {
        Settings = Settings.Clone();
        Parameters defaults(R"({
            "relative_tolerance": 1e-8, "absolute_tolerance": 1e-6,
            "max_iteration": 50, "compute_reactions": true,
            "reform_dofs_at_each_step": false, "move_mesh": false, "echo_level": 0,
            "planar_rotation_axis": -1, "rebuild_level": 2,
            "use_old_stiffness_in_first_iteration": false,
            "keep_system_constant_during_iterations": false,
            "line_search": {"enabled": false, "max_probes": 30,
                "armijo_constant": 1e-4, "reduction_factor": 0.5, "min_alpha": 1e-8}
        })");
        Settings.RecursivelyValidateAndAssignDefaults(defaults);
        KRATOS_ERROR_IF(Settings["max_iteration"].GetInt() < 1) << "max_iteration must be positive.";
        for (const char* p_name : {"relative_tolerance", "absolute_tolerance"}) {
            const double value = Settings[p_name].GetDouble();
            KRATOS_ERROR_IF(!std::isfinite(value) || value <= 0.0) << p_name << " must be finite and positive.";
        }
        KRATOS_ERROR_IF(Settings["rebuild_level"].GetInt() != 2 ||
            Settings["use_old_stiffness_in_first_iteration"].GetBool() ||
            Settings["keep_system_constant_during_iterations"].GetBool())
            << "Rotation re-centering requires a fresh tangent every Newton iteration; stiffness reuse is disabled.";
        const auto line_search = Settings["line_search"];
        KRATOS_ERROR_IF(line_search["max_probes"].GetInt() < 1) << "Line search needs a positive probe budget.";
        for (const char* p_name : {"armijo_constant", "reduction_factor", "min_alpha"}) {
            const double value = line_search[p_name].GetDouble();
            KRATOS_ERROR_IF(!std::isfinite(value) || value <= 0.0 || value >= 1.0)
                << "Line-search " << p_name << " must be strictly between zero and one.";
        }
        KRATOS_ERROR_IF(line_search["armijo_constant"].GetDouble() >= 0.5)
            << "armijo_constant must be below 0.5 for the squared-residual bound.";
        return Settings;
    }

    bool SelectLineSearchCorrection(unsigned int Iteration)
    {
        auto& r_part = this->GetModelPart();
        auto& r_a = *this->mpA;
        auto& r_dx = *this->mpDx;
        auto& r_b = *this->mpb;
        const TSystemVectorType direction(r_dx);
        const double base_norm = FreeResidualNorm(r_b);
        TSystemVectorType product(r_b);
        TSparseSpace::Mult(r_a, direction, product);
        double defect_squared = 0.0;
        for (const auto& r_dof : this->GetBuilderAndSolver()->GetDofSet()) {
            if (r_dof.IsFree()) {
                const auto i = r_dof.EquationId();
                defect_squared += std::pow(product[i] - r_b[i], 2);
            }
        }
        const double linear_defect = std::sqrt(defect_squared) / base_norm;
        KRATOS_ERROR_IF(!std::isfinite(linear_defect) || linear_defect > 1e-6)
            << "Line search requires an accurate Newton direction (K Dx = b).";
        const auto working = mpState->CopyWorkingValues();
        const auto generation = mpState->Generation();
        std::vector<std::pair<Dof<double>*, double>> dofs;
        for (auto& r_dof : this->GetBuilderAndSolver()->GetDofSet())
            dofs.emplace_back(&r_dof, r_dof.GetSolutionStepValue());
        std::vector<std::pair<Node*, array_1d<double, 3>>> nodes;
        for (auto& r_node : r_part.Nodes()) nodes.emplace_back(&r_node, r_node.Coordinates());
        const auto restore = [&]() {
            for (auto& r_pair : dofs) r_pair.first->GetSolutionStepValue() = r_pair.second;
            for (auto& r_pair : nodes) r_pair.first->Coordinates() = r_pair.second;
        };
        double alpha = 1.0;
        for (unsigned int probe = 0; probe < mMaximumProbes && alpha >= mMinimumAlpha; ++probe) {
            restore(); // Evaluate every trial from the same nodal state.
            double base_error = 0.0;
            for (const auto& r_pair : dofs)
                base_error = std::max(base_error, std::abs(r_pair.first->GetSolutionStepValue() - r_pair.second));
            for (const auto& r_pair : nodes)
                base_error = std::max(base_error, norm_2(r_pair.first->Coordinates() - r_pair.second));
            mpState->CheckZeroIncrements();
            for (std::size_t i = 0; i < r_dx.size(); ++i) r_dx[i] = alpha * direction[i];
            BaseType::UpdateDatabase(r_a, r_dx, r_b, this->MoveMeshFlag());
            bool admissible = mpState->IsTrialAdmissible();
            double trial_norm = -1.0; // Trace value for a trial with no finite admissible residual.
            if (admissible) {
                TSparseSpace::SetToZero(r_b);
                this->GetBuilderAndSolver()->BuildRHS(this->GetScheme(), r_part, r_b);
                for (const auto& r_dof : this->GetBuilderAndSolver()->GetDofSet())
                    if (r_dof.IsFree() && !std::isfinite(r_b[r_dof.EquationId()])) admissible = false;
                if (admissible) trial_norm = FreeResidualNorm(r_b);
            }
            const double bound_squared = (1.0 - 2.0 * mArmijoConstant * alpha) * base_norm * base_norm;
            const bool accepted = admissible && trial_norm * trial_norm <= bound_squared;
            const double committed_change = mpState->CommittedChange();
            const double working_change = mpState->WorkingChange(working);
            KRATOS_ERROR_IF(committed_change != 0.0 || working_change != 0.0 ||
                mpState->Generation() != generation || base_error != 0.0)
                << "Line-search probe mutated its immutable history/base.";
            mProbeTrace.push_back({static_cast<double>(Iteration), static_cast<double>(probe), alpha,
                base_norm, trial_norm, bound_squared, accepted ? 1.0 : 0.0,
                static_cast<double>(generation), committed_change, working_change, base_error,
                admissible ? 1.0 : 0.0, linear_defect});
            if (accepted) {
                mLastAcceptedAlpha = alpha;
                return true; // Keep the trial state and scaled correction that passed the Armijo test.
            }
            alpha *= mReductionFactor;
        }
        restore();
        return false; // The caller rolls back the step when all trials fail.
    }

    void CheckSolverConfiguration()
    {
        auto* p_scheme = dynamic_cast<RotationScheme*>(this->GetScheme().get());
        KRATOS_ERROR_IF(p_scheme == nullptr || !p_scheme->UsesRotationState(mpState))
            << "Use the Strategy-owned TimoshenkoBeamIncrementalRotationScheme.";
        KRATOS_ERROR_IF(this->GetRebuildLevel() != 2 || this->mUseOldStiffnessInFirstIteration ||
            this->GetKeepSystemConstantDuringIterations())
            << "Rotation re-centering requires a fresh tangent every Newton iteration; stiffness reuse is disabled.";
    }

    void RequirePhase(Phase Expected) const
    {
        KRATOS_ERROR_IF(mPhase != Expected || !mpState->IsActive())
            << "Invalid beam lifecycle: use TimoshenkoBeamStepController.solve_step().";
    }

    void InvalidateResidual() { mResidualGeneration = std::numeric_limits<std::size_t>::max(); }

    void RebuildResidual()
    {
        mpState->CheckZeroIncrements();
        TSparseSpace::SetToZero(*this->mpb);
        this->GetBuilderAndSolver()->BuildRHS(this->GetScheme(), this->GetModelPart(), *this->mpb);
        mResidualGeneration = mpState->Generation();
    }

    double FreeResidualNorm(const TSystemVectorType& rb)
    {
        double sum = 0.0;
        for (const auto& r_dof : this->GetBuilderAndSolver()->GetDofSet()) {
            if (r_dof.IsFree()) {
                const double value = rb[r_dof.EquationId()];
                KRATOS_ERROR_IF(!std::isfinite(value)) << "Nonfinite free residual.";
                sum += value * value;
            }
        }
        return std::sqrt(sum);
    }

    virtual bool CheckEquilibrium(unsigned int Iteration, int Stage)
    {
        mpState->CheckZeroIncrements();
        KRATOS_ERROR_IF(mResidualGeneration != mpState->Generation())
            << "Cannot test convergence using a residual from an old rotation chart.";
        auto& r_part = this->GetModelPart();
        auto& r_info = r_part.GetProcessInfo();
        auto& r_dofs = this->GetBuilderAndSolver()->GetDofSet();
        const auto& r_b = *this->mpb;
        std::size_t free_count = 0;
        double force_squared = 0.0;
        double moment_squared = 0.0;
        for (const auto& r_dof : r_dofs) {
            if (!r_dof.IsFree()) continue;
            ++free_count;
            const auto& r_variable = r_dof.GetVariable();
            const double value = r_b[r_dof.EquationId()];
            if (r_variable == ROTATION_X || r_variable == ROTATION_Y || r_variable == ROTATION_Z)
                moment_squared += value * value;
            else force_squared += value * value;
        }
        const double residual_norm = FreeResidualNorm(r_b);
        bool converged = true;
        if (free_count != 0) {
            converged = this->mpConvergenceCriteria->PostCriteria(
                r_part, r_dofs, *this->mpA, *this->mpDx, r_b);
            // Do not turn a zero reference into unconditional later convergence.
            if (mInitialResidualNorm < std::numeric_limits<double>::epsilon())
                converged = converged && residual_norm / free_count < mAbsoluteTolerance;
        } else {
            r_info[CONVERGENCE_RATIO] = 0.0;
            r_info[RESIDUAL_NORM] = 0.0;
        }
        const double committed_change = mpState->CommittedChange();
        KRATOS_ERROR_IF(committed_change != 0.0) << "Accepted state mutated during the load step.";
        mTrace.push_back({static_cast<double>(Iteration), mLastAcceptedAlpha, mInitialResidualNorm,
            residual_norm, r_info[RESIDUAL_NORM], r_info[CONVERGENCE_RATIO],
            std::sqrt(force_squared), std::sqrt(moment_squared), static_cast<double>(mpState->Generation()),
            committed_change, static_cast<double>(mpState->BoundaryLiftCount()), converged ? 1.0 : 0.0,
            static_cast<double>(Stage)});
        if (converged) mCheckedResidual = r_b;
        return converged;
    }
};
} // namespace Kratos
