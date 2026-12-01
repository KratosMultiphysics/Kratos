#pragma once

#include <map>
#include <set>
#include <typeinfo>
#include "custom_conditions/load_condition.h"
#include "custom_conditions/timoshenko_beam_point_moment_condition.h"
#include "custom_strategies/custom_strategies/timoshenko_beam_newton_raphson_strategy.hpp"

namespace Kratos
{
/** Displacement/load pseudo-arclength with a fixed predictor-normal plane.
 * The path metric uses translations and load factor. Rotations enter the
 * equilibrium equations. Each correction updates the working rotations before
 * residual assembly. The strategy commits them after the step converges and finalizes.
 */
template<class TSparseSpace, class TDenseSpace, class TLinearSolver>
class TimoshenkoBeamArcLengthStrategy final
    : public TimoshenkoBeamNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(TimoshenkoBeamArcLengthStrategy);
    using BaseType = TimoshenkoBeamNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;
    using typename BaseType::TSystemVectorType;
    using TSystemMatrixType = typename TSparseSpace::MatrixType;
    using Phase = typename BaseType::Phase;

    TimoshenkoBeamArcLengthStrategy(ModelPart& rPart, typename TLinearSolver::Pointer pSolver,
        Parameters NewtonSettings, Parameters ArcSettings)
        : BaseType(rPart, pSolver, NewtonSettings), mSettings(Validate(ArcSettings))
    {
        KRATOS_ERROR_IF(this->mUseLineSearch) << "Arc length does not use the held Phase 2 line search.";
        KRATOS_ERROR_IF(rPart.IsDistributed()) << "Arc length currently supports serial/shared-memory models.";
        KRATOS_ERROR_IF(rPart.NumberOfMasterSlaveConstraints() != 0)
            << "Arc metric does not support master/slave constraints.";
        mLength = mSettings["length_scale"].GetDouble();
        mLoadWeight = mSettings["load_weight"].GetDouble();
        mRadius = mSettings["radius"].GetDouble();
        mAcceptedLambda = mSettings["initial_load_factor"].GetDouble();
        mLambda = mAcceptedLambda;
        mConstraintTolerance = mSettings["constraint_tolerance"].GetDouble();
        mCorrectionLimit = mSettings["maximum_correction_ratio"].GetDouble();
        std::set<std::size_t> ids;
        for (auto entry : mSettings["reference_loads"]) {
            const auto id = entry["condition_id"].GetInt();
            KRATOS_ERROR_IF(id < 1 || !rPart.HasCondition(id) || !ids.insert(id).second)
                << "Reference loads require unique existing condition IDs.";
            const auto name = entry["variable"].GetString();
            KRATOS_ERROR_IF(name != "POINT_LOAD" && name != "MOMENT")
                << "Only proportional dead POINT_LOAD and MOMENT patterns are supported.";
            const auto& r_condition = rPart.GetCondition(id);
            KRATOS_ERROR_IF((name == "MOMENT" && dynamic_cast<const TimoshenkoBeamPointMomentCondition*>(&r_condition) == nullptr) ||
                (name == "POINT_LOAD" && typeid(r_condition) != typeid(LoadCondition)))
                << "Reference variable does not match the supported dead-load condition type.";
            const auto& r_variable = KratosComponents<Variable<array_1d<double, 3>>>::Get(name);
            const auto values = entry["value"].GetVector();
            KRATOS_ERROR_IF(values.size() != 3) << "Reference load needs three components.";
            array_1d<double, 3> value;
            for (int j = 0; j < 3; ++j) {
                KRATOS_ERROR_IF(!std::isfinite(values[j])) << "Nonfinite reference load.";
                value[j] = values[j];
            }
            mLoads.push_back({rPart.pGetCondition(id), &r_variable, value});
        }
        KRATOS_ERROR_IF(mLoads.empty() || mLoads.size() != rPart.NumberOfConditions())
            << "Every condition must belong to the explicit proportional load pattern.";
        CheckLoads();
    }

    ~TimoshenkoBeamArcLengthStrategy() override
    {
        if (this->IsStepActive()) RollbackStep();
    }

    void SetRadius(double Radius)
    {
        RequireIdle();
        KRATOS_ERROR_IF(!std::isfinite(Radius) || Radius <= 0.0) << "Radius must be finite and positive.";
        mRadius = Radius;
        mEndpoint = false;
    }

    void SetTargetLoadFactor(double Target)
    {
        RequireIdle();
        KRATOS_ERROR_IF(!std::isfinite(Target)) << "Nonfinite endpoint load factor.";
        mTarget = Target;
        mEndpoint = true;
    }

    double GetLoadFactor() const { return mAcceptedLambda; }
    double GetTrialLoadFactor() const { return mLambda; }
    double GetRadius() const { return mRadius; }
    std::string GetFailureReason() const { return mFailureReason; }
    Matrix GetArcHistory() const
    {
        Matrix result(mArcTrace.size(), 5);
        for (std::size_t i = 0; i < mArcTrace.size(); ++i)
            for (int j = 0; j < 5; ++j) result(i,j) = mArcTrace[i][j];
        return result;
    }

    void BeginStep() override
    {
        RequireIdle();
        CheckLoads();
        mEntry.clear();
        for (auto& r_node : this->GetModelPart().Nodes()) {
            NodeData data;
            data.Displacement = r_node.FastGetSolutionStepValue(DISPLACEMENT);
            for (int j = 0; j < 6; ++j) data.Fixed[j] = r_node.IsFixed(DofVariable(j));
            mEntry.emplace(r_node.Id(), data);
        }
        mLambda = mAcceptedLambda;
        mFailureReason.clear();
        mArcTrace.clear();
        BaseType::BeginStep();
    }

    void InitializeSolutionStep() override
    {
        try {
            CheckSupports(); // Reject nonzero prescribed increments before boundary lifting.
            CheckLoads();
            BaseType::InitializeSolutionStep();
        } catch (...) { RollbackStep(); throw; }
    }

    bool SolveSolutionStep() override
    {
        this->RequirePhase(Phase::Predicted);
        try {
            this->CheckSolverConfiguration();
            CheckSupports();
            this->mPhase = Phase::Solving;
            auto& r_part = this->GetModelPart();
            auto p_scheme = this->GetScheme();
            auto& r_dofs = this->GetBuilderAndSolver()->GetDofSet();
            auto& r_a = *this->mpA;
            auto& r_dx = *this->mpDx;
            auto& r_b = *this->mpb;
            mTranslations = 0;
            for (const auto& r_dof : r_dofs)
                if (r_dof.IsFree() && IsTranslation(r_dof.GetVariable())) ++mTranslations;
            KRATOS_ERROR_IF(mTranslations == 0) << "Arc metric needs free translational DOFs.";
            BuildSystem();
            AssembleReference();
            TSystemVectorType previous(r_dx.size());
            noalias(previous) = ZeroVector(previous.size());
            for (const auto& r_dof : r_dofs) {
                if (r_dof.IsFree() && IsTranslation(r_dof.GetVariable()) && mPrevious.count(r_dof.Id()))
                    previous[r_dof.EquationId()] = mPrevious.at(r_dof.Id())[Component(r_dof.GetVariable())];
            }
            const double previous_norm = MetricNorm(previous, mPreviousLambda);
            TSystemVectorType row(previous);
            double row_lambda = mLoadWeight * mLoadWeight;
            if (previous_norm > 0.0) {
                row /= previous_norm;
                row_lambda *= mPreviousLambda / previous_norm;
            }
            WeightTranslationRow(row);
            TSystemVectorType zero(r_dx.size());
            noalias(zero) = ZeroVector(zero.size());
            double tangent_lambda = 0.0;
            SolveBordered(zero, row, row_lambda, 1.0, mTangent, tangent_lambda);
            const double tangent_norm = MetricNorm(mTangent, tangent_lambda);
            KRATOS_ERROR_IF(tangent_norm <= 0.0) << "Zero continuation tangent.";
            mTangent /= tangent_norm;
            mTangentLambda = tangent_lambda / tangent_norm;
            double step_scale = mRadius;
            if (mEndpoint) {
                KRATOS_ERROR_IF(std::abs(mTangentLambda) < 1e-12)
                    << "A load-controlled endpoint cannot be predicted at a turning point.";
                step_scale = (mTarget - mAcceptedLambda) / mTangentLambda;
            }
            mPredictor = step_scale * mTangent;
            mPredictorLambda = step_scale * mTangentLambda;
            mAttemptRadius = std::max(std::abs(step_scale), 1e-14);
            // Use the load change to set the reference residual for this step.
            SetLoads(mAcceptedLambda + mPredictorLambda);
            this->RebuildResidual();
            this->mInitialResidualNorm = this->FreeResidualNorm(r_b);
            KRATOS_ERROR_IF(this->mCriterionInitializations != 0) << "Residual reference already initialized.";
            this->mpConvergenceCriteria->InitializeSolutionStep(r_part, r_dofs, r_a, r_dx, r_b);
            ++this->mCriterionInitializations;
            SetLoads(mAcceptedLambda);
            r_dx = mPredictor;
            double delta_lambda = mPredictorLambda;
            for (unsigned int iteration = 1; iteration <= this->mMaxIterationNumber; ++iteration) {
                this->mLastIteration = iteration;
                r_part.GetProcessInfo()[NL_ITERATION_NUMBER] = iteration;
                this->mpState->CheckZeroIncrements();
                p_scheme->InitializeNonLinIteration(r_part, r_a, r_dx, r_b);
                this->mpConvergenceCriteria->InitializeNonLinearIteration(r_part, r_dofs, r_a, r_dx, r_b);
                this->mpConvergenceCriteria->PreCriteria(r_part, r_dofs, r_a, r_dx, r_b);
                this->UpdateDatabase(r_a, r_dx, r_b, this->MoveMeshFlag());
                SetLoads(mLambda + delta_lambda);
                if (!this->mpState->IsTrialAdmissible()) return Fail("rotation_increment");
                const double correction = PredictorDistance();
                if (correction > mCorrectionLimit) return Fail("predictor_neighborhood");
                this->mpState->AcceptCorrection();
                this->mStiffnessMatrixIsBuilt = false;
                this->InvalidateResidual();
                p_scheme->FinalizeNonLinIteration(r_part, r_a, r_dx, r_b);
                this->mpConvergenceCriteria->FinalizeNonLinearIteration(r_part, r_dofs, r_a, r_dx, r_b);
                this->RebuildResidual();
                if (CheckEquilibrium(iteration, 1)) {
                    this->mPhase = Phase::Converged;
                    return true;
                }
                BuildSystem();
                TSystemVectorType constraint_row(mTangent);
                WeightTranslationRow(constraint_row);
                double constraint_lambda = mLoadWeight * mLoadWeight * mTangentLambda;
                if (mEndpoint) {
                    noalias(constraint_row) = ZeroVector(constraint_row.size());
                    constraint_lambda = 1.0;
                }
                SolveBordered(r_b, constraint_row, constraint_lambda, -Constraint(), r_dx, delta_lambda);
            }
            return Fail("iteration_limit");
        } catch (...) { RollbackStep(); throw; }
    }

    void CommitSolutionStep() override
    {
        // Allocate candidate secant before the irreversible accepted-history swap.
        std::map<std::size_t, array_1d<double,3>> next;
        for (const auto& r_node : this->GetModelPart().Nodes())
            next.emplace(r_node.Id(), r_node.FastGetSolutionStepValue(DISPLACEMENT) - mEntry.at(r_node.Id()).Displacement);
        const double next_lambda = mLambda - mAcceptedLambda;
        BaseType::CommitSolutionStep();
        mPrevious.swap(next);
        mPreviousLambda = next_lambda;
        mAcceptedLambda = mLambda;
    }

    void RollbackStep() override
    {
        BaseType::RollbackStep();
        SetLoads(mAcceptedLambda);
    }

    Parameters GetContinuationState() const
    {
        RequireIdle();
        Parameters result(R"({"version":1,"load_factor":0.0,"previous_delta_lambda":0.0,"radius":0.0,"nodes":[]})");
        result["load_factor"].SetDouble(mAcceptedLambda);
        result["previous_delta_lambda"].SetDouble(mPreviousLambda);
        result["radius"].SetDouble(mRadius);
        result.AddValue("settings", mSettings.Clone());
        for (const auto& r_node : this->GetModelPart().Nodes()) {
            Parameters row(R"({"id":0,"displacement":[0.0,0.0,0.0],"previous":[0.0,0.0,0.0],"fixed":[]})");
            row["id"].SetInt(r_node.Id());
            for (int j=0; j<3; ++j) {
                row["displacement"][j].SetDouble(r_node.FastGetSolutionStepValue(DISPLACEMENT)[j]);
                row["previous"][j].SetDouble(mPrevious.count(r_node.Id()) ? mPrevious.at(r_node.Id())[j] : 0.0);
            }
            for (int j=0; j<6; ++j) row["fixed"].Append(r_node.IsFixed(DofVariable(j)));
            result["nodes"].Append(row);
        }
        return result;
    }

    void SetContinuationState(Parameters State)
    {
        RequireIdle();
        KRATOS_ERROR_IF(State["version"].GetInt() != 1 ||
            State["nodes"].size() != this->GetModelPart().NumberOfNodes()) << "Invalid continuation checkpoint.";
        // initial_load_factor and radius may be restored, but all mechanics/metric settings must match.
        auto expected = mSettings.Clone();
        auto saved = State["settings"].Clone();
        for (const char* name : {"initial_load_factor", "radius"}) {
            expected.RemoveValue(name); saved.RemoveValue(name);
        }
        KRATOS_ERROR_IF(expected.WriteJsonString() != saved.WriteJsonString()) << "Checkpoint settings differ.";
        std::map<std::size_t, array_1d<double,3>> previous;
        for (auto row : State["nodes"]) {
            const auto id = row["id"].GetInt();
            KRATOS_ERROR_IF(!this->GetModelPart().HasNode(id) || previous.count(id)) << "Checkpoint node mismatch.";
            const auto& node = this->GetModelPart().GetNode(id);
            array_1d<double,3> delta;
            for (int j=0; j<3; ++j) {
                KRATOS_ERROR_IF(node.FastGetSolutionStepValue(DISPLACEMENT)[j] != row["displacement"][j].GetDouble())
                    << "Continuation checkpoint is not paired with this Model.";
                delta[j] = row["previous"][j].GetDouble();
                KRATOS_ERROR_IF(!std::isfinite(delta[j])) << "Nonfinite checkpoint secant.";
            }
            for (int j=0; j<6; ++j)
                KRATOS_ERROR_IF(node.IsFixed(DofVariable(j)) != row["fixed"][j].GetBool()) << "Checkpoint support mismatch.";
            previous.emplace(id, delta);
        }
        const double lambda = State["load_factor"].GetDouble();
        const double delta = State["previous_delta_lambda"].GetDouble();
        const double radius = State["radius"].GetDouble();
        KRATOS_ERROR_IF(!std::isfinite(lambda) || !std::isfinite(delta) || !std::isfinite(radius) || radius<=0.0)
            << "Invalid checkpoint continuation values.";
        for (const auto& load : mLoads)
            KRATOS_ERROR_IF(norm_2(load.pCondition->GetValue(*load.pVariable) - lambda*load.Reference) >
                1e-12 * (1.0 + norm_2(lambda*load.Reference))) << "Checkpoint loads differ from restored Model.";
        mPrevious.swap(previous);
        mAcceptedLambda = mLambda = lambda;
        mPreviousLambda = delta;
        mRadius = radius;
        mEndpoint = false;
    }

protected:
    bool CheckEquilibrium(unsigned int Iteration, int Stage) override
    {
        CheckSupports();
        CheckLoads();
        const bool mechanical = BaseType::CheckEquilibrium(Iteration, Stage);
        const double constraint = Constraint();
        const bool accepted = mechanical && std::abs(constraint) <= mConstraintTolerance;
        this->mTrace.back()[11] = accepted ? 1.0 : 0.0;
        mArcTrace.push_back({static_cast<double>(Iteration), mLambda, constraint,
            PredictorDistance(), static_cast<double>(Stage)});
        return accepted;
    }

private:
    struct Load { Condition::Pointer pCondition; const Variable<array_1d<double,3>>* pVariable; array_1d<double,3> Reference; };
    struct NodeData { array_1d<double,3> Displacement; std::array<bool,6> Fixed; };
    Parameters mSettings;
    std::vector<Load> mLoads;
    std::map<std::size_t,NodeData> mEntry;
    std::map<std::size_t,array_1d<double,3>> mPrevious;
    TSystemVectorType mReference, mTangent, mPredictor;
    double mLength=1.0, mLoadWeight=1.0, mRadius=0.01, mAttemptRadius=0.01;
    double mAcceptedLambda=0.0, mLambda=0.0, mPreviousLambda=0.0, mTangentLambda=0.0, mPredictorLambda=0.0;
    double mConstraintTolerance=1e-10, mCorrectionLimit=0.5, mTarget=0.0, mForceScale=1.0;
    std::size_t mTranslations=0;
    bool mEndpoint=false;
    std::string mFailureReason;
    std::vector<std::array<double,5>> mArcTrace;

    static Parameters Validate(Parameters Settings)
    {
        Settings = Settings.Clone();
        Parameters defaults(R"({"length_scale":1.0,"load_weight":1.0,"radius":0.01,
            "initial_load_factor":0.0,"constraint_tolerance":1e-10,"maximum_correction_ratio":0.5,
            "reference_loads":[]})");
        Settings.ValidateAndAssignDefaults(defaults);
        for (const char* name : {"length_scale","load_weight","radius","constraint_tolerance","maximum_correction_ratio"})
            KRATOS_ERROR_IF(!std::isfinite(Settings[name].GetDouble()) || Settings[name].GetDouble()<=0.0)
                << name << " must be finite and positive.";
        KRATOS_ERROR_IF(!std::isfinite(Settings["initial_load_factor"].GetDouble())) << "Nonfinite initial load factor.";
        return Settings;
    }
    void RequireIdle() const { KRATOS_ERROR_IF(this->IsStepActive()) << "Continuation settings/checkpoints require an accepted step boundary."; }
    static const Variable<double>& DofVariable(int I)
    {
        const Variable<double>* vars[] = {&DISPLACEMENT_X,&DISPLACEMENT_Y,&DISPLACEMENT_Z,&ROTATION_X,&ROTATION_Y,&ROTATION_Z};
        return *vars[I];
    }
    static bool IsTranslation(const VariableData& rVar)
    { return rVar==DISPLACEMENT_X || rVar==DISPLACEMENT_Y || rVar==DISPLACEMENT_Z; }
    static int Component(const VariableData& rVar)
    { return rVar==DISPLACEMENT_X ? 0 : (rVar==DISPLACEMENT_Y ? 1 : 2); }
    void CheckSupports() const
    {
        KRATOS_ERROR_IF(mEntry.size()!=this->GetModelPart().NumberOfNodes()) << "Topology changed during arc step.";
        for (const auto& node : this->GetModelPart().Nodes()) {
            const auto& entry=mEntry.at(node.Id());
            for (int j=0;j<6;++j) {
                KRATOS_ERROR_IF(node.IsFixed(DofVariable(j))!=entry.Fixed[j]) << "Arc steps cannot change supports.";
                if (entry.Fixed[j]) {
                    const double value=node.FastGetSolutionStepValue(DofVariable(j));
                    KRATOS_ERROR_IF((j<3 && value!=entry.Displacement[j]) || (j>=3 && value!=0.0))
                        << "Arc steps do not support moving supports or nonzero prescribed rotational increments.";
                }
            }
        }
    }
    void CheckLoads() const
    {
        KRATOS_ERROR_IF(this->GetModelPart().NumberOfConditions() != mLoads.size())
            << "Condition topology changed after continuation registration.";
        for (const auto& load : mLoads) {
            const auto& condition = *load.pCondition;
            KRATOS_ERROR_IF(!this->GetModelPart().HasCondition(condition.Id()) ||
                &this->GetModelPart().GetCondition(condition.Id()) != load.pCondition.get())
                << "Registered load condition was replaced.";
            for (const auto* variable : {&DEAD_LOAD, &LINE_LOAD, &SURFACE_LOAD})
                KRATOS_ERROR_IF(condition.Has(*variable) && norm_2(condition.GetValue(*variable)) != 0.0)
                    << "Arc length supports only its registered point-load pattern.";
            KRATOS_ERROR_IF((condition.Has(PRESSURE) && condition.GetValue(PRESSURE) != 0.0) ||
                (condition.Has(PRESSURE_FOLLOWER_LOAD) && condition.GetValue(PRESSURE_FOLLOWER_LOAD) != 0.0))
                << "Arc length does not support pressure/follower loads.";
            KRATOS_ERROR_IF(norm_2(condition.GetValue(*load.pVariable)-mLambda*load.Reference) >
                1e-12*(1.0+norm_2(mLambda*load.Reference))) << "External load changed outside the arc controller.";
        }
    }
    void SetLoads(double Lambda)
    {
        KRATOS_ERROR_IF(!std::isfinite(Lambda)) << "Nonfinite load factor.";
        for (auto& load : mLoads) load.pCondition->SetValue(*load.pVariable, array_1d<double,3>(Lambda*load.Reference));
        mLambda=Lambda;
    }
    bool Fail(const std::string& Reason) { mFailureReason=Reason; RollbackStep(); return false; }
    void BuildSystem()
    {
        this->mpState->CheckZeroIncrements();
        TSparseSpace::SetToZero(*this->mpA);
        TSparseSpace::SetToZero(*this->mpb);
        auto p_builder = this->GetBuilderAndSolver();
        p_builder->Build(this->GetScheme(),this->GetModelPart(),*this->mpA,*this->mpb);
        p_builder->ApplyConstraints(this->GetScheme(),this->GetModelPart(),*this->mpA,*this->mpb);
        p_builder->ApplyDirichletConditions(this->GetScheme(),this->GetModelPart(),*this->mpA,*this->mpDx,*this->mpb);
    }
    void AssembleReference()
    {
        mReference.resize(this->mpDx->size(),false);
        noalias(mReference)=ZeroVector(mReference.size());
        const double saved=mLambda;
        SetLoads(1.0);
        try {
            for (auto& load:mLoads) {
                Vector rhs; Condition::EquationIdVectorType ids;
                load.pCondition->CalculateRightHandSide(rhs,this->GetModelPart().GetProcessInfo());
                load.pCondition->EquationIdVector(ids,this->GetModelPart().GetProcessInfo());
                for (std::size_t j=0;j<ids.size();++j) if(ids[j]<mReference.size()) mReference[ids[j]]+=rhs[j];
            }
        } catch (...) { SetLoads(saved); throw; }
        SetLoads(saved);
        for (const auto& dof : this->GetBuilderAndSolver()->GetDofSet())
            if (dof.IsFixed() && dof.EquationId() < mReference.size()) mReference[dof.EquationId()] = 0.0;
        double squared=0.0;
        for(const auto& dof:this->GetBuilderAndSolver()->GetDofSet()) if(dof.IsFree()) {
            const double value=mReference[dof.EquationId()] / (IsTranslation(dof.GetVariable()) ? 1.0 : mLength);
            squared+=value*value;
        }
        mForceScale=std::sqrt(squared);
        KRATOS_ERROR_IF(mForceScale<=0.0) << "Reference pattern has no free load component.";
    }
    void WeightTranslationRow(TSystemVectorType& rRow)
    {
        for(const auto& dof:this->GetBuilderAndSolver()->GetDofSet()) if(dof.IsFree())
            rRow[dof.EquationId()] = IsTranslation(dof.GetVariable()) ?
                rRow[dof.EquationId()] / (mTranslations*mLength*mLength) : 0.0;
    }
    double MetricNorm(const TSystemVectorType& rU,double Lambda)
    {
        double result=mLoadWeight*mLoadWeight*Lambda*Lambda;
        for(const auto& dof:this->GetBuilderAndSolver()->GetDofSet())
            if(dof.IsFree() && IsTranslation(dof.GetVariable())) result+=
                rU[dof.EquationId()]*rU[dof.EquationId()] / (mTranslations*mLength*mLength);
        return std::sqrt(result);
    }
    TSystemVectorType StepDisplacement()
    {
        TSystemVectorType result(this->mpDx->size()); noalias(result)=ZeroVector(result.size());
        for(const auto& dof:this->GetBuilderAndSolver()->GetDofSet())
            if(dof.IsFree() && IsTranslation(dof.GetVariable())) result[dof.EquationId()]=
                dof.GetSolutionStepValue()-mEntry.at(dof.Id()).Displacement[Component(dof.GetVariable())];
        return result;
    }
    double Constraint()
    {
        if(mEndpoint) return mLambda-mTarget;
        const auto delta=StepDisplacement();
        double value=mLoadWeight*mLoadWeight*mTangentLambda*(mLambda-mAcceptedLambda)-mRadius;
        for(const auto& dof:this->GetBuilderAndSolver()->GetDofSet())
            if(dof.IsFree() && IsTranslation(dof.GetVariable())) value+=
                mTangent[dof.EquationId()]*delta[dof.EquationId()] / (mTranslations*mLength*mLength);
        return value;
    }
    double PredictorDistance()
    {
        TSystemVectorType delta=StepDisplacement()-mPredictor;
        return MetricNorm(delta,mLambda-mAcceptedLambda-mPredictorLambda)/mAttemptRadius;
    }
    void SolveBordered(const TSystemVectorType& rRhs,const TSystemVectorType& rRow,
        double RowLambda,double LastRhs,TSystemVectorType& rSolution,double& rDeltaLambda)
    {
        const std::size_t n=this->mpDx->size();
        TSystemMatrixType augmented(n+1,n+1);
        TSystemVectorType rhs(n+1),solution(n+1),columns(n);
        std::vector<double> rows(n,1.0/mForceScale);
        noalias(columns)=ScalarVector(n,1.0);
        for(const auto& dof:this->GetBuilderAndSolver()->GetDofSet()) if(dof.IsFree()) {
            const auto i=dof.EquationId();
            if(IsTranslation(dof.GetVariable())) columns[i]=mLength;
            else rows[i]/=mLength;
        }
        for(std::size_t i=0;i<n;++i) {
            rhs[i]=rows[i]*rRhs[i];
            for(std::size_t j=0;j<n;++j) {
                const double value=(*this->mpA)(i,j)*rows[i]*columns[j];
                if(value!=0.0) augmented(i,j)=value;
            }
            augmented(i,n)=-rows[i]*mReference[i];
            augmented(n,i)=rRow[i]*columns[i];
        }
        augmented(n,n)=RowLambda; rhs[n]=LastRhs;
        noalias(solution)=ZeroVector(n+1);
        const TSystemMatrixType original(augmented);
        this->GetBuilderAndSolver()->GetLinearSystemSolver()->Solve(augmented,solution,rhs);
        TSystemVectorType product(n+1); TSparseSpace::Mult(original,solution,product);
        const double defect=norm_2(product-rhs)/std::max(norm_2(rhs),1e-30);
        KRATOS_ERROR_IF(!std::isfinite(defect) || defect>1e-6) << "Bordered linear solve defect " << defect;
        rSolution.resize(n,false);
        for(std::size_t i=0;i<n;++i) {
            KRATOS_ERROR_IF(!std::isfinite(solution[i])) << "Nonfinite arc correction.";
            rSolution[i]=columns[i]*solution[i];
        }
        rDeltaLambda=solution[n];
    }
};
} // namespace Kratos
