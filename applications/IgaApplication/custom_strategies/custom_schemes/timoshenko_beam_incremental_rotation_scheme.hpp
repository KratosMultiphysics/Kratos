#pragma once

#include "solving_strategies/schemes/residualbased_incrementalupdate_static_scheme.h"
#include "custom_utilities/timoshenko_beam_rotation_state_utility.h"

namespace Kratos
{
/** Update trial degrees of freedom. The strategy commits the rotation history. */
template<class TSparseSpace, class TDenseSpace>
class TimoshenkoBeamIncrementalRotationScheme final
    : public ResidualBasedIncrementalUpdateStaticScheme<TSparseSpace, TDenseSpace>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(TimoshenkoBeamIncrementalRotationScheme);
    using BaseType = ResidualBasedIncrementalUpdateStaticScheme<TSparseSpace, TDenseSpace>;
    using typename BaseType::TSystemMatrixType;
    using typename BaseType::TSystemVectorType;
    using typename BaseType::DofsArrayType;

    void BindRotationState(TimoshenkoBeamRotationStateUtility::Pointer pState)
    {
        mpState = pState;
    }
    bool UsesRotationState(const TimoshenkoBeamRotationStateUtility::Pointer& pState) const
    {
        return mpState == pState;
    }
    void InitializeSolutionStep(ModelPart& rModelPart, TSystemMatrixType& rA,
        TSystemVectorType& rDx, TSystemVectorType& rb) override
    {
        RequireControlledStep();
        BaseType::InitializeSolutionStep(rModelPart, rA, rDx, rb);
    }
    void Update(ModelPart& rModelPart, DofsArrayType& rDofs, TSystemMatrixType& rA,
        TSystemVectorType& rDx, TSystemVectorType& rb) override
    {
        RequireControlledStep();
        KRATOS_ERROR_IF(mpState->BoundaryLiftCount() != 1) << "Apply prescribed boundary lift before updates.";
        BaseType::Update(rModelPart, rDofs, rA, rDx, rb);
    }

private:
    TimoshenkoBeamRotationStateUtility::Pointer mpState;
    void RequireControlledStep() const
    {
        KRATOS_ERROR_IF(!mpState || !mpState->IsActive())
            << "Use TimoshenkoBeamStepController with TimoshenkoBeamNewtonRaphsonStrategy.";
    }
};
} // namespace Kratos
