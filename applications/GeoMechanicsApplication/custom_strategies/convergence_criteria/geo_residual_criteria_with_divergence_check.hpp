// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#pragma once

#include "includes/define.h"
#include "includes/model_part.h"
#include "solving_strategies/convergencecriterias/residual_criteria.h"

#include <cmath>
#include <limits>

namespace Kratos
{

/**
 * @brief Residual criterion that also abandons a solution step early when the Newton iterations diverge.
 * @details Convergence is decided exactly as in ResidualCriteria. In addition, after every iteration that
 * has not converged, the step is abandoned (a std::runtime_error is thrown, which the c-phi reduction treats
 * as a non-converged trial and retries with a smaller increment) when
 *  - the absolute residual norm (RESIDUAL_NORM) is not finite or exceeds MaxAbsoluteNorm, or
 *  - the residual norm has not improved on its best value of this step for MaxIterationsWithoutImprovement
 *    consecutive iterations.
 * A value <= 0 disables each check. With both disabled the behaviour is that of ResidualCriteria.
 */
template <class TSparseSpace, class TDenseSpace>
class GeoResidualCriteriaWithDivergenceCheck : public ResidualCriteria<TSparseSpace, TDenseSpace>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(GeoResidualCriteriaWithDivergenceCheck);

    using BaseType          = ResidualCriteria<TSparseSpace, TDenseSpace>;
    using TDataType         = typename BaseType::TDataType;
    using DofsArrayType     = typename BaseType::DofsArrayType;
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    GeoResidualCriteriaWithDivergenceCheck(TDataType RatioTolerance,
                                           TDataType AbsoluteTolerance,
                                           TDataType MaxAbsoluteNorm,
                                           int       MaxIterationsWithoutImprovement)
        : BaseType(RatioTolerance, AbsoluteTolerance),
          mMaxAbsoluteNorm(MaxAbsoluteNorm),
          mMaxIterationsWithoutImprovement(MaxIterationsWithoutImprovement)
    {
    }

    void InitializeSolutionStep(ModelPart&               rModelPart,
                                DofsArrayType&           rDofSet,
                                const TSystemMatrixType& rA,
                                const TSystemVectorType& rDx,
                                const TSystemVectorType& rb) override
    {
        BaseType::InitializeSolutionStep(rModelPart, rDofSet, rA, rDx, rb);
        mBestNorm                    = std::numeric_limits<TDataType>::max();
        mIterationsWithoutImprovement = 0;
        mIteration                   = 0;
    }

    bool PostCriteria(ModelPart&               rModelPart,
                      DofsArrayType&           rDofSet,
                      const TSystemMatrixType& rA,
                      const TSystemVectorType& rDx,
                      const TSystemVectorType& rb) override
    {
        const auto is_converged = BaseType::PostCriteria(rModelPart, rDofSet, rA, rDx, rb);
        if (is_converged || TSparseSpace::Size(rb) == 0) return is_converged;

        ++mIteration;
        const TDataType absolute_norm = rModelPart.GetProcessInfo()[RESIDUAL_NORM];

        KRATOS_ERROR_IF(!std::isfinite(absolute_norm) || (mMaxAbsoluteNorm > 0.0 && absolute_norm > mMaxAbsoluteNorm))
            << "Divergence detected: absolute residual norm " << absolute_norm << " > " << mMaxAbsoluteNorm
            << " at iteration " << mIteration << std::endl;

        if (absolute_norm < mBestNorm) {
            mBestNorm                     = absolute_norm;
            mIterationsWithoutImprovement = 0;
        } else {
            ++mIterationsWithoutImprovement;
        }
        KRATOS_ERROR_IF(mMaxIterationsWithoutImprovement > 0 &&
                        mIterationsWithoutImprovement >= mMaxIterationsWithoutImprovement)
            << "Divergence detected: no improvement of the residual for " << mIterationsWithoutImprovement
            << " iterations (best absolute norm " << mBestNorm << ") at iteration " << mIteration << std::endl;

        return false;
    }

    std::string Info() const override { return "GeoResidualCriteriaWithDivergenceCheck"; }

private:
    TDataType mMaxAbsoluteNorm;
    int       mMaxIterationsWithoutImprovement;
    TDataType mBestNorm                     = std::numeric_limits<TDataType>::max();
    int       mIterationsWithoutImprovement = 0;
    int       mIteration                    = 0;
};

} // namespace Kratos
