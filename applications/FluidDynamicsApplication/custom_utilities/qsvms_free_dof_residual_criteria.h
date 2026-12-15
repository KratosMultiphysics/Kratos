// BSD License, Kratos default license: kratos/license.txt
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <vector>

#include "includes/model_part.h"
#include "includes/variables.h"
#include "solving_strategies/convergencecriterias/convergence_criteria.h"
#include "spaces/default_spaces.h"

namespace Kratos {

/** Reassemble QSVMS local systems at the updated iterate and check free DOFs.
 *
 * This deliberately uses CalculateLocalSystem rather than the builder's
 * RHS-only path: time-integrated QSVMS needs the combined local system.
 * The final check also supplies the pressure residual diagnostics for acceptance.
 */
class QsvmsFreeDofResidualCriteria
    : public ConvergenceCriteria<DefaultSparseSpaceType, DefaultLocalSpaceType>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(QsvmsFreeDofResidualCriteria);
    using BaseType = ConvergenceCriteria<DefaultSparseSpaceType, DefaultLocalSpaceType>;
    using DofsArrayType = BaseType::DofsArrayType;
    using TSystemMatrixType = BaseType::TSystemMatrixType;
    using TSystemVectorType = BaseType::TSystemVectorType;

    explicit QsvmsFreeDofResidualCriteria(double Tolerance) : mTolerance(Tolerance)
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(Tolerance) && Tolerance >= 0.0)
            << "Free-DOF residual tolerance must be finite and nonnegative." << std::endl;
        // The strategy must not call BuildRHS: PostCriteria uses full local systems.
        this->SetActualizeRHSFlag(false);
    }

    void InitializeSolutionStep(ModelPart&, DofsArrayType&, const TSystemMatrixType&,
                                const TSystemVectorType&, const TSystemVectorType&) override
    {
        mLastResidual = std::numeric_limits<double>::infinity();
        mPressureResiduals = {};
        mHistory.clear();
    }

    bool PostCriteria(ModelPart& rModelPart, DofsArrayType&, const TSystemMatrixType&,
                      const TSystemVectorType& rDx, const TSystemVectorType&) override
    {
        KRATOS_TRY
        using Id = ModelPart::IndexType;
        double maximum_velocity = 0.0, maximum_increment = 0.0;
        for (std::size_t i = 0; i < rDx.size(); ++i) {
            KRATOS_ERROR_IF_NOT(std::isfinite(rDx[i])) << "Non-finite QSVMS solution increment at equation " << i << std::endl;
            maximum_increment = std::max(maximum_increment, std::abs(rDx[i]));
        }
        for (const auto& r_node : rModelPart.Nodes()) {
            const auto& v = r_node.FastGetSolutionStepValue(VELOCITY);
            KRATOS_ERROR_IF_NOT(std::isfinite(v[0]) && std::isfinite(v[1]) &&
                std::isfinite(r_node.FastGetSolutionStepValue(PRESSURE)))
                << "Non-finite QSVMS solution update at node " << r_node.Id() << std::endl;
            maximum_velocity = std::max(maximum_velocity, std::hypot(v[0], v[1]));
        }
        std::map<Id, std::array<double, 3>> residual;
        for (const auto& r_node : rModelPart.Nodes()) residual.emplace(r_node.Id(), std::array<double, 3>{});
        auto& r_info = rModelPart.GetProcessInfo();
        const auto accumulate = [&](auto& rEntity) {
            Matrix lhs;
            Vector rhs;
            rEntity.CalculateLocalSystem(lhs, rhs, r_info);
            const auto& r_geometry = rEntity.GetGeometry();
            KRATOS_ERROR_IF(rhs.size() != 3*r_geometry.size())
                << "QSVMS free-DOF residual requires three local entries per node on entity "
                << rEntity.Id() << "." << std::endl;
            for (std::size_t i = 0; i < r_geometry.size(); ++i) {
                auto& r_values = residual.at(r_geometry[i].Id());
                for (std::size_t d = 0; d < 3; ++d) r_values[d] += rhs[3*i+d];
            }
        };
        for (auto& r_element : rModelPart.Elements()) accumulate(r_element);
        for (auto& r_condition : rModelPart.Conditions()) accumulate(r_condition);
        mLastResidual = 0.0;
        mPressureResiduals = {};
        for (const auto& r_node : rModelPart.Nodes()) {
            const auto& r_values = residual.at(r_node.Id());
            const std::array<bool, 3> fixed{{r_node.IsFixed(VELOCITY_X), r_node.IsFixed(VELOCITY_Y),
                                              r_node.IsFixed(PRESSURE)}};
            mPressureResiduals[0] += r_values[2];
            if (fixed[2]) {
                mPressureResiduals[1] += r_values[2];
            }
            for (std::size_t d = 0; d < 3; ++d) {
                if (fixed[d]) continue;
                if (!std::isfinite(r_values[d])) {
                    mLastResidual = std::numeric_limits<double>::infinity();
                    KRATOS_ERROR << "Non-finite QSVMS residual after solution update at node "
                        << r_node.Id() << ", component " << d << std::endl;
                }
                mLastResidual = std::max(mLastResidual, std::abs(r_values[d]));
            }
        }
        KRATOS_INFO_IF("QsvmsFreeDofResidualCriteria", this->GetEchoLevel() > 0)
            << "Free-DOF residual infinity norm = " << mLastResidual
            << "; tolerance = " << mTolerance << std::endl;
        mHistory.push_back({static_cast<double>(r_info.Has(NL_ITERATION_NUMBER) ? r_info[NL_ITERATION_NUMBER] : 0),
                            mLastResidual, maximum_velocity, maximum_increment});
        return mLastResidual <= mTolerance;
        KRATOS_CATCH("")
    }

    double GetLastResidual() const { return mLastResidual; }
    const std::array<double, 2>& GetPressureResiduals() const { return mPressureResiduals; }
    const std::vector<std::array<double, 4>>& GetHistory() const { return mHistory; }

private:
    double mTolerance;
    double mLastResidual = std::numeric_limits<double>::infinity();
    std::array<double, 2> mPressureResiduals{};
    std::vector<std::array<double, 4>> mHistory;
};

} // namespace Kratos
