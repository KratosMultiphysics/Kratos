//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

#pragma once

#include <cmath>
#include <limits>
#include <optional>

#include "solving_strategies/convergencecriterias/convergence_criteria.h"

namespace Kratos
{

/**
 * @brief Checks the incremental work of a Newton correction against the first one of the step.
 * @details The work is the magnitude of the dot product of the correction and the
 * residual used to solve for it. The strategy must preserve that residual until
 * FinalizeNonLinearIteration. No additional residual assembly is requested.
 */
template<class TSparseSpace, class TDenseSpace>
class EnergyCriteria : public ConvergenceCriteria<TSparseSpace, TDenseSpace>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(EnergyCriteria);

    using BaseType = ConvergenceCriteria<TSparseSpace, TDenseSpace>;
    using typename BaseType::DofsArrayType;
    using typename BaseType::TSystemMatrixType;
    using typename BaseType::TSystemVectorType;

    explicit EnergyCriteria(double RelativeTolerance)
        : mRelativeTolerance(RelativeTolerance)
    {
        CheckTolerance();
    }

    explicit EnergyCriteria(Parameters Settings = Parameters())
    {
        Settings = this->ValidateAndAssignParameters(Settings, GetDefaultParameters());
        BaseType::AssignSettings(Settings);
        mRelativeTolerance = Settings["energy_relative_tolerance"].GetDouble();
        CheckTolerance();
    }

    typename BaseType::Pointer Create(Parameters Settings) const override
    {
        return Kratos::make_shared<EnergyCriteria>(Settings);
    }

    void InitializeSolutionStep(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        mInitialEnergy.reset();
        mIterationEnergy.reset();
    }

    void FinalizeNonLinearIteration(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        // An And/Or criterion may request an updated RHS before PostCriteria.
        mIterationEnergy = CalculateEnergy(rDx, rb);
    }

    bool PostCriteria(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb) override
    {
        // IsConverged() may query the same correction again after an RHS rebuild.
        const double energy = mIterationEnergy ? *mIterationEnergy : CalculateEnergy(rDx, rb);

        // A zero reference permits only zero work. Keep tiny nonzero references
        // intact so that a change of units does not alter convergence.
        double ratio = 0.0;
        if (*mInitialEnergy != 0.0) {
            ratio = energy / *mInitialEnergy;
        } else if (energy != 0.0) {
            ratio = std::numeric_limits<double>::infinity();
        }

        auto& r_info = rModelPart.GetProcessInfo();
        r_info[CONVERGENCE_RATIO] = ratio;
        r_info[RESIDUAL_NORM] = energy;

        KRATOS_INFO_IF("ENERGY CRITERION", this->GetEchoLevel() > 0 && rModelPart.GetCommunicator().GetDataCommunicator().Rank() == 0)
            << "Energy ratio = " << ratio << ", tolerance = " << mRelativeTolerance
            << ", incremental work = " << energy << std::endl;

        return ratio <= mRelativeTolerance;
    }

    static std::string Name()
    {
        return "energy_criteria";
    }

    Parameters GetDefaultParameters() const override
    {
        Parameters defaults(R"({
            "name"                      : "energy_criteria",
            "energy_relative_tolerance" : 1.0e-4
        })");
        defaults.RecursivelyAddMissingParameters(BaseType::GetDefaultParameters());
        return defaults;
    }

    std::string Info() const override
    {
        return "EnergyCriteria";
    }

private:
    double mRelativeTolerance = 0.0;
    std::optional<double> mInitialEnergy;
    std::optional<double> mIterationEnergy;

    void CheckTolerance() const
    {
        KRATOS_ERROR_IF(mRelativeTolerance < 0.0 || !std::isfinite(mRelativeTolerance))
            << "The relative energy tolerance must be finite and non-negative." << std::endl;
    }

    double CalculateEnergy(const TSystemVectorType& rDx, const TSystemVectorType& rb)
    {
        KRATOS_ERROR_IF(TSparseSpace::Size(rDx) != TSparseSpace::Size(rb))
            << "The correction and residual vectors must have the same size." << std::endl;
        const double energy = std::abs(TSparseSpace::Dot(rDx, rb));
        KRATOS_ERROR_IF_NOT(std::isfinite(energy)) << "Non-finite incremental work." << std::endl;
        if (!mInitialEnergy) {
            mInitialEnergy = energy;
        }
        return energy;
    }
};

} // namespace Kratos
