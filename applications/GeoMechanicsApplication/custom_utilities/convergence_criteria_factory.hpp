// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Richard Faasse
//

#pragma once

#include "custom_utilities/geomechanics_residual_criteria.hpp"
#include "custom_utilities/string_utilities.h"
#include "includes/variables.h"
#include "parameters_utilities.h"
#include "solving_strategies/convergencecriterias/and_criteria.h"
#include "solving_strategies/convergencecriterias/displacement_criteria.h"
#include "solving_strategies/convergencecriterias/mixed_generic_criteria.h"
#include "solving_strategies/convergencecriterias/or_criteria.h"

#include <algorithm>
#include <functional>
#include <map>
#include <string>

using namespace std::string_literals;

namespace Kratos
{

template <class TSparseSpace, class TDenseSpace>
class ConvergenceCriteriaFactory
{
public:
    using ConvergenceCriterionType      = ConvergenceCriteria<TSparseSpace, TDenseSpace>;
    using ConvergenceCriterionSharedPtr = std::shared_ptr<ConvergenceCriterionType>;
    using DisplacementCriterionType     = DisplacementCriteria<TSparseSpace, TDenseSpace>;
    using ResidualCriterionType         = GeoMechanicsResidualCriteria<TSparseSpace, TDenseSpace>;
    using AndCriterionType              = And_Criteria<TSparseSpace, TDenseSpace>;
    using OrCriterionType               = Or_Criteria<TSparseSpace, TDenseSpace>;
    using MixedGenericCriterionType     = MixedGenericCriteria<TSparseSpace, TDenseSpace>;

    // The C++ settlement workflow uses the coupled U-Pw solver.
    static ConvergenceCriterionSharedPtr Create(const Parameters& rSolverSettings)
    {
        static const auto creators = [] {
            auto result = MakeCreatorMap("displacement_criterion"s, CreateDisplacementCriterion);
            result.emplace("water_pressure_criterion"s, CreateWaterPressureCriterion);
            result.emplace("displacement_and_water_pressure_criterion"s, [](const Parameters& rSettings) {
                return CreateAndCriterion(CreateDisplacementCriterion(rSettings),
                                          CreateWaterPressureCriterion(rSettings));
            });
            return result;
        }();
        return CreateCriterion(rSolverSettings, creators);
    }

    static ConvergenceCriterionSharedPtr CreateForPw(const Parameters& rSolverSettings)
    {
        static const auto creators = MakeCreatorMap("water_pressure_criterion"s, CreateWaterPressureCriterion);
        return CreateCriterion(rSolverSettings, creators);
    }

    static ConvergenceCriterionSharedPtr CreateForT(const Parameters& rSolverSettings)
    {
        static const auto creators = MakeCreatorMap("temperature_criterion"s, [](const Parameters& rSettings) {
            return CreateScalarCriterion(TEMPERATURE, rSettings);
        });
        return CreateCriterion(rSolverSettings, creators);
    }

    static std::shared_ptr<ResidualCriterionType> CreateResidualCriterion(const Parameters& rSolverSettings)
    {
        const auto entries_to_copy = std::vector{"residual_absolute_tolerance"s, "residual_relative_tolerance"s};
        const auto convergence_inputs =
            ParametersUtilities::CopyOptionalParameters(rSolverSettings, entries_to_copy);
        const auto use_master_residuals =
            rSolverSettings.Has("strategy_type"s) &&
            GeoStringUtilities::ToLower(rSolverSettings["strategy_type"s].GetString()) == "quasi_newton"s;
        return std::make_shared<ResidualCriterionType>(convergence_inputs, use_master_residuals);
    }

private:
    using Creator    = std::function<ConvergenceCriterionSharedPtr(const Parameters&)>;
    using CreatorMap = std::map<std::string, Creator, std::less<>>;

    static CreatorMap MakeCreatorMap(const std::string& rPrimaryName, const Creator& rCreatePrimary)
    {
        return {{rPrimaryName, rCreatePrimary},
                {"residual_criterion"s, CreateResidualCriterion},
                {"and_criterion"s, [rCreatePrimary](const Parameters& rSettings) {
                     return CreateAndCriterion(CreateResidualCriterion(rSettings), rCreatePrimary(rSettings));
                 }},
                {"or_criterion"s, [rCreatePrimary](const Parameters& rSettings) {
                     return CreateOrCriterion(CreateResidualCriterion(rSettings), rCreatePrimary(rSettings));
                 }}};
    }

    static ConvergenceCriterionSharedPtr CreateCriterion(const Parameters& rSolverSettings,
                                                         const CreatorMap& rCreators)
    {
        KRATOS_ERROR_IF_NOT(rSolverSettings.Has("convergence_criterion"s))
            << "No convergence_criterion is defined, aborting.";

        const auto convergence_criterion_type =
            GeoStringUtilities::ToLower(rSolverSettings["convergence_criterion"s].GetString());

        if (!rCreators.contains(convergence_criterion_type)) {
            auto supported_criteria = std::vector<std::string>{};
            std::ranges::transform(rCreators, std::back_inserter(supported_criteria),
                                   [](const auto& rKeyValuePair) { return rKeyValuePair.first; });
            KRATOS_ERROR << "The convergence_criterion (" << convergence_criterion_type << ") is unknown, "
                         << "supported criteria are: " << GeoStringUtilities::Join(supported_criteria, ", "s)
                         << std::endl;
        }

        return rCreators.at(convergence_criterion_type)(rSolverSettings);
    }

    static ConvergenceCriterionSharedPtr CreateDisplacementCriterion(const Parameters& rSolverSettings)
    {
        const auto entries_to_copy =
            std::vector{"displacement_absolute_tolerance"s, "displacement_relative_tolerance"s};
        const auto convergence_inputs =
            ParametersUtilities::CopyOptionalParameters(rSolverSettings, entries_to_copy);
        return std::make_shared<DisplacementCriterionType>(convergence_inputs);
    }

    static ConvergenceCriterionSharedPtr CreateWaterPressureCriterion(const Parameters& rSolverSettings)
    {
        return CreateScalarCriterion(WATER_PRESSURE, rSolverSettings);
    }

    static ConvergenceCriterionSharedPtr CreateScalarCriterion(const Variable<double>& rVariable,
                                                               const Parameters&       rSolverSettings)
    {
        const auto prefix = GeoStringUtilities::ToLower(rVariable.Name());
        const typename MixedGenericCriterionType::ConvergenceVariableListType convergence_variables{
            {&rVariable, rSolverSettings[prefix + "_relative_tolerance"].GetDouble(),
             rSolverSettings[prefix + "_absolute_tolerance"].GetDouble()}};
        return std::make_shared<MixedGenericCriterionType>(convergence_variables);
    }

    static ConvergenceCriterionSharedPtr CreateAndCriterion(ConvergenceCriterionSharedPtr pFirstCriterion,
                                                            ConvergenceCriterionSharedPtr pSecondCriterion)
    {
        return std::make_shared<AndCriterionType>(std::move(pFirstCriterion), std::move(pSecondCriterion));
    }

    static ConvergenceCriterionSharedPtr CreateOrCriterion(ConvergenceCriterionSharedPtr pFirstCriterion,
                                                           ConvergenceCriterionSharedPtr pSecondCriterion)
    {
        return std::make_shared<OrCriterionType>(std::move(pFirstCriterion), std::move(pSecondCriterion));
    }
};

} // namespace Kratos
