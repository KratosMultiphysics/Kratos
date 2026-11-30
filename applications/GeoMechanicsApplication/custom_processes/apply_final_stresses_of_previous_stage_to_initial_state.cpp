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

#include "apply_final_stresses_of_previous_stage_to_initial_state.h"
#include "containers/model.h"
#include "custom_utilities/process_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/default_interface.h"
#include "includes/initial_state.h"
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"
#include "includes/variables.h"

#include <algorithm>
#include <vector>

namespace
{

using namespace Kratos;

std::vector<Vector> CalculateStressesWithoutPrestress(Element& rElement, const ProcessInfo& rProcessInfo)
{
    std::vector<Vector> result;
    rElement.CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, result, rProcessInfo);
    if (result.empty()) {
        rElement.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR, result, rProcessInfo);
        return result;
    }

    // Truss elements add the prestress of their current properties on top of the constitutive law
    // stress, so it must not become part of the initial state
    if (const auto& r_properties = rElement.GetProperties(); r_properties.Has(TRUSS_PRESTRESS_PK2)) {
        for (auto& r_stress : result) {
            r_stress[0] -= r_properties[TRUSS_PRESTRESS_PK2];
        }
    }
    return result;
}

std::vector<ConstitutiveLaw::Pointer> GetConstitutiveLaws(Element& rElement, const ProcessInfo& rProcessInfo)
{
    std::vector<ConstitutiveLaw::Pointer> result;
    rElement.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, result, rProcessInfo);
    return result;
}

bool HasUninitializedConstitutiveLaws(const std::vector<ConstitutiveLaw::Pointer>& rConstitutiveLaws)
{
    return std::ranges::any_of(rConstitutiveLaws, [](const auto& rpConstitutiveLaw) {
        return rpConstitutiveLaw == nullptr;
    });
}

} // namespace

namespace Kratos
{
using namespace std::string_literals;

ApplyFinalStressesOfPreviousStageToInitialState::ApplyFinalStressesOfPreviousStageToInitialState(
    Model& rModel, const Parameters& rProcessSettings)
{
    mrModelParts = ProcessUtilities::GetModelPartsFromSettings(
        rModel, rProcessSettings, ApplyFinalStressesOfPreviousStageToInitialState::Info());
}

void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteInitialize()
{
    for (const auto& r_model_part : mrModelParts) {
        const auto& r_process_info = r_model_part.get().GetProcessInfo();
        for (auto& r_element : r_model_part.get().Elements()) {
            const auto constitutive_laws = GetConstitutiveLaws(r_element, r_process_info);
            // Constitutive laws are created when the elements are initialized, so null pointers mean
            // there is no previous stage to carry stresses over from. Computing stresses would
            // dereference them.
            if (HasUninitializedConstitutiveLaws(constitutive_laws)) continue;

            const auto stresses_on_integration_points =
                CalculateStressesWithoutPrestress(r_element, r_process_info);
            CheckRetrievedElementData(constitutive_laws, stresses_on_integration_points, r_element.GetId());
            mStressesByElementId[r_element.GetId()] = stresses_on_integration_points;
        }
    }
}

void ApplyFinalStressesOfPreviousStageToInitialState::ExecuteBeforeSolutionLoop()
{
    for (const auto& r_model_part : mrModelParts) {
        block_for_each(r_model_part.get().Elements(), [&r_model_part, this](Element& rElement) {
            const auto it = mStressesByElementId.find(rElement.GetId());
            if (it == mStressesByElementId.end()) return;

            const auto& r_stresses_on_integration_points = it->second;
            const auto constitutive_laws = GetConstitutiveLaws(rElement, r_model_part.get().GetProcessInfo());
            for (auto i = std::size_t{0}; i < constitutive_laws.size(); ++i) {
                auto p_initial_state = make_intrusive<InitialState>();
                p_initial_state->SetInitialStressVector(r_stresses_on_integration_points[i]);
                p_initial_state->SetInitialStrainVector(ZeroVector{constitutive_laws[i]->GetStrainSize()});
                constitutive_laws[i]->SetInitialState(p_initial_state);
                constitutive_laws[i]->InitializeMaterial(rElement.GetProperties(), rElement.GetGeometry(), {});
            }
        });
    }
    mStressesByElementId.clear();
}

void ApplyFinalStressesOfPreviousStageToInitialState::CheckRetrievedElementData(
    const std::vector<ConstitutiveLaw::Pointer>& rConstitutiveLaws,
    const std::vector<Vector>&                   rStressesOnIntegrationPoints,
    IndexType                                    ElementId)
{
    KRATOS_ERROR_IF(rConstitutiveLaws.empty())
        << "The constitutive laws on the integration points could not be retrieved for element "
        << ElementId << std::endl;
    KRATOS_ERROR_IF(rStressesOnIntegrationPoints.empty())
        << "The stress vectors on the integration points could not be retrieved for element "
        << ElementId << std::endl;
    KRATOS_ERROR_IF(rStressesOnIntegrationPoints.size() != rConstitutiveLaws.size())
        << "Number of retrieved stress vectors (" << rStressesOnIntegrationPoints.size()
        << ") does not match the number of constitutive laws (" << rConstitutiveLaws.size()
        << ") for element " << ElementId << std::endl;
}

std::string ApplyFinalStressesOfPreviousStageToInitialState::Info() const
{
    return "ApplyFinalStressesOfPreviousStageToInitialState"s;
}

} // namespace Kratos