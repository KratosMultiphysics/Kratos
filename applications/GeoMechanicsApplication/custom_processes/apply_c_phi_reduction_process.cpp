// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors: Marjan Fathian
//                Wijtze Pieter Kikstra
//                Anne van de Graaf
//

// Project includes
#include "custom_processes/apply_c_phi_reduction_process.h"
#include "custom_constitutive/mohr_coulomb_with_tension_cutoff_elastoplastic_tangent_matrix.h"
#include "containers/model.h"
#include "custom_constitutive/constitutive_law_dimension.h"
#include "custom_constitutive/mohr_coulomb_law.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/constitutive_law_utilities.h"
#include "custom_utilities/process_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/model_part.h"
#include "utilities/math_utils.h"

namespace Kratos
{
using namespace std::string_literals;

namespace
{

bool UsesUmatParameters(const Properties& rProperties)
{
    KRATOS_ERROR_IF_NOT(rProperties.Has(CONSTITUTIVE_LAW))
        << "Properties do not have CONSTITUTIVE_LAW" << std::endl;

    const auto law_name = rProperties[CONSTITUTIVE_LAW]->Info();
    return law_name.find("UMAT") != std::string::npos || law_name.find("UDSM") != std::string::npos;
}

bool UsesInternalMohrCoulombModel(const Element& rElement)
{
    KRATOS_ERROR_IF_NOT(rElement.GetProperties().Has(CONSTITUTIVE_LAW))
        << "Properties do not have CONSTITUTIVE_LAW" << std::endl;

    const auto* p_constitutive_law = rElement.GetProperties()[CONSTITUTIVE_LAW].get();
    return dynamic_cast<const MohrCoulombLaw*>(p_constitutive_law) != nullptr ||
           dynamic_cast<const MohrCoulombWithTensionCutOffElastoPlasticTangentMatrix*>(
               p_constitutive_law) != nullptr;
}
} // namespace

ApplyCPhiReductionProcess::ApplyCPhiReductionProcess(Model& rModel, const Parameters& rProcessSettings)
{
    mrModelParts = ProcessUtilities::GetModelPartsFromSettings(rModel, rProcessSettings,
                                                               ApplyCPhiReductionProcess::Info());
    if (rProcessSettings.Has("equilibrate_initial_state")) {
        mEquilibrateInitialState = rProcessSettings["equilibrate_initial_state"].GetBool();
    }
    if (rProcessSettings.Has("reduction_increment")) {
        mReductionIncrement = rProcessSettings["reduction_increment"].GetDouble();
        KRATOS_ERROR_IF(mReductionIncrement <= 0.001 || mReductionIncrement >= 1.0)
            << "reduction_increment must be in (0.001, 1)." << std::endl;
        mIncrementAfterPrediction = mReductionIncrement;
    }
    if (rProcessSettings.Has("initial_safety_factor")) {
        // First trial directly at the predicted safety factor (e.g. Bishop): reduction factor 1 / F0, i.e. an
        // increment of 1 - 1 / F0 from 1. If it does not converge, the usual halving tries the midpoint between
        // 1 and 1 / F0; if it converges, the search continues from 1 / F0 with the regular reduction increment.
        const auto initial_safety_factor = rProcessSettings["initial_safety_factor"].GetDouble();
        KRATOS_ERROR_IF(initial_safety_factor <= 1.0)
            << "initial_safety_factor must be larger than 1, got " << initial_safety_factor << std::endl;
        mReductionIncrement      = 1.0 - 1.0 / initial_safety_factor;
        mIsInitialPredictionStep = true;
    }
}

void ApplyCPhiReductionProcess::ExecuteInitializeSolutionStep()
{
    KRATOS_TRY

    if (mEquilibrateInitialState && !mInitialEquilibriumCompleted) {
        mIsInitialEquilibriumStep = true;
        KRATOS_INFO("ApplyCPhiReductionProcess::ExecuteInitializeSolutionStep")
            << "Solve the initial equilibrium with reduction factor 1 (safety factor 1)."
            << std::endl;
        return;
    }

    mIsInitialEquilibriumStep = false;
    if (IsStepRestarted()) {
        mReductionIncrement *= 0.5;
        mIsInitialPredictionStep = false; // the predicted factor failed: bisect between 1 and the prediction
    }
    mReductionFactor = mPreviousReductionFactor - mReductionIncrement;
    KRATOS_ERROR_IF(mReductionFactor <= 0.01)
        << "Reduction factor should not drop below 0.01, calculation stopped." << std::endl;
    KRATOS_ERROR_IF(mReductionIncrement <= 0.001)
        << "Reduction increment should not drop below 0.001, calculation stopped. Final safety "
           "factor = "
        << 1.0 / mPreviousReductionFactor << std::endl;
    KRATOS_INFO("ApplyCPhiReductionProces::ExecuteInitializeSolutionStep")
        << "Try a c-phi reduction factor " << mReductionFactor << " (safety factor "
        << 1. / mReductionFactor << ") Previous reduction = " << mPreviousReductionFactor
        << " Reduction increment = " << mReductionIncrement << std::endl;

    double    phi                  = 0.;
    double    reduced_phi          = 0.;
    double    c                    = 0.;
    double    reduced_c            = 0.;
    IndexType previous_property_Id = -1;

    for (const auto& r_model_part : mrModelParts) {
        // Apply C/Phi Reduction procedure for the model part:
        block_for_each(r_model_part.get().Elements(), [this, &r_model_part, &phi, &reduced_phi, &c, &reduced_c,
                                                       &previous_property_Id](Element& rElement) {
            // Only compute new c and phi if the Id changes
            if (const auto element_property_Id = rElement.GetProperties().Id();
                element_property_Id != previous_property_Id) {
                const auto& r_part_properties = r_model_part.get().GetProperties(element_property_Id);
                phi                  = GetAndCheckPhi(r_part_properties, element_property_Id);
                reduced_phi          = ComputeReducedPhi(phi);
                c                    = GetAndCheckC(r_part_properties);
                reduced_c            = mReductionFactor * c;
                previous_property_Id = element_property_Id;
            }
            SetCPhiAtElement(rElement, reduced_phi, reduced_c);
        });
    }
    KRATOS_CATCH("")
}

void ApplyCPhiReductionProcess::ExecuteFinalizeSolutionStep()
{
    if (mIsInitialEquilibriumStep) {
        mInitialEquilibriumCompleted = true;
        mIsInitialEquilibriumStep    = false;
        KRATOS_INFO("ApplyCPhiReductionProcess::ExecuteFinalizeSolutionStep")
            << "Initial equilibrium reached with reduction factor 1 (safety factor 1)."
            << std::endl;
        return;
    }

    mPreviousReductionFactor = mReductionFactor;
    if (mIsInitialPredictionStep) {
        // the predicted factor converged: continue upwards with the regular increment
        mIsInitialPredictionStep = false;
        mReductionIncrement      = std::min(mIncrementAfterPrediction, 0.5 * mReductionFactor);
    }
    KRATOS_INFO("ApplyCPhiReductionProcess::ExecuteFinalizeSolutionStep")
        << "Reached safety factor so far = " << 1.0 / mReductionFactor << std::endl;
}

void ApplyCPhiReductionProcess::ExecuteFinalize()
{
    KRATOS_INFO("ApplyCPhiReductionProcess") << "Final safety factor = " << 1.0 / mReductionFactor << std::endl;
}

int ApplyCPhiReductionProcess::Check()
{
    KRATOS_ERROR_IF(std::ranges::all_of(mrModelParts, [](const auto& r_model_part) {
        return r_model_part.get().Elements().empty();
    })) << "None of the provided model parts contains at least one element. A c-phi reduction analysis requires at least one element.\n";

    for (const auto& r_model_part : mrModelParts) {
        for (const auto& r_element : r_model_part.get().Elements()) {
            auto                  r_properties = r_element.GetProperties();
            const CheckProperties check_properties(r_properties, "model part property",
                                                   CheckProperties::Bounds::AllInclusive);
            if (UsesUmatParameters(r_properties)) {
                check_properties.CheckAvailability(UMAT_PARAMETERS);
                check_properties.Check(INDEX_OF_UMAT_PHI_PARAMETER, 1,
                                       static_cast<int>(r_properties[UMAT_PARAMETERS].size()));
                check_properties.Check(INDEX_OF_UMAT_C_PARAMETER, 1,
                                       static_cast<int>(r_properties[UMAT_PARAMETERS].size()));
            } else {
                check_properties.Check(GEO_COHESION);
                check_properties.Check(GEO_FRICTION_ANGLE);
            }
        }
    }
    return 0;
}

double ApplyCPhiReductionProcess::GetAndCheckPhi(const Properties& rModelPartProperties, IndexType ElementPropertyId)
{
    // Get the initial properties from the model part. Recall that we create a separate
    // properties object with reduced c and phi for each and every element. Those reduced
    // properties objects are not linked to the original ones.

    const auto phi = GeoMechanicsConstitutiveLawUtilities::GetFrictionAngleInDegrees(rModelPartProperties);
    KRATOS_ERROR_IF(phi < 0. || phi > 90.)
        << "Friction angle Phi in the model part property with Id " << ElementPropertyId
        << " has an invalid value: " << phi << " is out of range [0,90] (degrees)." << std::endl;
    return phi;
}

double ApplyCPhiReductionProcess::ComputeReducedPhi(double Phi) const
{
    // Phi converted to radians and then its tangent is reduced by the reduction factor
    const double tan_phi         = std::tan(MathUtils<>::DegreesToRadians(Phi));
    const double reduced_tan_phi = tan_phi * mReductionFactor;
    return std::atan(reduced_tan_phi) * 180.0 / Globals::Pi;
}

double ApplyCPhiReductionProcess::GetAndCheckC(const Properties& rModelPartProperties)
{
    // Get the initial properties from the model part. Recall that we create a separate
    // properties object with reduced c and phi for each and every element. Those reduced
    // properties objects are not linked to the original ones.

    const auto c = GeoMechanicsConstitutiveLawUtilities::GetCohesion(rModelPartProperties);
    KRATOS_ERROR_IF(c < 0.) << "Cohesion C out of range: " << c << std::endl;
    return c;
}

void ApplyCPhiReductionProcess::SetCPhiAtElement(Element& rElement, double ReducedPhi, double ReducedC)
{
    const auto&         r_properties     = rElement.GetProperties();
    Properties::Pointer p_new_properties = Kratos::make_shared<Properties>(r_properties);

    if (UsesUmatParameters(r_properties)) {
        // Overwrite C and Phi in the UMAT_PARAMETERS
        auto& r_updated_umat_parameters = p_new_properties->GetValue(UMAT_PARAMETERS);
        r_updated_umat_parameters[r_properties[INDEX_OF_UMAT_PHI_PARAMETER] - 1] = ReducedPhi;
        r_updated_umat_parameters[r_properties[INDEX_OF_UMAT_C_PARAMETER] - 1]   = ReducedC;
    } else {
        p_new_properties->SetValue(GEO_FRICTION_ANGLE, ReducedPhi);
        p_new_properties->SetValue(GEO_COHESION, ReducedC);
    }
    rElement.SetProperties(p_new_properties);

    if (UsesInternalMohrCoulombModel(rElement))
        InitializeParametersForInternalMohrCoulombModel(rElement);
}

void ApplyCPhiReductionProcess::InitializeParametersForInternalMohrCoulombModel(Element& rElement)
{
    // Due to current implementation of the internal Mohr-Coulomb model, this function re-initializes material properties in it.
    // This approach discards kappa value and removes the history. It shall be changed in future.
    std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
    const ProcessInfo                     dummy_process_info;
    rElement.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, dummy_process_info);
    const auto& r_properties   = rElement.GetProperties();
    const auto  dummy_geometry = Geometry<Node>{};
    const auto  dummy_vector   = Vector();
    for (const auto& p_law : constitutive_laws) {
        if (const auto p_mohr_coulomb = dynamic_cast<MohrCoulombLaw*>(p_law.get())) {
            p_mohr_coulomb->InitializeMaterial(r_properties, dummy_geometry, dummy_vector);
        } else if (const auto p_mohr_coulomb =
                       dynamic_cast<MohrCoulombWithTensionCutOffElastoPlasticTangentMatrix*>(
                           p_law.get())) {
            p_mohr_coulomb->InitializeMaterial(r_properties, dummy_geometry, dummy_vector);
        }
    }
}

bool ApplyCPhiReductionProcess::IsStepRestarted() const
{
    return mrModelParts[0].get().GetProcessInfo().GetValue(NUMBER_OF_CYCLES) > 1;
}

std::string ApplyCPhiReductionProcess::Info() const { return "ApplyCPhiReductionProcess"s; }

} // namespace Kratos
