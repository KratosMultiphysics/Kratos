// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "hardening_soil_law.h"

#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/serializer.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace Kratos
{
HardeningSoilLaw::HardeningSoilLaw(std::unique_ptr<ConstitutiveLawDimension> pConstitutiveDimension)
    : mpConstitutiveDimension(std::move(pConstitutiveDimension))
{
    KRATOS_ERROR_IF_NOT(mpConstitutiveDimension) << "Missing Hardening Soil dimension";
}

ConstitutiveLaw::Pointer HardeningSoilLaw::Clone() const
{
    HardeningSoilLaw::Pointer p_result;
    if (GetModel() == HardeningSoilMaterial::Model::SmallStrain) {
        p_result = std::make_shared<HardeningSoilSmallStrainLaw>(mpConstitutiveDimension->Clone());
    } else {
        p_result = std::make_shared<HardeningSoilLaw>(mpConstitutiveDimension->Clone());
    }
    p_result->ConstitutiveLaw::operator=(*this);
    p_result->mIntegrator            = mIntegrator;
    p_result->mState                 = mState;
    p_result->mStrainVectorFinalized = mStrainVectorFinalized;
    p_result->mHasHistory            = mHasHistory;
    p_result->mErrorLevel            = mErrorLevel;
    return p_result;
}

SizeType HardeningSoilLaw::WorkingSpaceDimension()
{
    return mpConstitutiveDimension->GetDimension();
}

SizeType HardeningSoilLaw::GetStrainSize() const
{
    return mpConstitutiveDimension->GetStrainSize();
}

ConstitutiveLaw::StressMeasure HardeningSoilLaw::GetStressMeasure() { return StressMeasure_Cauchy; }

ConstitutiveLaw::StrainMeasure HardeningSoilLaw::GetStrainMeasure()
{
    return StrainMeasure_Infinitesimal;
}

bool HardeningSoilLaw::IsIncremental() { return true; }

bool HardeningSoilLaw::RequiresInitializeMaterialResponse() { return true; }

void HardeningSoilLaw::GetLawFeatures(Features& rFeatures)
{
    auto options = Flags{};
    options.Set(mpConstitutiveDimension->GetSpatialType());
    options.Set(INFINITESIMAL_STRAINS);
    options.Set(ISOTROPIC);
    rFeatures.SetOptions(options);
    rFeatures.SetStrainMeasures({GetStrainMeasure()});
    rFeatures.SetStrainSize(GetStrainSize());
    rFeatures.SetSpaceDimension(WorkingSpaceDimension());
}

int HardeningSoilLaw::Check(const Properties&   rMaterialProperties,
                            const GeometryType& rElementGeometry,
                            const ProcessInfo&  rCurrentProcessInfo) const
{
    KRATOS_TRY
    [[maybe_unused]] const auto material = HardeningSoilMaterial{rMaterialProperties, GetModel()};
    return ConstitutiveLaw::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

void HardeningSoilLaw::InitializeMaterial(const Properties& rMaterialProperties,
                                          const GeometryType& /*rElementGeometry*/,
                                          const Vector& /*rShapeFunctionsValues*/)
{
    InitializeIntegrator(rMaterialProperties);
}

void HardeningSoilLaw::InitializeIntegrator(const Properties& rMaterialProperties)
{
    KRATOS_TRY
    auto integrator = HardeningSoilIntegrator{rMaterialProperties, *mpConstitutiveDimension, GetModel()};
    if (!mStrainVectorFinalized.empty()) {
        mState = integrator.Initialize(mState.mStressVector, &mState);
    }
    mIntegrator = std::move(integrator);
    KRATOS_CATCH("")
}

const HardeningSoilIntegrator& HardeningSoilLaw::GetIntegrator(const Properties& rProperties)
{
    // Rebuild material constants from the element properties after deserialization.
    if (!mIntegrator) InitializeIntegrator(rProperties);
    return *mIntegrator;
}

void HardeningSoilLaw::InitializeMaterialResponseCauchy(Parameters& rParameters)
{
    KRATOS_TRY
    if (mIntegrator && !mStrainVectorFinalized.empty()) return;
    KRATOS_ERROR_IF_NOT(rParameters.IsSetMaterialProperties())
        << "Missing Hardening Soil material properties";
    const auto& r_integrator = GetIntegrator(rParameters.GetMaterialProperties());
    // A restart needs the material constants but already has the stress and strain datum.
    if (!mStrainVectorFinalized.empty()) return;
    KRATOS_ERROR_IF_NOT(rParameters.IsSetStrainVector()) << "Missing Hardening Soil strain vector";
    KRATOS_ERROR_IF_NOT(rParameters.IsSetStressVector()) << "Missing Hardening Soil stress vector";
    const auto& r_strain   = rParameters.GetStrainVector();
    const auto  finite     = [](double Value) { return std::isfinite(Value); };
    const bool  valid_size = r_strain.size() == GetStrainSize();
    KRATOS_ERROR_IF_NOT(valid_size && std::all_of(r_strain.begin(), r_strain.end(), finite))
        << "Invalid Hardening Soil initial strain in property with Id "
        << rParameters.GetMaterialProperties().Id();
    const auto* p_history  = mHasHistory ? &mState : nullptr;
    mState                 = r_integrator.Initialize(rParameters.GetStressVector(), p_history);
    mStrainVectorFinalized = r_strain;
    mHasHistory            = true;
    KRATOS_CATCH("")
}

HardeningSoilMaterialState HardeningSoilLaw::TrialState(Parameters& rParameters, Matrix* pTangent)
{
    KRATOS_ERROR_IF(mStrainVectorFinalized.empty())
        << "Initialize the Hardening Soil material response first";
    KRATOS_ERROR_IF_NOT(rParameters.IsSetMaterialProperties())
        << "Missing Hardening Soil material properties";
    KRATOS_ERROR_IF_NOT(rParameters.IsSetStrainVector()) << "Missing Hardening Soil strain vector";
    const auto& r_strain = rParameters.GetStrainVector();
    KRATOS_ERROR_IF(r_strain.size() != GetStrainSize())
        << "Expected " << GetStrainSize() << " strain components, got " << r_strain.size();
    const auto& r_integrator = GetIntegrator(rParameters.GetMaterialProperties());
    return r_integrator.Integrate(mState, r_strain - mStrainVectorFinalized, pTangent, &mErrorLevel);
}

void HardeningSoilLaw::CalculateMaterialResponseCauchy(Parameters& rParameters)
{
    KRATOS_TRY
    const auto& r_options       = rParameters.GetOptions();
    const bool  compute_stress  = r_options.Is(COMPUTE_STRESS);
    const bool  compute_tangent = r_options.Is(COMPUTE_CONSTITUTIVE_TENSOR);
    if (!compute_stress && !compute_tangent) return;
    KRATOS_ERROR_IF(compute_stress && !rParameters.IsSetStressVector())
        << "Missing Hardening Soil stress vector";
    KRATOS_ERROR_IF(compute_tangent && !rParameters.IsSetConstitutiveMatrix())
        << "Missing Hardening Soil constitutive matrix";
    auto*      p_tangent = compute_tangent ? &rParameters.GetConstitutiveMatrix() : nullptr;
    const auto trial     = TrialState(rParameters, p_tangent);
    if (compute_stress) rParameters.GetStressVector() = trial.mStressVector;
    KRATOS_CATCH("")
}

void HardeningSoilLaw::FinalizeMaterialResponseCauchy(Parameters& rParameters)
{
    KRATOS_TRY
    // The accepted strain need not be the last Newton trial. Commit only after
    // a successful integration from the previous accepted state.
    mState                 = TrialState(rParameters, nullptr);
    mStrainVectorFinalized = rParameters.GetStrainVector();
    mErrorLevel            = 0;
    KRATOS_CATCH("")
}

bool HardeningSoilLaw::Has(const Variable<Vector>& rVariable)
{
    return rVariable == STATE_VARIABLES || rVariable == CAUCHY_STRESS_VECTOR;
}

Vector& HardeningSoilLaw::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    if (rVariable == STATE_VARIABLES) {
        rValue = mHasHistory ? UblasUtilities::CreateVector({
                                   mState.mPlasticShearStrain,
                                   mState.mPreconsolidationStress,
                                   mState.mVoidRatio,
                               })
                             : Vector{};
        if (mHasHistory && GetModel() == HardeningSoilMaterial::Model::SmallStrain) {
            rValue.resize(GetStrainSize() + 4, true);
            subrange(rValue, 3, 3 + GetStrainSize()) = mState.mSmallStrain.mTensor;
            rValue[3 + GetStrainSize()]              = mState.mSmallStrain.mMinimum;
        }
    } else if (rVariable == CAUCHY_STRESS_VECTOR) {
        rValue = mState.mStressVector;
    } else {
        return ConstitutiveLaw::GetValue(rVariable, rValue);
    }
    return rValue;
}

void HardeningSoilLaw::SetValue(const Variable<Vector>& rVectorVariable,
                                const Vector&           rNewValue,
                                const ProcessInfo&      rCurrentProcessInfo)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(rVectorVariable == CAUCHY_STRESS_VECTOR)
        << "CAUCHY_STRESS_VECTOR is read-only. Supply the initial effective stress "
           "in InitializeMaterialResponseCauchy.";
    if (rVectorVariable != STATE_VARIABLES) {
        ConstitutiveLaw::SetValue(rVectorVariable, rNewValue, rCurrentProcessInfo);
        return;
    }
    mErrorLevel = 0;
    if (rNewValue.empty()) {
        mState                 = HardeningSoilMaterialState{};
        mHasHistory            = false;
        mStrainVectorFinalized = Vector{};
        return;
    }
    const auto admissible = [](double Value) { return std::isfinite(Value) && Value >= 0.0; };
    const bool small      = GetModel() == HardeningSoilMaterial::Model::SmallStrain;
    if (small) {
        const auto finite = [](double Value) { return std::isfinite(Value); };
        KRATOS_ERROR_IF_NOT(rNewValue.size() == GetStrainSize() + 4 &&
                            std::all_of(rNewValue.begin(), rNewValue.begin() + 3, admissible) &&
                            std::all_of(rNewValue.begin() + 3, rNewValue.end(), finite) &&
                            rNewValue[3 + GetStrainSize()] >= 1.0)
            << "Expected " << GetStrainSize() + 4 << " valid HS-Small STATE_VARIABLES, got " << rNewValue;
    } else {
        KRATOS_ERROR_IF_NOT(rNewValue.size() == 3 && std::all_of(rNewValue.begin(), rNewValue.end(), admissible))
            << "Expected three finite, nonnegative Hardening Soil STATE_VARIABLES, got " << rNewValue;
    }

    // UPwBaseElement supplies history before it supplies the effective stress.
    // Check the joint state once both are available.
    auto history = HardeningSoilMaterialState{
        mState.mStressVector,
        rNewValue[0],
        rNewValue[1],
        rNewValue[2],
    };
    if (small) {
        history.mSmallStrain.mTensor  = subrange(rNewValue, 3, 3 + GetStrainSize());
        history.mSmallStrain.mMinimum = rNewValue[3 + GetStrainSize()];
    }
    if (!mStrainVectorFinalized.empty()) {
        KRATOS_ERROR_IF_NOT(mIntegrator)
            << "Initialize the Hardening Soil material before replacing STATE_VARIABLES";
        history = mIntegrator->Initialize(mState.mStressVector, &history);
    }
    mState      = std::move(history);
    mHasHistory = true;
    KRATOS_CATCH("")
}

void HardeningSoilLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.save("ConstitutiveLawDimension", mpConstitutiveDimension);
    rSerializer.save("StressVectorFinalized", mState.mStressVector);
    rSerializer.save("StrainVectorFinalized", mStrainVectorFinalized);
    rSerializer.save("PlasticShearStrain", mState.mPlasticShearStrain);
    rSerializer.save("PreconsolidationStress", mState.mPreconsolidationStress);
    rSerializer.save("VoidRatio", mState.mVoidRatio);
    rSerializer.save("HasHistory", mHasHistory);
    if (GetModel() == HardeningSoilMaterial::Model::SmallStrain) {
        rSerializer.save("StrainHistory", mState.mSmallStrain.mTensor);
        rSerializer.save("MinimumStiffnessRatio", mState.mSmallStrain.mMinimum);
    }
}

void HardeningSoilLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.load("ConstitutiveLawDimension", mpConstitutiveDimension);
    rSerializer.load("StressVectorFinalized", mState.mStressVector);
    rSerializer.load("StrainVectorFinalized", mStrainVectorFinalized);
    rSerializer.load("PlasticShearStrain", mState.mPlasticShearStrain);
    rSerializer.load("PreconsolidationStress", mState.mPreconsolidationStress);
    rSerializer.load("VoidRatio", mState.mVoidRatio);
    rSerializer.load("HasHistory", mHasHistory);
    if (GetModel() == HardeningSoilMaterial::Model::SmallStrain) {
        rSerializer.load("StrainHistory", mState.mSmallStrain.mTensor);
        rSerializer.load("MinimumStiffnessRatio", mState.mSmallStrain.mMinimum);
    }
    mIntegrator.reset();
    mErrorLevel = 0;
}

} // namespace Kratos
