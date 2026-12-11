// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//
//  Main authors:    Mohamed Nabi
//                   Wijtze Pieter Kikstra
//                   Anne van de Graaf
//

#include "custom_constitutive/coulomb_impl.h"
#include "custom_constitutive/principal_stresses.hpp"
#include "custom_constitutive/sigma_tau.hpp"
#include "custom_utilities/constitutive_law_utilities.h"
#include "custom_utilities/stress_strain_utilities.h"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/properties.h"
#include "includes/serializer.h"
#include "utilities/math_utils.h"

#include <string>

using namespace std::string_literals;

namespace
{

using namespace Kratos;

template <typename YieldSurfaceType>
auto CalculatePrincipalStressCorrection(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                        const Geo::PrincipalStresses::AveragingType AveragingType,
                                        const Matrix&           rElasticConstitutiveTensor,
                                        const YieldSurfaceType& rYieldSurface)
{
    const auto dG_dSigma = rYieldSurface.DerivativeOfFlowFunction(rTrialPrincipalStresses, AveragingType);
    return Geo::PrincipalStresses{prod(subrange(rElasticConstitutiveTensor, 0, 3, 0, 3), dG_dSigma)};
}

std::optional<TensionCutoff> CreateOptionalTensionCutOff(const Properties& rMaterialProperties)
{
    if (ConstitutiveLawUtilities::WantTensionCutOff(rMaterialProperties)) {
        return std::make_optional<TensionCutoff>(rMaterialProperties[GEO_TENSILE_STRENGTH]);
    }

    KRATOS_WARNING_IF("CoulombImpl", rMaterialProperties.Has(GEO_TENSILE_STRENGTH) &&
                                         rMaterialProperties.Has(GEO_ENABLE_TENSION_CUT_OFF) &&
                                         !rMaterialProperties[GEO_ENABLE_TENSION_CUT_OFF])
        << "Material property " << GEO_TENSILE_STRENGTH << " is provided but " << GEO_ENABLE_TENSION_CUT_OFF
        << " is false. The provided " << GEO_TENSILE_STRENGTH << " value will be ignored. Please set "
        << GEO_ENABLE_TENSION_CUT_OFF << " to true to enable the tension cut-off behavior.\n";

    return std::nullopt;
}

bool IsAdmissibleYieldValue(double YieldValue)
{
    return YieldValue < 1.0e-10 * (1.0 + std::abs(YieldValue));
}

} // namespace

namespace Kratos
{

CoulombImpl::CoulombImpl(const Properties& rMaterialProperties)
    : mCoulombYieldSurface{rMaterialProperties},
      mTensionCutOff{CreateOptionalTensionCutOff(rMaterialProperties)}
{
    if (rMaterialProperties.Has(GEO_ABS_YIELD_FUNCTION_TOLERANCE)) {
        mAbsoluteYieldFunctionValueTolerance = rMaterialProperties[GEO_ABS_YIELD_FUNCTION_TOLERANCE];
    }

    if (rMaterialProperties.Has(GEO_MAX_PLASTIC_ITERATIONS)) {
        mMaxNumberOfPlasticIterations = rMaterialProperties[GEO_MAX_PLASTIC_ITERATIONS];
    }
}

std::unique_ptr<CoulombImpl> CoulombImpl::Clone() const
{
    auto p_result                                  = std::make_unique<CoulombImpl>();
    p_result->mCoulombYieldSurface                 = mCoulombYieldSurface;
    p_result->mTensionCutOff                       = mTensionCutOff;
    p_result->mSavedKappaOfCoulombYieldSurface     = mSavedKappaOfCoulombYieldSurface;
    p_result->mAbsoluteYieldFunctionValueTolerance = mAbsoluteYieldFunctionValueTolerance;
    p_result->mMaxNumberOfPlasticIterations        = mMaxNumberOfPlasticIterations;
    p_result->mPlasticityStatus                    = mPlasticityStatus;
    return p_result;
}

double CoulombImpl::InterfaceShearStrength(double NormalTraction) const
{
    return mCoulombYieldSurface.GetCohesion() -
           NormalTraction * std::tan(mCoulombYieldSurface.GetFrictionAngleInRadians());
}

bool CoulombImpl::IsAdmissibleStressState(const Geo::SigmaTau& rTrialTraction)
{
    if (!IsAdmissibleYieldValue(rTrialTraction.Tau() - InterfaceShearStrength(rTrialTraction.Sigma())))
        return false;
    if (mTensionCutOff && !IsAdmissibleYieldValue(rTrialTraction.Sigma() - mTensionCutOff->GetTensileStrength()))
        return false;

    mPlasticityStatus = PlasticityStatus::ELASTIC;
    return true;
}

Geo::SigmaTau CoulombImpl::DoReturnMapping(const Geo::SigmaTau& rTrialTraction, const Matrix& rElasticMatrix)
{
    // The interface caller supplies the shear magnitude and restores its sign after the return.
    const auto trial_normal = rTrialTraction.Sigma();
    const auto trial_shear  = rTrialTraction.Tau();
    const auto kappa_start  = mCoulombYieldSurface.GetKappa();
    auto       result       = rTrialTraction;
    for (std::size_t i = 0; i < mMaxNumberOfPlasticIterations; ++i) {
        const auto tan_phi = std::tan(mCoulombYieldSurface.GetFrictionAngleInRadians());
        const auto tan_psi = std::tan(mCoulombYieldSurface.GetDilatancyAngleInRadians());
        if (mTensionCutOff) {
            const auto cutoff = mTensionCutOff->GetTensileStrength();
            if (trial_normal >= cutoff && trial_shear <= InterfaceShearStrength(cutoff)) {
                mPlasticityStatus = PlasticityStatus::TENSION_CUT_OFF;
                return Geo::SigmaTau{cutoff, trial_shear};
            }
        }

        const auto normal_correction = rElasticMatrix(0, 0) * tan_psi;
        const auto shear_stiffness   = rElasticMatrix(1, 1);
        auto plastic_slip = (trial_shear - InterfaceShearStrength(trial_normal)) /
                            (shear_stiffness + tan_phi * normal_correction);
        auto plastic_opening = plastic_slip * tan_psi;
        result = Geo::SigmaTau{trial_normal - plastic_slip * normal_correction,
                               trial_shear - plastic_slip * shear_stiffness};

        if (mTensionCutOff && result.Sigma() > mTensionCutOff->GetTensileStrength() &&
            InterfaceShearStrength(mTensionCutOff->GetTensileStrength()) >= 0.0) {
            const auto cutoff = mTensionCutOff->GetTensileStrength();
            result            = Geo::SigmaTau{cutoff, InterfaceShearStrength(cutoff)};
            plastic_slip      = (trial_shear - result.Tau()) / shear_stiffness;
            plastic_opening   = plastic_slip * tan_psi;
            mPlasticityStatus = PlasticityStatus::TENSION_MOHR_COULOMB_CORNER;
        } else if (result.Tau() < 0.0 && tan_phi > 0.0) {
            result            = mCoulombYieldSurface.CalculateApex();
            plastic_slip      = trial_shear / shear_stiffness;
            plastic_opening   = (trial_normal - result.Sigma()) / rElasticMatrix(0, 0);
            mPlasticityStatus = PlasticityStatus::TENSION_APEX;
        } else {
            mPlasticityStatus = PlasticityStatus::MOHR_COULOMB_FAILURE;
        }

        // Plane-strain plastic gap: normal opening and engineering shear slip.
        // Only the Coulomb flow contributes to hardening at the tension cutoff corner.
        const auto delta_kappa = std::sqrt(4.0 * plastic_opening * plastic_opening +
                                           3.0 * plastic_slip * plastic_slip) / 3.0;
        mCoulombYieldSurface.SetKappa(kappa_start + delta_kappa);
        if (std::abs(result.Tau() - InterfaceShearStrength(result.Sigma())) < mAbsoluteYieldFunctionValueTolerance)
            break;
    }
    return result;
}

void CoulombImpl::SaveKappaOfCoulombYieldSurface()
{
    mSavedKappaOfCoulombYieldSurface = mCoulombYieldSurface.GetKappa();
}

void CoulombImpl::RestoreKappaOfCoulombYieldSurface()
{
    mCoulombYieldSurface.SetKappa(mSavedKappaOfCoulombYieldSurface);
}

void CoulombImpl::SwapKappaOfCoulombYieldSurface()
{
    const auto trial_kappa = mCoulombYieldSurface.GetKappa();
    RestoreKappaOfCoulombYieldSurface();
    mSavedKappaOfCoulombYieldSurface = trial_kappa;
}

bool CoulombImpl::IsAdmissibleStressState(const Geo::PrincipalStresses& rTrialStressState)
{
    if (!IsAdmissibleYieldValue(mCoulombYieldSurface.YieldFunctionValue(rTrialStressState))) return false;
    if (mTensionCutOff && !IsAdmissibleYieldValue(mTensionCutOff->YieldFunctionValue(rTrialStressState)))
        return false;

    mPlasticityStatus = PlasticityStatus::ELASTIC;
    return true;
}

Geo::PrincipalStresses CoulombImpl::DoReturnMapping(const Geo::PrincipalStresses& rTrialStressState,
                                                    const Matrix& rElasticConstitutiveTensor,
                                                    Geo::PrincipalStresses::AveragingType AveragingType)
{
    auto       result         = Geo::PrincipalStresses{};
    const auto trial_traction = StressStrainUtilities::TransformPrincipalStressesToSigmaTau(rTrialStressState);
    auto kappa_start = mCoulombYieldSurface.GetKappa();
    for (auto counter = std::size_t{0}; counter < mMaxNumberOfPlasticIterations; ++counter) {
        if (mTensionCutOff) {
            if (IsStressAtTensionApexReturnZone(trial_traction)) {
                mPlasticityStatus = PlasticityStatus::TENSION_APEX;
                return ReturnStressAtTensionApexReturnZone(rTrialStressState);
            }

            if (IsStressAtTensionCutoffReturnZone(trial_traction)) {
                mPlasticityStatus = PlasticityStatus::TENSION_CUT_OFF;
                return ReturnStressAtTensionCutoffReturnZone(
                    rTrialStressState, rElasticConstitutiveTensor, AveragingType);
            }
        }

        if (IsStressAtCornerReturnZone(trial_traction, AveragingType)) {
            mPlasticityStatus = PlasticityStatus::TENSION_MOHR_COULOMB_CORNER;
            result = ReturnStressAtCornerPoint(rTrialStressState, rElasticConstitutiveTensor, AveragingType);
        } else { // Regular failure region
            mPlasticityStatus = PlasticityStatus::MOHR_COULOMB_FAILURE;
            result = ReturnStressAtRegularFailureZone(rTrialStressState, rElasticConstitutiveTensor, AveragingType);
        }

        const auto kappa = kappa_start + mCoulombYieldSurface.CalculateEquivalentPlasticStrainIncrement(
                                             rTrialStressState, rElasticConstitutiveTensor, AveragingType);
        mCoulombYieldSurface.SetKappa(kappa);

        if (std::abs(mCoulombYieldSurface.YieldFunctionValue(result)) < mAbsoluteYieldFunctionValueTolerance) {
            break;
        }
    }

    return result;
}

Geo::SigmaTau CoulombImpl::CalculateCornerPoint() const
{
    if (!mTensionCutOff) return mCoulombYieldSurface.CalculateApex();

    const auto tensile_strength = mTensionCutOff->GetTensileStrength();
    if (const auto apex = mCoulombYieldSurface.CalculateApex(); tensile_strength > apex.Sigma())
        return apex;

    const auto cohesion = mCoulombYieldSurface.GetCohesion();
    const auto sin_phi  = std::sin(mCoulombYieldSurface.GetFrictionAngleInRadians());
    const auto cos_phi  = std::cos(mCoulombYieldSurface.GetFrictionAngleInRadians());
    return Geo::SigmaTau{(tensile_strength - cohesion * cos_phi) / (1.0 - sin_phi),
                         (cohesion * cos_phi - tensile_strength * sin_phi) / (1.0 - sin_phi)};
}

bool CoulombImpl::IsStressAtTensionApexReturnZone(const Geo::SigmaTau& rTrialTraction) const
{
    const auto tensile_strength = mTensionCutOff->GetTensileStrength();
    return tensile_strength < mCoulombYieldSurface.CalculateApex().Sigma() &&
           rTrialTraction.Sigma() - rTrialTraction.Tau() - tensile_strength > 0.0;
}

bool CoulombImpl::IsStressAtTensionCutoffReturnZone(const Geo::SigmaTau& rTrialTraction) const
{
    const auto corner_point = CalculateCornerPoint();
    return mTensionCutOff->GetTensileStrength() < mCoulombYieldSurface.CalculateApex().Sigma() &&
           corner_point.Tau() - rTrialTraction.Tau() - corner_point.Sigma() + rTrialTraction.Sigma() > 0.0;
}

bool CoulombImpl::IsStressAtCornerReturnZone(const Geo::SigmaTau& rTrialTraction,
                                             Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto corner_point = CalculateCornerPoint();
    const auto derivative_of_flow_function =
        mCoulombYieldSurface.DerivativeOfFlowFunction(rTrialTraction, AveragingType);
    return (rTrialTraction.Sigma() - corner_point.Sigma()) * derivative_of_flow_function[1] -
               (rTrialTraction.Tau() - corner_point.Tau()) * derivative_of_flow_function[0] >=
           0.0;
}

Geo::PrincipalStresses CoulombImpl::ReturnStressAtTensionApexReturnZone(const Geo::PrincipalStresses& rTrialPrincipalStresses) const
{
    return StressStrainUtilities::TransformSigmaTauToPrincipalStresses(
        Geo::SigmaTau{mTensionCutOff->GetTensileStrength(), 0.0},
        rTrialPrincipalStresses);
}

Geo::PrincipalStresses CoulombImpl::ReturnStressAtTensionCutoffReturnZone(
    const Geo::PrincipalStresses&         rTrialPrincipalStresses,
    const Matrix&                         rElasticConstitutiveTensor,
    Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto derivative_of_flow_function =
        mTensionCutOff->DerivativeOfFlowFunction(rTrialPrincipalStresses, AveragingType);
    const auto lambda = mTensionCutOff->CalculatePlasticMultiplier(
        rTrialPrincipalStresses, derivative_of_flow_function, rElasticConstitutiveTensor);
    return rTrialPrincipalStresses +
           Geo::PrincipalStresses{lambda * prod(subrange(rElasticConstitutiveTensor, 0, 3, 0, 3),
                                                derivative_of_flow_function)};
}

Geo::PrincipalStresses CoulombImpl::ReturnStressAtRegularFailureZone(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                                                     const Matrix& rElasticConstitutiveTensor,
                                                                     Geo::PrincipalStresses::AveragingType AveragingType) const
{
    const auto derivative_of_flow_function =
        mCoulombYieldSurface.DerivativeOfFlowFunction(rTrialPrincipalStresses, AveragingType);
    const auto lambda = mCoulombYieldSurface.CalculatePlasticMultiplier(
        rTrialPrincipalStresses, derivative_of_flow_function, rElasticConstitutiveTensor);
    return rTrialPrincipalStresses +
           Geo::PrincipalStresses{lambda * prod(subrange(rElasticConstitutiveTensor, 0, 3, 0, 3),
                                                derivative_of_flow_function)};
}

Geo::PrincipalStresses CoulombImpl::ReturnStressAtCornerPoint(const Geo::PrincipalStresses& rTrialPrincipalStresses,
                                                              const Matrix& rElasticConstitutiveTensor,
                                                              Geo::PrincipalStresses::AveragingType AveragingType) const
{
    if (const auto apex = mCoulombYieldSurface.CalculateApex();
        !mTensionCutOff || mTensionCutOff->GetTensileStrength() > apex.Sigma())
        return StressStrainUtilities::TransformSigmaTauToPrincipalStresses(apex, rTrialPrincipalStresses);

    const auto principal_stress_correction_Coulomb = CalculatePrincipalStressCorrection(
        rTrialPrincipalStresses, AveragingType, rElasticConstitutiveTensor, mCoulombYieldSurface);
    const auto traction_correction_Coulomb =
        StressStrainUtilities::TransformPrincipalStressesToSigmaTau(principal_stress_correction_Coulomb);

    const auto principal_stress_correction_tension_cut_off = CalculatePrincipalStressCorrection(
        rTrialPrincipalStresses, AveragingType, rElasticConstitutiveTensor, *mTensionCutOff);
    const auto traction_correction_tension_cut_off =
        StressStrainUtilities::TransformPrincipalStressesToSigmaTau(principal_stress_correction_tension_cut_off);

    const auto v = std::array{std::sin(mCoulombYieldSurface.GetFrictionAngleInRadians()), 1.0};
    const auto A =
        UblasUtilities::CreateMatrix({{MathUtils<>::Dot(traction_correction_Coulomb.Values(), v),
                                       MathUtils<>::Dot(traction_correction_tension_cut_off.Values(), v)},
                                      {principal_stress_correction_Coulomb.Values()[0],
                                       principal_stress_correction_tension_cut_off.Values()[0]}});

    auto A_inverse   = Matrix(2, 2);
    auto determinant = 0.0;
    MathUtils<>::InvertMatrix2(A, A_inverse, determinant);

    const auto b = UblasUtilities::CreateVector(
        {-1.0 * mCoulombYieldSurface.YieldFunctionValue(rTrialPrincipalStresses),
         -1.0 * mTensionCutOff->YieldFunctionValue(rTrialPrincipalStresses)});
    const auto plastic_multipliers = Vector{prod(A_inverse, b)};

    return rTrialPrincipalStresses +
           Geo::PrincipalStresses{
               plastic_multipliers[0] * principal_stress_correction_Coulomb.Values() +
               plastic_multipliers[1] * principal_stress_correction_tension_cut_off.Values()};
}

PlasticityStatus CoulombImpl::GetPlasticityStatus() const { return mPlasticityStatus; }

void CoulombImpl::save(Serializer& rSerializer) const
{
    rSerializer.save("CoulombYieldSurface"s, mCoulombYieldSurface);
    rSerializer.save("HasTensionCutOff"s, mTensionCutOff.has_value());
    if (mTensionCutOff.has_value()) rSerializer.save("TensionCutOff"s, *mTensionCutOff);
    rSerializer.save("SavedKappaOfCoulombYieldSurface"s, mSavedKappaOfCoulombYieldSurface);
    rSerializer.save("AbsoluteYieldFunctionValueTolerance"s, mAbsoluteYieldFunctionValueTolerance);
    rSerializer.save("MaxNumberOfPlasticIterations"s, mMaxNumberOfPlasticIterations);
    rSerializer.save("PlasticityStatus"s, static_cast<int>(mPlasticityStatus));
}

void CoulombImpl::load(Serializer& rSerializer)
{
    rSerializer.load("CoulombYieldSurface"s, mCoulombYieldSurface);
    bool has_tension_cutoff;
    rSerializer.load("HasTensionCutOff"s, has_tension_cutoff);
    if (has_tension_cutoff) {
        TensionCutoff tension_cutoff;
        rSerializer.load("TensionCutOff"s, tension_cutoff);
        mTensionCutOff = std::make_optional(tension_cutoff);
    }
    rSerializer.load("SavedKappaOfCoulombYieldSurface"s, mSavedKappaOfCoulombYieldSurface);
    rSerializer.load("AbsoluteYieldFunctionValueTolerance"s, mAbsoluteYieldFunctionValueTolerance);
    rSerializer.load("MaxNumberOfPlasticIterations"s, mMaxNumberOfPlasticIterations);
    int plasticity_status;
    rSerializer.load("PlasticityStatus"s, plasticity_status);
    mPlasticityStatus = static_cast<PlasticityStatus>(plasticity_status);
}

} // namespace Kratos
