// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/cam_clay_law.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/constitutive_law_utilities.h"
#include "geo_mechanics_application_constants.h"
#include "geo_mechanics_application_variables.h"
#include "includes/mat_variables.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace Kratos::Geo
{
namespace
{

const ConstitutiveLawDimension& dimension(CamClayLaw::Kinematics Formulation)
{
    // The axisymmetric element supplies hoop strain in the out-of-plane slot.
    static const PlaneStrain      two_dimensional;
    static const ThreeDimensional three_dimensional;
    if (Formulation == CamClayLaw::Kinematics::ThreeDimensional) return three_dimensional;
    return two_dimensional;
}

constexpr double      state_version     = 1.;
constexpr std::size_t state_header_size = 4;

} // namespace

CamClayLaw::CamClayLaw(CamClay::Surface YieldSurface, Kinematics Formulation)
    : mSurface(YieldSurface), mKinematics(Formulation)
{
}

ConstitutiveLaw::Pointer CamClayLaw::Clone() const
{
    return Kratos::make_shared<CamClayLaw>(*this);
}

SizeType CamClayLaw::GetStrainSize() const { return dimension(mKinematics).GetStrainSize(); }

SizeType CamClayLaw::WorkingSpaceDimension() { return dimension(mKinematics).GetDimension(); }

std::string CamClayLaw::Info() const
{
    return mSurface == CamClay::Surface::Original ? "Original Cam Clay" : "Modified Cam Clay";
}

void CamClayLaw::GetLawFeatures(Features& rFeatures)
{
    auto options = Flags{};
    options.Set(mKinematics == Kinematics::Axisymmetric ? AXISYMMETRIC_LAW
                                                        : dimension(mKinematics).GetSpatialType());
    options.Set(INFINITESIMAL_STRAINS);
    options.Set(ISOTROPIC);
    rFeatures.SetOptions(options);
    rFeatures.SetStrainMeasure(StrainMeasure_Infinitesimal);
    rFeatures.SetStrainSize(GetStrainSize());
    rFeatures.SetSpaceDimension(WorkingSpaceDimension());
}

Vector CamClayLaw::Expand(const Vector& rVector) const
{
    KRATOS_ERROR_IF(rVector.size() != GetStrainSize())
        << Info() << " expected " << GetStrainSize() << " components.\n";
    Vector expanded = ZeroVector(VOIGT_SIZE_3D);
    std::copy(rVector.begin(), rVector.end(), expanded.begin());
    return expanded;
}

int CamClayLaw::Check(const Properties& rProperties, const GeometryType& rGeometry, const ProcessInfo& rProcessInfo) const
{
    KRATOS_ERROR_IF(rProperties.Has(USE_HENCKY_STRAIN) && rProperties[USE_HENCKY_STRAIN])
        << Info() << " requires infinitesimal strains.\n";
    KRATOS_ERROR_IF(rProperties.Has(GEO_DRAINAGE_TYPE) && GeoMechanicsConstitutiveLawUtilities::IsUndrained(rProperties))
        << Info() << " is an effective-stress law. Use FULLY_COUPLED with sealed boundaries for an undrained test.\n";
    const CamClay         point(rProperties, mSurface);
    const CheckProperties check(rProperties, "property", CheckProperties::Bounds::AllExclusive);
    check.Check(PRE_CONSOLIDATION_STRESS, std::numeric_limits<double>::infinity());
    if (rProperties.Has(INITIAL_STRESS_VECTOR)) {
        point.CheckState({Expand(rProperties[INITIAL_STRESS_VECTOR]), rProperties[PRE_CONSOLIDATION_STRESS]});
    }
    return ConstitutiveLaw::Check(rProperties, rGeometry, rProcessInfo);
}

void CamClayLaw::InitializeMaterialResponseCauchy(Parameters& rValues)
{
    if (!mFinalizedStrain.empty()) return;
    const auto& r_properties = rValues.GetMaterialProperties();
    const auto& r_strain     = rValues.GetStrainVector();
    KRATOS_ERROR_IF(r_strain.size() != GetStrainSize()) << Info() << " received an incompatible initial strain.\n";
    auto        state      = mCommitted;
    const auto& r_stress   = rValues.GetStressVector();
    const bool  has_stress = norm_2(r_stress) > 0.;
    if (state.Stress.empty()) {
        const auto use_card = r_properties.Has(INITIAL_STRESS_VECTOR) && !has_stress;
        KRATOS_ERROR_IF_NOT(r_properties.Has(PRE_CONSOLIDATION_STRESS))
            << "Missing PRE_CONSOLIDATION_STRESS.\n";
        state = {Expand(use_card ? r_properties[INITIAL_STRESS_VECTOR] : r_stress),
                 r_properties[PRE_CONSOLIDATION_STRESS]};
    } else if (has_stress) {
        // A K0 procedure can replace the element stress between stages.
        // Keep the imported preconsolidation pressure.
        state.Stress = Expand(r_stress);
    }
    CamClay(r_properties, mSurface).CheckState(state);
    mCommitted = std::move(state);
    // GeoMechanics resets the stage displacements independently of stress history.
    mFinalizedStrain          = r_strain;
    rValues.GetStressVector() = subrange(mCommitted.Stress, 0, GetStrainSize());
}

CamClay::Response CamClayLaw::Trial(Parameters& rValues) const
{
    KRATOS_ERROR_IF(mFinalizedStrain.empty()) << Info() << " requires initialization.\n";
    const auto& r_strain = rValues.GetStrainVector();
    KRATOS_ERROR_IF(r_strain.size() != GetStrainSize()) << Info() << " received an incompatible strain.\n";
    return CamClay(rValues.GetMaterialProperties(), mSurface).Integrate(mCommitted, Expand(r_strain - mFinalizedStrain));
}

void CamClayLaw::CalculateMaterialResponseCauchy(Parameters& rValues)
{
    const auto response = Trial(rValues);
    const auto size     = GetStrainSize();
    if (rValues.GetOptions().Is(COMPUTE_STRESS)) {
        rValues.GetStressVector() = subrange(response.UpdatedState.Stress, 0, size);
    }
    if (rValues.GetOptions().Is(COMPUTE_CONSTITUTIVE_TENSOR)) {
        rValues.GetConstitutiveMatrix() = subrange(response.Tangent, 0, size, 0, size);
    }
}

void CamClayLaw::FinalizeMaterialResponseCauchy(Parameters& rValues)
{
    // A different line-search trial may have been evaluated last.
    mCommitted       = Trial(rValues).UpdatedState;
    mFinalizedStrain = rValues.GetStrainVector();
}

void CamClayLaw::ResetMaterial(const Properties&, const GeometryType&, const Vector&)
{
    mCommitted       = {};
    mFinalizedStrain = Vector{};
}

bool CamClayLaw::Has(const Variable<double>& rVariable)
{
    return rVariable == GEO_PRECONSOLIDATION_STRESS;
}

bool CamClayLaw::Has(const Variable<Vector>& rVariable)
{
    return rVariable == STATE_VARIABLES || rVariable == CAUCHY_STRESS_VECTOR;
}

double& CamClayLaw::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (rVariable == GEO_PRECONSOLIDATION_STRESS) rValue = mCommitted.PreconsolidationPressure;
    return rValue;
}

Vector& CamClayLaw::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    if (!Has(rVariable)) return ConstitutiveLaw::GetValue(rVariable, rValue);
    KRATOS_ERROR_IF(mCommitted.Stress.empty()) << Info() << " has no committed stress.\n";
    if (rVariable == CAUCHY_STRESS_VECTOR) {
        rValue = subrange(mCommitted.Stress, 0, GetStrainSize());
    } else {
        rValue.resize(state_header_size + GetStrainSize(), false);
        rValue[0] = state_version;
        rValue[1] = static_cast<int>(mSurface);
        rValue[2] = static_cast<int>(mKinematics);
        rValue[3] = mCommitted.PreconsolidationPressure;
        subrange(rValue, state_header_size, rValue.size()) = subrange(mCommitted.Stress, 0, GetStrainSize());
    }
    return rValue;
}

void CamClayLaw::SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rProcessInfo)
{
    if (rVariable != STATE_VARIABLES)
        return ConstitutiveLaw::SetValue(rVariable, rValue, rProcessInfo);
    // UPwBaseElement supplies an empty vector during first initialization.
    if (rValue.empty()) return;
    KRATOS_ERROR_IF_NOT(mFinalizedStrain.empty() && rValue.size() == state_header_size + GetStrainSize() &&
                        rValue[0] == state_version && rValue[1] == static_cast<int>(mSurface) &&
                        rValue[2] == static_cast<int>(mKinematics) && rValue[3] > 0. &&
                        std::all_of(rValue.begin(), rValue.end(), [](double x) {
        return std::isfinite(x);
    })) << "Incompatible Cam Clay state. Check law, dimension and history.\n";
    mCommitted = {Expand(subrange(rValue, state_header_size, rValue.size())), rValue[3]};
}

void CamClayLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.save("Surface", static_cast<int>(mSurface));
    rSerializer.save("Kinematics", static_cast<int>(mKinematics));
    rSerializer.save("CommittedStress", mCommitted.Stress);
    rSerializer.save("PreconsolidationPressure", mCommitted.PreconsolidationPressure);
    rSerializer.save("FinalizedStrain", mFinalizedStrain);
}

void CamClayLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    int surface    = 0;
    int kinematics = 0;
    rSerializer.load("Surface", surface);
    rSerializer.load("Kinematics", kinematics);
    mSurface    = static_cast<CamClay::Surface>(surface);
    mKinematics = static_cast<Kinematics>(kinematics);
    rSerializer.load("CommittedStress", mCommitted.Stress);
    rSerializer.load("PreconsolidationPressure", mCommitted.PreconsolidationPressure);
    rSerializer.load("FinalizedStrain", mFinalizedStrain);
}

} // namespace Kratos::Geo
