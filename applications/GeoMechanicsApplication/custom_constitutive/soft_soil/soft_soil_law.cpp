// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt

#include "soft_soil_law.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_utilities/constitutive_law_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/mat_variables.h"
#include "utilities/math_utils.h"
#include <algorithm>
#include <cmath>

namespace Kratos
{
namespace
{
using Geo::SoftSoil::Material;
using Geo::SoftSoil::Model;

const ConstitutiveLawDimension& dimension(SoftSoilLaw::Dimension Space)
{
    static const ThreeDimensional three_d;
    static const PlaneStrain      plane;
    if (Space == SoftSoilLaw::Dimension::ThreeD) return three_d;
    return plane; // Axisymmetry uses the same four entries, with hoop strain in slot 2.
}

double read(const Properties& rProperties, const Variable<double>& rVariable)
{
    KRATOS_ERROR_IF_NOT(rProperties.Has(rVariable) && std::isfinite(rProperties[rVariable]))
        << "Soft Soil requires a finite " << rVariable.Name() << ".\n";
    return rProperties[rVariable];
}

double cap_slope_squared(const Properties& rProperties, double Ratio, double Nu)
{
    KRATOS_ERROR_IF(rProperties.Has(K0_NC) == rProperties.Has(GEO_COMPRESSION_CAP_SIZE))
        << "Specify exactly one of K0_NC and GEO_COMPRESSION_CAP_SIZE (M).\n";
    if (rProperties.Has(GEO_COMPRESSION_CAP_SIZE)) {
        const double m = read(rProperties, GEO_COMPRESSION_CAP_SIZE);
        KRATOS_ERROR_IF(m <= 0.) << "M must be positive.\n";
        return m * m;
    }
    // Brinkgreve (1994), Eq. 4.26, written in terms of the NC stress ratio.
    const double k     = read(rProperties, K0_NC);
    const double eta   = 3. * (1. - k) / (1. + 2. * k);
    const double shear = 2. * Ratio / 3. - 2. * eta * (1. + Nu) / (9. * (1. - 2. * Nu));
    KRATOS_ERROR_IF(k <= 0. || k >= 1. || shear <= 0.) << "Invalid K0_NC for Soft Soil.\n";
    return eta * eta + 2. * eta * (Ratio - 1.) / shear;
}

Material material(const Properties& rProperties, Model Type)
{
    const double kappa  = read(rProperties, GEO_MODIFIED_SWELLING_INDEX);
    const double lambda = read(rProperties, GEO_MODIFIED_COMPRESSION_INDEX);
    const double nu     = read(rProperties, POISSON_RATIO);
    const double phi    = read(rProperties, GEO_FRICTION_ANGLE);
    const double psi    = read(rProperties, GEO_DILATANCY_ANGLE);
    const double c      = read(rProperties, GEO_COHESION);
    KRATOS_ERROR_IF(kappa <= 0. || lambda <= kappa || nu <= -1. || nu >= 0.5)
        << "Soft Soil requires lambda* > kappa* > 0 and -1 < POISSON_RATIO < 0.5.\n";
    KRATOS_ERROR_IF(phi <= 0. || phi >= 90. || psi < 0. || psi > phi || c < 0.)
        << "Soft Soil requires 0 < phi < 90, 0 <= psi <= phi and non-negative cohesion.\n";
    const double angle = GeoMechanicsConstitutiveLawUtilities::GetFrictionAngleInRadians(rProperties);
    const double f     = std::sin(angle);
    const double m2    = cap_slope_squared(rProperties, lambda / kappa, nu);
    const double shift = c / std::tan(angle);
    KRATOS_ERROR_IF(!std::isfinite(shift)) << "Invalid Soft Soil pressure shift.\n";
    const double mc = 6. * f / (3. - f);
    KRATOS_ERROR_IF(!std::isfinite(m2) || m2 <= mc * mc)
        << "Soft Soil requires M = " << std::sqrt(m2) << " above the Mohr-Coulomb compression slope 6 sin(phi) / (3 - sin(phi)) = "
        << mc << ". Supply a larger GEO_COMPRESSION_CAP_SIZE, or replace it by K0_NC to derive M. "
        << "If K0_NC is already given, reduce it.\n";
    double mu  = 0.;
    double tau = 0.;
    if (Type == Model::Creep) {
        mu  = read(rProperties, GEO_MODIFIED_CREEP_INDEX);
        tau = read(rProperties, GEO_CREEP_REFERENCE_TIME);
        KRATOS_ERROR_IF(mu <= 0. || tau <= 0. || !std::isfinite((lambda - kappa) / mu))
            << "SSC creep index and reference time must be positive.\n";
    } else {
        KRATOS_ERROR_IF(rProperties.Has(GEO_MODIFIED_CREEP_INDEX) || rProperties.Has(GEO_CREEP_REFERENCE_TIME))
            << "Creep properties are only valid for SSC.\n";
    }
    const int limit =
        rProperties.Has(GEO_MAX_NUMBER_OF_SUB_STEPS) ? rProperties[GEO_MAX_NUMBER_OF_SUB_STEPS] : 256;
    KRATOS_ERROR_IF(limit < 1) << "GEO_MAX_NUMBER_OF_SUB_STEPS must be positive.\n";
    return {Type,  kappa, lambda, nu,  f,    std::sin(MathUtils<>::DegreesToRadians(psi)),
            shift, m2,    mu,     tau, limit};
}

void check_history(const Properties& rProperties, std::size_t Size)
{
    const bool ocr = rProperties.Has(OCR);
    const bool pop = rProperties.Has(POP);
    const bool pc  = rProperties.Has(GEO_PRECONSOLIDATION_STRESS);
    KRATOS_ERROR_IF(ocr + pop + pc > 1) << "Conflicting Soft Soil history inputs.\n";
    if (ocr || pop) {
        KRATOS_ERROR_IF(!rProperties.Has(K0_NC) || !rProperties.Has(K0_MAIN_DIRECTION) ||
                        rProperties[K0_MAIN_DIRECTION] < 0 || rProperties[K0_MAIN_DIRECTION] > 2)
            << "Vertical OCR or POP requires K0_NC and a K0_MAIN_DIRECTION in [0,2].\n";
        KRATOS_ERROR_IF((ocr && read(rProperties, OCR) < 1.) || (pop && read(rProperties, POP) < 0.))
            << "Soft Soil requires OCR >= 1 and POP >= 0.\n";
    }
    KRATOS_ERROR_IF(pc && read(rProperties, GEO_PRECONSOLIDATION_STRESS) <= 0.)
        << "Initial generalized preconsolidation pressure must be positive.\n";
    KRATOS_ERROR_IF(rProperties.Has(INITIAL_STRESS_VECTOR) && rProperties[INITIAL_STRESS_VECTOR].size() != Size)
        << "Incorrect INITIAL_STRESS_VECTOR size for Soft Soil.\n";
}

double initial_pressure(const Properties& rProperties, const Material& rMat, const Vector& rStress, double Equivalent)
{
    if (rProperties.Has(GEO_PRECONSOLIDATION_STRESS))
        return rProperties[GEO_PRECONSOLIDATION_STRESS];
    if (!rProperties.Has(OCR) && !rProperties.Has(POP)) return Equivalent;
    const double vertical = -rStress[rProperties[K0_MAIN_DIRECTION]];
    KRATOS_ERROR_IF(vertical <= 0.) << "OCR or POP requires vertical compression.\n";
    const double maximum = rProperties.Has(OCR) ? vertical * rProperties[OCR] : vertical + rProperties[POP];
    const double k       = rProperties[K0_NC];
    const double shifted = maximum * (1. + 2. * k) / 3. + rMat.Shift;
    const double q       = maximum * (1. - k);
    return shifted + q * q / (rMat.M2 * shifted);
}
} // namespace

SoftSoilLaw::SoftSoilLaw(Model Type, Dimension Space) : mModel(Type), mDimension(Space) {}

ConstitutiveLaw::Pointer SoftSoilLaw::Clone() const
{
    return Kratos::make_shared<SoftSoilLaw>(*this);
}

std::string SoftSoilLaw::Info() const
{
    const std::string family = mModel == Model::Creep ? "GeoSoftSoilCreepLaw" : "GeoSoftSoilLaw";
    if (mDimension == Dimension::Axisymmetric) return family + "Axisymmetric";
    return family + (mDimension == Dimension::ThreeD ? "3D" : "PlaneStrain");
}

SizeType SoftSoilLaw::WorkingSpaceDimension() { return dimension(mDimension).GetDimension(); }

SizeType SoftSoilLaw::GetStrainSize() const { return dimension(mDimension).GetStrainSize(); }

void SoftSoilLaw::GetLawFeatures(Features& rFeatures)
{
    Flags flags;
    flags.Set(mDimension == Dimension::Axisymmetric ? AXISYMMETRIC_LAW : dimension(mDimension).GetSpatialType());
    flags.Set(INFINITESIMAL_STRAINS);
    flags.Set(ISOTROPIC);
    rFeatures.SetOptions(flags);
    rFeatures.SetStrainMeasure(GetStrainMeasure());
    rFeatures.SetStrainSize(GetStrainSize());
    rFeatures.SetSpaceDimension(WorkingSpaceDimension());
}

int SoftSoilLaw::Check(const Properties& rProperties, const GeometryType&, const ProcessInfo&) const
{
    material(rProperties, mModel);
    check_history(rProperties, GetStrainSize());
    return 0;
}

void SoftSoilLaw::ResetMaterial(const Properties&, const GeometryType&, const Vector&)
{
    mState.resize(0, false);
    mStress.resize(0, false);
    mStrain.resize(0, false);
}

void SoftSoilLaw::InitializeMaterialResponseCauchy(Parameters& rValues)
{
    if (!mStress.empty()) return;
    KRATOS_ERROR_IF(!rValues.IsSetMaterialProperties() || !rValues.IsSetStressVector() || !rValues.IsSetStrainVector())
        << "Missing Soft Soil initialization data.\n";
    const auto& r_properties = rValues.GetMaterialProperties();
    const auto  data         = material(r_properties, mModel);
    check_history(r_properties, GetStrainSize());
    Vector stress = rValues.GetStressVector();
    KRATOS_ERROR_IF(stress.size() != GetStrainSize() || rValues.GetStrainVector().size() != GetStrainSize())
        << "Incorrect Soft Soil initial stress or strain size.\n";
    const auto& r_strain = rValues.GetStrainVector();
    KRATOS_ERROR_IF_NOT(std::all_of(r_strain.begin(), r_strain.end(), [](double x) {
        return std::isfinite(x);
    })) << "Non-finite initial Soft Soil strain.\n";
    if (mState.empty() && r_properties.Has(INITIAL_STRESS_VECTOR) &&
        std::all_of(stress.begin(), stress.end(), [](double x) { return x == 0.; }))
        stress = r_properties[INITIAL_STRESS_VECTOR];
    const double equivalent = Geo::SoftSoil::EquivalentPressure(data, stress);
    const double pc = mState.empty() ? initial_pressure(r_properties, data, stress, equivalent) : mState[0];
    KRATOS_ERROR_IF(!std::isfinite(pc) || !std::isfinite(equivalent) || (mModel == Model::RateIndependent && equivalent > pc * (1. + 1.e-10)))
        << "Initial stress outside the Soft Soil compression cap.\n";
    if (mState.empty()) {
        mState    = ZeroVector(mModel == Model::Creep ? 3 : 2);
        mState[0] = pc;
    }
    mStress                   = stress;
    mStrain                   = rValues.GetStrainVector();
    rValues.GetStressVector() = mStress;
}

void SoftSoilLaw::CalculateMaterialResponseCauchy(Parameters& rValues) { Update(rValues, false); }

void SoftSoilLaw::FinalizeMaterialResponseCauchy(Parameters& rValues) { Update(rValues, true); }

void SoftSoilLaw::Update(Parameters& rValues, bool Commit)
{
    KRATOS_ERROR_IF(mStress.empty() || !rValues.IsSetMaterialProperties() ||
                    !rValues.IsSetStrainVector() || rValues.GetStrainVector().size() != GetStrainSize())
        << "Initialize Soft Soil with matching stress and strain vectors first.\n";
    const auto data = material(rValues.GetMaterialProperties(), mModel);
    double     dt   = 0.;
    if (mModel == Model::Creep) {
        KRATOS_ERROR_IF(!rValues.IsSetProcessInfo() || !rValues.GetProcessInfo().Has(DELTA_TIME))
            << "SSC requires DELTA_TIME.\n";
        dt = rValues.GetProcessInfo()[DELTA_TIME];
        KRATOS_ERROR_IF(dt < 0. || !std::isfinite(mState[2] + dt)) << "Invalid SSC DELTA_TIME.\n";
    }
    const bool tangent = !Commit && rValues.GetOptions().Is(COMPUTE_CONSTITUTIVE_TENSOR);
    const bool stress  = rValues.GetOptions().Is(COMPUTE_STRESS);
    KRATOS_ERROR_IF((tangent && !rValues.IsSetConstitutiveMatrix()) || (stress && !rValues.IsSetStressVector()))
        << "Missing requested Soft Soil output.\n";
    const auto result = Geo::SoftSoil::Integrate(data, mStress, rValues.GetStrainVector() - mStrain,
                                                 mState[0], dt, tangent);
    const double pc   = mState[0] * std::exp(result.Compaction / (data.Lambda - data.Kappa));
    KRATOS_ERROR_IF(!std::isfinite(pc) || !std::isfinite(mState[1] + result.Compaction))
        << "Non-finite Soft Soil hardening state.\n";
    if (tangent) rValues.GetConstitutiveMatrix() = result.Tangent;
    if (stress) rValues.GetStressVector() = result.Stress;
    if (Commit) {
        mState[0] = pc;
        mState[1] += result.Compaction;
        if (mModel == Model::Creep) mState[2] += dt;
        mStrain = rValues.GetStrainVector();
        mStress = result.Stress;
    }
}

bool SoftSoilLaw::Has(const Variable<Vector>& rVariable)
{
    return rVariable == STATE_VARIABLES || rVariable == CAUCHY_STRESS_VECTOR;
}

bool SoftSoilLaw::Has(const Variable<double>& rVariable)
{
    return rVariable == GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE ||
           (mModel == Model::Creep ? (rVariable == GEO_CREEP_TIME || rVariable == GEO_VOLUMETRIC_CREEP_STRAIN)
                                   : rVariable == GEO_VOLUMETRIC_CAP_STRAIN);
}

Vector& SoftSoilLaw::GetValue(const Variable<Vector>& rVariable, Vector& rValue)
{
    if (rVariable == STATE_VARIABLES) rValue = mState;
    else if (rVariable == CAUCHY_STRESS_VECTOR) rValue = mStress;
    else return ConstitutiveLaw::GetValue(rVariable, rValue);
    return rValue;
}

double& SoftSoilLaw::GetValue(const Variable<double>& rVariable, double& rValue)
{
    if (!Has(rVariable)) return ConstitutiveLaw::GetValue(rVariable, rValue);
    KRATOS_ERROR_IF(mState.empty()) << "Soft Soil has no initialized state.\n";
    if (rVariable == GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE) rValue = mState[0];
    else if (rVariable == GEO_CREEP_TIME) rValue = mState[2];
    else rValue = mState[1];
    return rValue;
}

void SoftSoilLaw::SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rInfo)
{
    if (rVariable != STATE_VARIABLES) {
        ConstitutiveLaw::SetValue(rVariable, rValue, rInfo);
        return;
    }
    // UPwBaseElement recreates the law at a stage transition and passes an empty
    // state on first activation. The stress and stage strain follow separately.
    if (rValue.empty()) return;
    KRATOS_ERROR_IF(!mStress.empty() || rValue.size() != (mModel == Model::Creep ? 3u : 2u) ||
                    rValue[0] <= 0. || !std::all_of(rValue.begin(), rValue.end(), [](double x) {
        return std::isfinite(x) && x >= 0.;
    })) << "Invalid Soft Soil stage history.\n";
    mState = rValue;
}

void SoftSoilLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.save("Model", static_cast<int>(mModel));
    rSerializer.save("Dimension", static_cast<int>(mDimension));
    rSerializer.save("Stress", mStress);
    rSerializer.save("Strain", mStrain);
    rSerializer.save("State", mState);
}

void SoftSoilLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    int model = 0;
    int space = 0;
    rSerializer.load("Model", model);
    rSerializer.load("Dimension", space);
    mModel     = static_cast<Model>(model);
    mDimension = static_cast<Dimension>(space);
    rSerializer.load("Stress", mStress);
    rSerializer.load("Strain", mStrain);
    rSerializer.load("State", mState);
}

} // namespace Kratos
