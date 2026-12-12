// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "hardening_soil_material.h"

#include "custom_constitutive/constitutive_law_dimension.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/constitutive_law_utilities.h"
#include "custom_utilities/stress_strain_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "utilities/math_utils.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace Kratos
{
HardeningSoilMaterial::HardeningSoilMaterial(const Properties& rMaterialProperties)
{
    KRATOS_TRY

    using enum CheckProperties::Bounds;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const auto       check    = CheckProperties{rMaterialProperties, "property", AllExclusive};
    check.Check(GEO_HS_E50_REF, infinity);
    check.Check(GEO_HS_EOED_REF, infinity);
    check.Check(GEO_HS_EUR_REF, 2.0 * rMaterialProperties[GEO_HS_E50_REF], infinity);
    check.Check(GEO_PRESSURE_REFERENCE, infinity);
    check.Check(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -infinity, 0.0);
    check.SingleUseBounds(ExclusiveLowerAndInclusiveUpper).Check(GEO_STRESS_DEPENDENCY_EXPONENT, 1.0);
    check.Check(POISSON_UNLOADING_RELOADING, -1.0, 0.5);
    check.Check(K0_NC, 1.0);
    check.SingleUseBounds(InclusiveLowerAndExclusiveUpper).Check(GEO_COHESION, infinity);
    check.Check(GEO_FRICTION_ANGLE, 90.0);
    check.SingleUseBounds(ExclusiveLowerAndInclusiveUpper).Check(GEO_DILATANCY_ANGLE, -90.0, rMaterialProperties[GEO_FRICTION_ANGLE]);
    check.Check(GEO_HS_FAILURE_RATIO, 1.0);
    if (rMaterialProperties.Has(GEO_PRECONSOLIDATION_STRESS)) {
        check.Check(GEO_PRECONSOLIDATION_STRESS, infinity);
    }
    if (rMaterialProperties.Has(GEO_HS_INITIAL_VOID_RATIO) || rMaterialProperties.Has(GEO_HS_CRITICAL_VOID_RATIO)) {
        check.Check(GEO_HS_CRITICAL_VOID_RATIO, infinity);
        check.SingleUseBounds(ExclusiveLowerAndInclusiveUpper)
            .Check(GEO_HS_INITIAL_VOID_RATIO, rMaterialProperties[GEO_HS_CRITICAL_VOID_RATIO]);
    }

    mE50Ref            = rMaterialProperties[GEO_HS_E50_REF];
    mEurRef            = rMaterialProperties[GEO_HS_EUR_REF];
    mPoissonRatio      = rMaterialProperties[POISSON_UNLOADING_RELOADING];
    mReferencePressure = rMaterialProperties[GEO_PRESSURE_REFERENCE];
    mPressureFloor     = -rMaterialProperties[GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS];
    mExponent          = rMaterialProperties[GEO_STRESS_DEPENDENCY_EXPONENT];
    const double phi = GeoMechanicsConstitutiveLawUtilities::GetFrictionAngleInRadians(rMaterialProperties);
    mShift = rMaterialProperties[GEO_COHESION] / std::tan(phi);
    KRATOS_ERROR_IF_NOT(std::sin(phi) < 1.0 && std::isfinite(mReferencePressure + mShift))
        << "Singular GEO_FRICTION_ANGLE or cohesion shift in property with Id "
        << rMaterialProperties.Id();
    KRATOS_ERROR_IF_NOT(E50(0.) > 0.0 && std::isfinite(Eur(0.)))
        << "Invalid stiffness at GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS in property with Id "
        << rMaterialProperties.Id();

    mFailureRatio = rMaterialProperties[GEO_HS_FAILURE_RATIO];
    mSinPhi       = std::sin(phi);
    mSinPsi = std::sin(MathUtils<>::DegreesToRadians(rMaterialProperties[GEO_DILATANCY_ANGLE]));
    mSinPhiCritical = (mSinPhi - mSinPsi) / (1.0 - mSinPhi * mSinPsi);
    KRATOS_ERROR_IF_NOT(mSinPhiCritical < 1.0)
        << "Singular GEO_DILATANCY_ANGLE in property with Id " << rMaterialProperties.Id();

    KRATOS_CATCH("")
}

HardeningSoilMaterial::PrincipalVector HardeningSoilMaterial::PrincipalStresses(const Vector& rKratosStress)
{
    KRATOS_ERROR_IF(rKratosStress.size() != 4 && rKratosStress.size() != 6)
        << "Hardening Soil expects 4 or 6 stress components, got " << rKratosStress.size();
    // Negate before sorting. The smallest compressive stress sets the stiffness.
    return StressStrainUtilities::CalculatePrincipalStressesAndRotationMatrix(-rKratosStress).first.Values();
}

double HardeningSoilMaterial::PressureFactor(double Pressure) const
{
    return std::pow((Pressure + mShift) / (mReferencePressure + mShift), mExponent);
}

double HardeningSoilMaterial::E50(double Confinement) const
{
    return mE50Ref * PressureFactor(std::max(Confinement, mPressureFloor));
}

double HardeningSoilMaterial::Eur(double Confinement) const
{
    return mEurRef * PressureFactor(std::max(Confinement, mPressureFloor));
}

// Integral of 1/L(p). log1p and expm1 also handle close pressures and exponents near one.
double HardeningSoilMaterial::IntegratedCompliance(double LowerPressure, double UpperPressure) const
{
    const double lower     = LowerPressure + mShift;
    const double exponent  = 1.0 - mExponent;
    const double log_ratio = std::log1p((UpperPressure - LowerPressure) / lower);
    return lower / PressureFactor(LowerPressure) *
           (exponent == 0.0 ? log_ratio : std::expm1(exponent * log_ratio) / exponent);
}

double HardeningSoilMaterial::MeanEur(double InitialConfinement, double FinalConfinement) const
{
    const auto [lower, upper] = std::minmax(InitialConfinement, FinalConfinement);
    if (lower == upper || upper <= mPressureFloor) return Eur(lower);

    const double start = std::max(lower, mPressureFloor);
    const double integral = (start - lower) / PressureFactor(start) + IntegratedCompliance(start, upper);
    return mEurRef * (upper - lower) / integral;
}

Matrix HardeningSoilMaterial::ElasticMatrix(double Confinement, const ConstitutiveLawDimension& rDimension) const
{
    return GeoMechanicsConstitutiveLawUtilities::MakeContinuumElasticConstitutiveTensor(
        Eur(Confinement), mPoissonRatio, rDimension.GetStrainSize(), rDimension.GetNumberOfNormalComponents());
}

HardeningSoilMaterial::PrincipalVector HardeningSoilMaterial::ShearResponse::FlowDirection() const
{
    PrincipalVector result = ZeroVector(3);
    result[0]              = 0.5 * (1.0 - mDilatancy);
    result[2]              = -0.5 * (1.0 + mDilatancy);
    return result;
}

double HardeningSoilMaterial::FailureDeviator(double MinorStress) const
{
    // The stiffness floor must not increase the Mohr-Coulomb strength.
    return 2.0 * mSinPhi / (1.0 - mSinPhi) * (MinorStress + mShift);
}

HardeningSoilMaterial::ShearResponse HardeningSoilMaterial::CalculateShear(double MajorStress,
                                                                           double MinorStress,
                                                                           bool   AtCutOff) const
{
    auto         response = ShearResponse{};
    const double strength = FailureDeviator(MinorStress);
    if (strength <= 0.0) return response;

    // Evaluate only the bounded branch, even if the elastic trial crossed the asymptote.
    const double q           = std::min(MajorStress - MinorStress, strength);
    const double denominator = 1.0 - mFailureRatio * (q / strength);
    const double compliance  = 1.0 / PressureFactor(std::max(MinorStress, mPressureFloor));
    const double hyperbolic  = (2.0 - mFailureRatio) * compliance / (mE50Ref * denominator);
    const double elastic     = 2.0 * compliance / mEurRef;
    response.mHardening      = q * (hyperbolic - elastic);

    // Euler's identity in (q, s3+a), with degree 1-m above the stiffness floor.
    const double shifted = MinorStress + mShift;
    const double degree  = MinorStress > mPressureFloor ? 1.0 - mExponent : 1.0;
    if (q == strength) {
        // Only the minor stress can change the peak value. Extra slip is perfectly plastic.
        response.mHardeningGradient[2] = degree * response.mHardening / shifted;
        response.mDilatancy            = AtCutOff ? 0.0 : mSinPsi;
        return response;
    }
    const double derivative        = hyperbolic / denominator - elastic;
    response.mHardeningGradient[0] = derivative;
    response.mHardeningGradient[2] = (degree * response.mHardening - q * derivative) / shifted - derivative;

    const double sum       = q + 2.0 * shifted;
    const double mobilized = q / sum;
    // PLAXIS 2D 2024.1, Eq. 148. The cutoff suppresses the shear volume increment.
    if (!AtCutOff && mobilized >= 0.75 * mSinPhi) {
        if (mSinPsi <= 0.0) {
            response.mDilatancy = mSinPsi;
        } else if (mobilized > mSinPhiCritical) {
            const double factor = 1.0 - mobilized * mSinPhiCritical;
            response.mDilatancy = (mobilized - mSinPhiCritical) / factor;
            const double slope = (1.0 - mSinPhiCritical * mSinPhiCritical) / (factor * factor * sum);
            response.mDilatancyGradient[0] = slope * (1.0 - mobilized);
            response.mDilatancyGradient[2] = -slope * (1.0 + mobilized);
        }
    }
    return response;
}
} // namespace Kratos
