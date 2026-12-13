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
#include "custom_utilities/math_utilities.hpp"
#include "custom_utilities/stress_strain_utilities.h"
#include "geo_mechanics_application_constants.h"
#include "geo_mechanics_application_variables.h"
#include "utilities/math_utils.h"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace Kratos
{
namespace
{
using SoilMaterial  = HardeningSoilMaterial;
using LawUtilities  = GeoMechanicsConstitutiveLawUtilities;
using RefinedRate   = std::optional<SoilMaterial::ElasticRate>;
using Precise       = boost::multiprecision::cpp_bin_float_quad;
using PreciseTensor = BoundedMatrix<Precise, 3, 3>;

// At equality Eq. 148 selects the mobilized branch. Use the same roundoff
// allowance on the calibration ray and at the start of each stress update.
bool IsMobilized(double Deviator, double Minor, double Shift, double Threshold)
{
    constexpr double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
    const double     limit    = Threshold * (Deviator + 2.0 * (Minor + Shift));
    // Subtracting nearly equal principal stresses loses relative
    // accuracy in q. The cohesion shift enters only through the limit.
    const double scale = std::max({limit, std::abs(Minor), std::abs(Minor + Deviator)});
    return Deviator >= limit - roundoff * scale;
}

// Narrow only after shifting the close eigenvalues near zero and projecting
// onto the existing principal axes. The scaled residual can then be much
// smaller than double precision relative to the original stress.
bool DiagonalizeResidual(const PreciseTensor& rReduced, Vector& rResidual, Matrix& rRotation)
{
    auto local = Matrix(3, 3);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            local(i, j) = static_cast<double>(rReduced(i, j));
        }
    }
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    Matrix           values;
    if (!MathUtils<>::GaussSeidelEigenSystem(local, rRotation, values, epsilon * epsilon)) {
        return false;
    }
    rResidual = GeoMechanicsMathUtilities::DiagonalOfMatrixToVector(values);
    StressStrainUtilities::ReorderEigenValuesAndVectors(rResidual, rRotation);
    return true;
}
} // namespace

HardeningSoilMaterial::HardeningSoilMaterial(const Properties& rMaterialProperties)
{
    KRATOS_TRY

    using enum CheckProperties::Bounds;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const auto       check    = CheckProperties{rMaterialProperties, "property", AllExclusive};
    const auto       upper_inclusive = check.SingleUseBounds(ExclusiveLowerAndInclusiveUpper);
    check.Check(GEO_HS_E50_REF, infinity);
    check.Check(GEO_HS_EOED_REF, infinity);
    check.Check(GEO_HS_EUR_REF, 2.0 * rMaterialProperties[GEO_HS_E50_REF], infinity);
    check.Check(GEO_PRESSURE_REFERENCE, infinity);
    check.Check(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -infinity, 0.0);
    upper_inclusive.Check(GEO_STRESS_DEPENDENCY_EXPONENT, 1.0);
    check.Check(POISSON_UNLOADING_RELOADING, -1.0, 0.5);
    check.Check(K0_NC, 1.0);
    check.SingleUseBounds(InclusiveLowerAndExclusiveUpper).Check(GEO_COHESION, infinity);
    check.Check(GEO_FRICTION_ANGLE, 90.0);
    upper_inclusive.Check(GEO_DILATANCY_ANGLE, -90.0, rMaterialProperties[GEO_FRICTION_ANGLE]);
    check.Check(GEO_HS_FAILURE_RATIO, 1.0);
    if (rMaterialProperties.Has(GEO_PRECONSOLIDATION_STRESS)) {
        check.Check(GEO_PRECONSOLIDATION_STRESS, infinity);
    }
    const bool has_initial_void_ratio = rMaterialProperties.Has(GEO_HS_INITIAL_VOID_RATIO);
    if (has_initial_void_ratio || rMaterialProperties.Has(GEO_HS_CRITICAL_VOID_RATIO)) {
        check.Check(GEO_HS_CRITICAL_VOID_RATIO, infinity);
        const double critical = rMaterialProperties[GEO_HS_CRITICAL_VOID_RATIO];
        upper_inclusive.Check(GEO_HS_INITIAL_VOID_RATIO, critical);
    }

    mE50Ref            = rMaterialProperties[GEO_HS_E50_REF];
    mEurRef            = rMaterialProperties[GEO_HS_EUR_REF];
    mPoissonRatio      = rMaterialProperties[POISSON_UNLOADING_RELOADING];
    mReferencePressure = rMaterialProperties[GEO_PRESSURE_REFERENCE];
    mPressureFloor     = -rMaterialProperties[GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS];
    mExponent          = rMaterialProperties[GEO_STRESS_DEPENDENCY_EXPONENT];
    const double phi   = LawUtilities::GetFrictionAngleInRadians(rMaterialProperties);
    mShift             = rMaterialProperties[GEO_COHESION] / std::tan(phi);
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

    mPropertyId = rMaterialProperties.Id();
    mAlpha      = (3.0 + mSinPhi) / (3.0 - mSinPhi);
    if (rMaterialProperties.Has(GEO_PRECONSOLIDATION_STRESS)) {
        mPreconsolidationStress = rMaterialProperties[GEO_PRECONSOLIDATION_STRESS];
    }
    CalibrateCap(rMaterialProperties[K0_NC], rMaterialProperties[GEO_HS_EOED_REF]);

    KRATOS_CATCH("")
}

SoilMaterial::PrincipalSystem HardeningSoilMaterial::DecomposeStress(Vector KratosStress) const
{
    KRATOS_ERROR_IF(KratosStress.size() != 4 && KratosStress.size() != 6)
        << "Hardening Soil expects 4 or 6 stress components, got " << KratosStress.size();
    // The eigensolver uses an absolute tolerance. For a nonzero tensor,
    // scale the largest component into [1, 2) without rounding its significand.
    double magnitude = 0.0;
    for (const double component : KratosStress) {
        KRATOS_ERROR_IF_NOT(std::isfinite(component))
            << "Nonfinite stress in Hardening Soil property with Id " << mPropertyId;
        magnitude = std::max(magnitude, std::abs(component));
    }
    const double scale = magnitude > 0.0 ? std::scalbn(1.0, std::ilogb(magnitude)) : 1.0;
    // Negate before sorting. The smallest compressive stress sets the stiffness.
    KratosStress /= -scale;
    auto [principal, directions] =
        StressStrainUtilities::CalculatePrincipalStressesAndRotationMatrix(KratosStress);
    principal.Values() *= scale;
    for (const double value : principal.Values()) {
        KRATOS_ERROR_IF_NOT(std::isfinite(value))
            << "Nonfinite principal stress in Hardening Soil property with Id " << mPropertyId;
    }
    return {principal.Values(), std::move(directions)};
}

SoilMaterial::PrincipalVector HardeningSoilMaterial::PrincipalStresses(const Vector& rStress) const
{
    return DecomposeStress(rStress).first;
}

template <typename T>
T HardeningSoilMaterial::PressureFactor(T Pressure) const
{
    using std::pow;
    return pow((Pressure + mShift) / (T(mReferencePressure) + mShift), T(mExponent));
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
template <typename T>
T HardeningSoilMaterial::IntegratedCompliance(T LowerPressure, T UpperPressure) const
{
    using std::expm1;
    using std::log1p;
    const T lower    = LowerPressure + mShift;
    const T exponent = T(1) - mExponent;
    if (lower == 0.0) {
        KRATOS_ERROR_IF(exponent == 0.0)
            << "m=1 needs positive initial shifted pressure in property with Id " << mPropertyId;
        return (UpperPressure + mShift) / (exponent * PressureFactor(UpperPressure));
    }
    const T log_ratio = log1p((UpperPressure - LowerPressure) / lower);
    return lower / PressureFactor(LowerPressure) *
           (exponent == 0.0 ? log_ratio : expm1(exponent * log_ratio) / exponent);
}

template <typename T>
T HardeningSoilMaterial::CalculateMeanEur(T InitialPressure, T FinalPressure) const
{
    const auto [lower, upper] = std::minmax(InitialPressure, FinalPressure);
    const T start             = std::max(lower, T(mPressureFloor));
    if (lower == upper || upper <= mPressureFloor) return mEurRef * PressureFactor(start);

    const T below_floor = (start - lower) / PressureFactor(start);
    const T integral    = below_floor + IntegratedCompliance(start, upper);
    return mEurRef * (upper - lower) / integral;
}

double HardeningSoilMaterial::MeanEur(double InitialPressure, double FinalPressure) const
{
    return CalculateMeanEur(InitialPressure, FinalPressure);
}

// Derivative with respect to the end point. Interchange the arguments for
// the starting derivative since the integral mean is symmetric.
double HardeningSoilMaterial::MeanEurDerivative(double InitialPressure, double FinalPressure) const
{
    if (std::max(InitialPressure, FinalPressure) <= mPressureFloor) return 0.0;
    return MeanSlope(InitialPressure, FinalPressure, MeanEur(InitialPressure, FinalPressure));
}

template <typename T>
double HardeningSoilMaterial::MeanSlope(T InitialPressure, T FinalPressure, double Modulus) const
{
    if (std::max(InitialPressure, FinalPressure) <= mPressureFloor) return 0.0;
    const T difference = FinalPressure - InitialPressure;
    const T scale      = std::max(FinalPressure, T(mPressureFloor)) + mShift;
    using std::abs;
    if (abs(difference) > std::cbrt(std::numeric_limits<double>::epsilon()) * scale) {
        const double ratio = Modulus / Eur(static_cast<double>(FinalPressure));
        return Modulus * (1.0 - ratio) / static_cast<double>(difference);
    }

    // Expand the divided difference through the first power of the relative pressure change.
    // These are the first two moments of the pressure path clipped at the stiffness floor.
    T first  = 0.5;
    T second = 1.0 / 3.0;
    if (InitialPressure < mPressureFloor) {
        const T active = (FinalPressure - mPressureFloor) / difference;
        first          = active * (1.0 - 0.5 * active);
        second         = active * active * (1.0 - 2.0 * active / 3.0);
    } else if (FinalPressure < mPressureFloor) {
        const T active = (mPressureFloor - InitialPressure) / difference;
        first          = 0.5 * active * active;
        second         = active * active * active / 3.0;
    }
    const T slope = 0.5 * (mExponent + 1.0) * second - mExponent * first * first;
    return static_cast<double>(mExponent * Modulus / scale * (first + difference / scale * slope));
}

// The minor direction and the fraction above the stiffness floor can be
// sensitive to rounding of the trial stress and modulus. Refine the elastic
// tangent only, leaving the accepted branch and stress unchanged.
RefinedRate HardeningSoilMaterial::RefineElasticRate(const Vector&          rInitialStress,
                                                     const Matrix&          rOldAxes,
                                                     const Vector&          rIncrement,
                                                     const PrincipalVector& rStress,
                                                     const Matrix&          rAxes,
                                                     double                 Tolerance) const
{
    using std::abs;
    using Axis = BoundedVector<Precise, 3>;

    const auto valid_frame = [](const Matrix& rFrame) {
        return rFrame.size1() == STRESS_TENSOR_SIZE_3D && rFrame.size2() == STRESS_TENSOR_SIZE_3D;
    };
    const auto size      = rInitialStress.size();
    const bool continuum = size == VOIGT_SIZE_2D_PLANE_STRAIN || size == VOIGT_SIZE_3D;
    const bool frames    = valid_frame(rOldAxes) && valid_frame(rAxes);
    const bool vectors   = continuum && rIncrement.size() == size;
    KRATOS_ERROR_IF_NOT(vectors && frames && rStress.size() == STRESS_TENSOR_SIZE_3D)
        << "Invalid Hardening Soil elastic rate dimensions in property with Id " << mPropertyId;
    const double        scale   = norm_inf(rStress);
    const PreciseTensor initial = MathUtils<>::StressVectorToTensor(rInitialStress);
    // Keep U^T U rather than replacing it by I in the shifted projection.
    const auto project = [](const PreciseTensor& rA, const PreciseTensor& rU) -> PreciseTensor {
        const PreciseTensor partial = prod(rA, rU);
        return prod(trans(rU), partial);
    };
    Vector  residual;
    Matrix  rotation;
    Precise start = 0;
    if (const double old_scale = norm_inf(rInitialStress); old_scale > 0.) {
        // At a second close pair even the initial Rayleigh quotient needs
        // a correction to evaluate the mean modulus accurately.
        const PreciseTensor old_axes = rOldAxes;
        const PreciseTensor old      = project(-initial, old_axes);
        const PreciseTensor gram     = prod(trans(old_axes), old_axes);
        if (gram(2, 2) == 0.) return std::nullopt;
        start = old(2, 2) / gram(2, 2);
        if (!DiagonalizeResidual((old - start * gram) / old_scale, residual, rotation)) {
            return std::nullopt;
        }
        start = std::max(Precise{}, start + Precise(old_scale) * residual[2]);
    }
    if (scale == 0.) {
        // On complete elastic release only the incoming frame is defined.
        if (start == 0.) return std::nullopt;
        const auto   b0    = static_cast<double>(start);
        const double slope = MeanEurDerivative(b0, 0.);
        return ElasticRate{prod(rOldAxes, rotation), MeanEurDerivative(0., b0), slope};
    }

    PreciseTensor load   = MathUtils<>::StrainVectorToTensor(rIncrement);
    const Precise nu     = mPoissonRatio;
    const Precise volume = load(0, 0) + load(1, 1) + load(2, 2);
    for (std::size_t i = 0; i < 3; ++i) {
        load(i, i) += nu * volume / (1 - 2 * nu);
    }
    load /= 1 + nu;

    const PreciseTensor axes    = rAxes;
    const PreciseTensor base    = project(-initial, axes);
    const PreciseTensor loading = project(load, axes);
    const PreciseTensor metric  = prod(trans(axes), axes);

    // Newton on the least eigenvalue of S0 + E*(b) L - b I. The initial
    // pressure has already converged to the stress tolerance.
    Precise                b               = rStress[2];
    constexpr double       epsilon         = std::numeric_limits<double>::epsilon();
    constexpr unsigned int max_refinements = 6;
    for (unsigned int i = 0; i < max_refinements; ++i) {
        const auto          modulus = CalculateMeanEur(start, b);
        const PreciseTensor reduced = (base + modulus * loading - b * metric) / scale;
        if (!DiagonalizeResidual(reduced, residual, rotation)) return std::nullopt;
        const double mean  = static_cast<double>(modulus);
        const double slope = MeanSlope(start, b, mean);
        if (std::abs(residual[2]) <= epsilon * std::sqrt(epsilon)) {
            for (std::size_t j = 0; j < 3; ++j) {
                if (abs(b + scale * residual[j] - rStress[j]) > Tolerance) return std::nullopt;
            }
            return ElasticRate{prod(rAxes, rotation), MeanSlope(b, start, mean), slope};
        }
        const Axis    v          = column(rotation, 2);
        const Precise derivative = inner_prod(v, prod(metric - slope * loading, v));
        if (derivative <= 0) return std::nullopt;
        b += Precise(scale) * residual[2] / derivative;
        if (b <= 0 || abs(b - rStress[2]) > Tolerance) return std::nullopt;
    }
    return std::nullopt;
}

Matrix HardeningSoilMaterial::ElasticMatrix(double                          MinorPrincipalStress,
                                            const ConstitutiveLawDimension& rLawDimension) const
{
    return Eur(MinorPrincipalStress) * UnitStiffness(rLawDimension);
}

Matrix HardeningSoilMaterial::UnitStiffness(const ConstitutiveLawDimension& rLawDimension) const
{
    const auto size           = rLawDimension.GetStrainSize();
    const auto normals        = rLawDimension.GetNumberOfNormalComponents();
    const bool supported_size = size == VOIGT_SIZE_2D_PLANE_STRAIN || size == VOIGT_SIZE_3D;
    KRATOS_ERROR_IF_NOT(supported_size && normals == STRESS_TENSOR_SIZE_3D)
        << "Hardening Soil requires a four- or six-component continuum strain";
    return LawUtilities::MakeContinuumElasticConstitutiveTensor(1.0, mPoissonRatio, size, normals);
}

SoilMaterial::PrincipalVector HardeningSoilMaterial::ShearResponse::FlowDirection() const
{
    PrincipalVector result = ZeroVector(3);
    result[0]              = 0.5 * (1.0 - mDilatancy);
    result[2]              = -0.5 * (1.0 + mDilatancy);
    return result;
}

SoilMaterial::Dilatancy HardeningSoilMaterial::DilatancyBranch(const PrincipalVector& rStress) const
{
    const double threshold = DilatancyThreshold();
    const bool   has_jump  = mSinPsi < 0.0 || (mSinPsi > 0.0 && mSinPhiCritical < threshold);
    if (!has_jump) return Dilatancy::Automatic;
    const bool mobilized = IsMobilized(rStress[0] - rStress[2], rStress[2], mShift, threshold);
    return mobilized ? Dilatancy::Mobilized : Dilatancy::Suppressed;
}

double HardeningSoilMaterial::FailureSlope() const { return 2.0 * mSinPhi / (1.0 - mSinPhi); }

double HardeningSoilMaterial::FailureDeviator(double MinorStress) const
{
    // The stiffness floor must not increase the Mohr-Coulomb strength.
    return FailureSlope() * (MinorStress + mShift);
}

HardeningSoilMaterial::ShearResponse HardeningSoilMaterial::CalculateShear(double    MajorStress,
                                                                           double    MinorStress,
                                                                           Dilatancy Branch) const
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
        response.mDilatancy            = Branch == Dilatancy::Suppressed ? 0.0 : mSinPsi;
        return response;
    }
    const double derivative          = hyperbolic / denominator - elastic;
    response.mHardeningGradient[0]   = derivative;
    const double pressure_derivative = (degree * response.mHardening - q * derivative) / shifted;
    response.mHardeningGradient[2]   = pressure_derivative - derivative;

    const double sum       = q + 2.0 * shifted;
    const double mobilized = q / sum;
    // PLAXIS 2D 2024.1, Eq. 148. The cutoff suppresses the shear volume increment.
    const double threshold = DilatancyThreshold();
    if (Branch == Dilatancy::Mobilized ||
        (Branch == Dilatancy::Automatic && IsMobilized(q, MinorStress, mShift, threshold))) {
        if (mSinPsi <= 0.0) {
            response.mDilatancy = mSinPsi;
        } else if (mobilized > mSinPhiCritical) {
            const double factor            = 1.0 - mobilized * mSinPhiCritical;
            response.mDilatancy            = (mobilized - mSinPhiCritical) / factor;
            const double cos_squared       = 1.0 - mSinPhiCritical * mSinPhiCritical;
            const double slope             = cos_squared / (factor * factor * sum);
            response.mDilatancyGradient[0] = slope * (1.0 - mobilized);
            response.mDilatancyGradient[2] = -slope * (1.0 + mobilized);
        }
    }
    return response;
}

void HardeningSoilMaterial::CalibrateCap(double K0, double EoedRef)
{
    // Along s_h+a = k(s_v+a), the friction mobilization is constant and all
    // compliances scale with (s_v+a)^(-m). See README.md for the derivation.
    const double horizontal = K0 * mReferencePressure;
    KRATOS_ERROR_IF(horizontal <= mPressureFloor) << "GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS masks the "
                                                     "K0_NC calibration point in property with Id "
                                                  << mPropertyId;
    KRATOS_ERROR_IF(mReferencePressure - horizontal >= FailureDeviator(horizontal))
        << "K0_NC reaches Mohr-Coulomb failure in property with Id " << mPropertyId;

    const double reference  = mReferencePressure + mShift;
    const double k          = (horizontal + mShift) / reference;
    const double mean       = (1.0 + 2.0 * k) / 3.0;
    const double eur        = Eur(horizontal);
    const auto   shear      = CalculateShear(mReferencePressure, horizontal);
    const double shear_rate = (1.0 - mExponent) * shear.mHardening / reference;
    const double axial      = 1.0 / EoedRef - (1.0 - 2.0 * mPoissonRatio * k) / eur -
                              0.5 * (1.0 - shear.mDilatancy) * shear_rate;
    const double volume     = 1.0 / EoedRef - (1.0 - 2.0 * mPoissonRatio) * (1.0 + 2.0 * k) / eur +
                              shear.mDilatancy * shear_rate;
    KRATOS_ERROR_IF_NOT(volume > 0.0 && axial > volume / 3.0 && k < 1.0)
        << "Infeasible K0_NC and GEO_HS_EOED_REF in property with Id " << mPropertyId
        << ". Cap compliances V = " << volume << ", A - V/3 = " << axial - volume / 3.0
        << " must both be positive.";

    mCapAspectRatio          = std::sqrt((1.0 - k) / (mean * (axial / volume - 1.0 / 3.0)));
    const double intercept   = std::hypot(mean, (1.0 - k) / mCapAspectRatio);
    mReferenceCapModulus     = std::pow(intercept, 1.0 - mExponent) / volume;
    const bool valid_shape   = mCapAspectRatio > 0.0 && std::isfinite(mCapAspectRatio);
    const bool valid_modulus = mReferenceCapModulus > 0.0 && std::isfinite(mReferenceCapModulus);
    KRATOS_ERROR_IF_NOT(valid_shape && valid_modulus)
        << "Invalid K0_NC and GEO_HS_EOED_REF calibration in property with Id " << mPropertyId;
}

double HardeningSoilMaterial::CapAspectRatio() const { return mCapAspectRatio; }

double HardeningSoilMaterial::ReferenceCapModulus() const { return mReferenceCapModulus; }

SoilMaterial::CapResponse HardeningSoilMaterial::CalculateCap(const PrincipalVector& rStress) const
{
    auto         cap     = CapResponse{};
    const double mean    = sum(rStress) / 3.0;
    const double shifted = mean + mShift;
    cap.mDeviator        = rStress[0] - rStress[1] + mAlpha * (rStress[1] - rStress[2]);
    const double scaled  = cap.mDeviator / mCapAspectRatio;
    const double radius  = std::hypot(shifted, scaled);
    if (radius == 0.0) return cap;

    // Rationalize radius - a to retain the increment at very low confinement.
    cap.mPressure = mean + scaled * (scaled / (radius + shifted));

    // Select the symmetric normal on an edge. In a return to an edge, the
    // admissible split between its two faces also depends on the trial stress.
    auto gradient = Geo::PrincipalStresses{1.0, mAlpha - 1.0, -mAlpha}.Values();
    if (rStress[0] == rStress[2]) {
        gradient.clear();
    } else if (rStress[1] == rStress[2]) {
        gradient[1] = gradient[2] = -0.5;
    } else if (rStress[0] == rStress[1]) {
        gradient[0] = gradient[1] = 0.5 * mAlpha;
    }

    const double inverse_square = 1.0 / (mCapAspectRatio * mCapAspectRatio);
    cap.mSlope                  = inverse_square * cap.mDeviator / shifted;
    noalias(cap.mNormal) += cap.mSlope * gradient;
    noalias(cap.mPressureGradient) = (shifted / radius) * cap.mNormal;
    const PrincipalVector slope_gradient =
        (inverse_square * gradient - ScalarVector(3, cap.mSlope / 3.0)) / shifted;
    noalias(cap.mNormalDerivative) = outer_prod(gradient, slope_gradient);
    return cap;
}

double HardeningSoilMaterial::CapCompliance(double Pressure) const
{
    return 1.0 / (mReferenceCapModulus * PressureFactor(Pressure));
}

double HardeningSoilMaterial::CapVolume(double InitialPressure, double FinalPressure) const
{
    if (FinalPressure <= InitialPressure) return 0.0;
    return IntegratedCompliance(InitialPressure, FinalPressure) / mReferenceCapModulus;
}

double HardeningSoilMaterial::InitialCap(const PrincipalVector& rStress) const
{
    const double     required  = CalculateCap(rStress).mPressure;
    constexpr double roundoff  = 100.0 * std::numeric_limits<double>::epsilon();
    const double     tolerance = roundoff * std::max(mReferencePressure, required);
    const double     deficit   = required - mPreconsolidationStress;
    KRATOS_ERROR_IF(mPreconsolidationStress > 0.0 && deficit > tolerance)
        << "GEO_PRECONSOLIDATION_STRESS in property with Id " << mPropertyId << " is "
        << mPreconsolidationStress << " but must be at least " << required;
    const double initial = std::max(required, mPreconsolidationStress);
    KRATOS_ERROR_IF(mExponent == 1.0 && initial + mShift <= 0.0)
        << "m=1 needs positive initial shifted pressure in property with Id " << mPropertyId;
    return initial;
}
} // namespace Kratos
