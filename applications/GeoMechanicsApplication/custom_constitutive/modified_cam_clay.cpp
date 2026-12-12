// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/modified_cam_clay.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/stress_strain_utilities.h"
#include "geo_mechanics_application_constants.h"
#include "includes/mat_variables.h"
#include "utilities/brent_iteration.h"

#include <cmath>
#include <limits>

namespace Kratos::Geo
{
namespace
{

constexpr double yield_tolerance = 1.e-12;

struct PlasticReturn {
    double Pressure;
    double PreconsolidationPressure;
    double Multiplier;
};

// On the ellipse, r = q/(M p) determines pc = p (1 + r^2). Eliminating pc from
// the two logarithmic volume laws leaves one scalar backward Euler equation.
PlasticReturn return_to_ellipse(double TrialPressure,
                               double TrialQOverM,
                               double PreviousPc,
                               double Kappa,
                               double Lambda,
                               double SixGOverMSquared)
{
    const auto log_ratio = std::log(TrialPressure / PreviousPc);
    const auto plastic_volume = [&](double Ratio) {
        return Kappa * (Lambda - Kappa) / Lambda * (log_ratio + std::log1p(Ratio * Ratio));
    };
    const auto residual = [&](double Ratio) {
        const auto volume   = plastic_volume(Ratio);
        const auto pressure = TrialPressure * std::exp(-volume / Kappa);
        return ((TrialQOverM - pressure * Ratio) * (1.0 - Ratio * Ratio) -
                SixGOverMSquared * Ratio * volume) / PreviousPc;
    };

    // The sign of the plastic volume at critical state separates hardening from softening.
    const auto hardening = plastic_volume(1.0) >= 0.0;
    const auto lower     = hardening ? 0.0 : 1.0;
    const auto upper     = hardening ? 1.0 : std::sqrt(PreviousPc / TrialPressure - 1.0);
    const auto ratio     = BrentIteration::FindRoot(residual, lower, upper, 1.e-15, 100);
    const auto volume    = plastic_volume(ratio);
    const auto pressure  = TrialPressure * std::exp(-volume / Kappa);
    const auto pc        = pressure * (1.0 + ratio * ratio);

    // Use the volumetric flow equation near the isotropic tip and the deviatoric
    // equation near critical state, where the volumetric flow vanishes.
    const auto multiplier = ratio < 0.5 ? volume / (2.0 * pressure - pc)
                                        : (TrialQOverM / (pressure * ratio) - 1.0) / SixGOverMSquared;
    KRATOS_ERROR_IF_NOT(multiplier >= 0.0 && std::isfinite(multiplier) &&
                        std::abs(residual(ratio)) <= yield_tolerance)
        << "Modified Cam Clay return mapping failed to converge. Reduce the strain increment.\n";
    return {pressure, pc, multiplier};
}

} // namespace

ModifiedCamClay::ModifiedCamClay(const Properties& rMaterialProperties)
{
    const CheckProperties check(rMaterialProperties, "property", CheckProperties::Bounds::AllExclusive);
    check.Check(CRITICAL_STATE_LINE, std::numeric_limits<double>::infinity());
    check.Check(SHEAR_MODULUS, std::numeric_limits<double>::infinity());
    check.Check(NORMAL_COMPRESSION_SLOPE, std::numeric_limits<double>::infinity());
    check.Check(SWELLING_SLOPE, rMaterialProperties[NORMAL_COMPRESSION_SLOPE]);

    mCriticalStateSlope = rMaterialProperties[CRITICAL_STATE_LINE];
    mCompressionSlope   = rMaterialProperties[NORMAL_COMPRESSION_SLOPE];
    mSwellingSlope      = rMaterialProperties[SWELLING_SLOPE];
    mShearModulus       = rMaterialProperties[SHEAR_MODULUS];
}

ModifiedCamClay::Response ModifiedCamClay::Integrate(const State& rState, const Vector& rStrainIncrement) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rState.Stress.size() != VOIGT_SIZE_3D || rStrainIncrement.size() != VOIGT_SIZE_3D)
        << "Modified Cam Clay requires six stress and strain components.\n";
    const auto initial_p  = -StressStrainUtilities::CalculateMeanStress(rState.Stress);
    const auto initial_pc = rState.PreconsolidationPressure;
    KRATOS_ERROR_IF_NOT(initial_p > 0.0 && initial_pc > 0.0 && std::isfinite(initial_pc))
        << "Modified Cam Clay requires positive mean and preconsolidation pressures.\n";
    const auto is_admissible = [initial_pc](double Pressure, double QOverM) {
        return Pressure + QOverM * QOverM / Pressure <= (1.0 + yield_tolerance) * initial_pc;
    };
    const auto initial_q_over_m =
        StressStrainUtilities::CalculateVonMisesStress(rState.Stress) / mCriticalStateSlope;
    KRATOS_ERROR_IF_NOT(is_admissible(initial_p, initial_q_over_m))
        << "Initial stress lies outside the Modified Cam Clay yield surface.\n";

    const auto volume  = -StressStrainUtilities::CalculateTrace(rStrainIncrement);
    const auto trial_p = initial_p * std::exp(volume / mSwellingSlope);
    Vector     trial_s = rState.Stress;
    Matrix     tangent = ZeroMatrix(VOIGT_SIZE_3D, VOIGT_SIZE_3D);
    for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i) {
        const auto stiffness = i < 3 ? 2.0 * mShearModulus : mShearModulus;
        trial_s[i] += stiffness * rStrainIncrement[i];
        tangent(i, i) = stiffness;
        if (i < 3) {
            trial_s[i] += initial_p + stiffness * volume / 3.0;
            for (std::size_t j = 0; j < 3; ++j) tangent(i, j) -= stiffness / 3.0;
        }
    }
    const auto trial_q_over_m =
        StressStrainUtilities::CalculateVonMisesStress(trial_s) / mCriticalStateSlope;
    KRATOS_ERROR_IF_NOT(trial_p > 0.0 && std::isfinite(trial_p) && std::isfinite(trial_q_over_m))
        << "Invalid Modified Cam Clay predictor. Reduce the strain increment.\n";

    if (is_admissible(trial_p, trial_q_over_m)) {
        for (std::size_t i = 0; i < 3; ++i) {
            trial_s[i] -= trial_p;
            for (std::size_t j = 0; j < 3; ++j) tangent(i, j) += trial_p / mSwellingSlope;
        }
        return {{trial_s, initial_pc}, tangent};
    }

    const auto six_g_over_m_squared = 6.0 * mShearModulus / (mCriticalStateSlope * mCriticalStateSlope);
    const auto [p, pc, gamma] = return_to_ellipse(
        trial_p, trial_q_over_m, initial_pc, mSwellingSlope, mCompressionSlope, six_g_over_m_squared);
    const auto scale  = 1.0 / (1.0 + six_g_over_m_squared * gamma);
    Vector     stress = scale * trial_s;
    for (std::size_t i = 0; i < 3; ++i) stress[i] -= p;

    // Linearize the volumetric flow and consistency equations in (p, gamma).
    // Eliminating dpc using the hardening law avoids dividing by q or by 2p - pc.
    const auto q_over_m  = scale * trial_q_over_m;
    const auto hardening = pc / (mCompressionSlope - mSwellingSlope);
    const auto factor    = 1.0 + gamma * hardening;
    const auto a11       = mSwellingSlope * factor / p + 2.0 * gamma;
    const auto a12       = 2.0 * p - pc;
    const auto a21       = a12 + mSwellingSlope * hardening;
    const auto a22       = -2.0 * six_g_over_m_squared * scale * q_over_m * q_over_m;
    const auto det       = a11 * a22 - a12 * a21;
    KRATOS_ERROR_IF(std::abs(det) <= std::numeric_limits<double>::epsilon() * pc * pc)
        << "Singular Modified Cam Clay consistent tangent.\n";

    const auto d_scale = -six_g_over_m_squared * scale * scale;
    tangent *= scale;
    for (std::size_t j = 0; j < VOIGT_SIZE_3D; ++j) {
        const auto d_volume = j < 3 ? -1.0 : 0.0;
        const auto rhs1     = factor * d_volume;
        const auto rhs2     = p * hardening * d_volume + d_scale * trial_s[j];
        const auto dp       = (a22 * rhs1 - a12 * rhs2) / det;
        const auto d_gamma  = (a11 * rhs2 - a21 * rhs1) / det;
        for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i) {
            tangent(i, j) += d_scale * trial_s[i] * d_gamma;
            if (i < 3) tangent(i, j) -= dp;
        }
    }
    return {{stress, pc}, tangent};

    KRATOS_CATCH("")
}

} // namespace Kratos::Geo
