// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_constitutive/cam_clay.h"
#include "custom_utilities/check_utilities.hpp"
#include "custom_utilities/stress_strain_utilities.h"
#include "geo_mechanics_application_constants.h"
#include "geo_mechanics_application_variables.h"
#include "includes/mat_variables.h"
#include "utilities/brent_iteration.h"

#include <cmath>
#include <limits>
#include <utility>

namespace Kratos::Geo
{
namespace
{
using Surface                    = CamClay::Surface;
constexpr double yield_tolerance = 1.e-12;

// On yield ln(pc/p) = L(r), r = q/(M p). Associated flow gives
// B d(epsilon_v^p) = M A d(epsilon_s^p). Primes are derivatives in r.
struct Flow {
    double L;
    double LPrime;
    double A;
    double B;
    double APrime;
    double BPrime;
};

Flow flow(Surface Type, double R)
{
    if (Type == Surface::Original) return {R, 1., 1. - R, 1., -1., 0.};
    return {std::log1p(R * R), 2. * R / (1. + R * R), 1. - R * R, 2. * R, -2. * R, 2.};
}

bool admissible(Surface Type, double P, double QOverM, double Pc)
{
    return std::log(P / Pc) + flow(Type, QOverM / P).L <= yield_tolerance;
}

// Mean of p over an elastic log pressure change U, divided by its initial value,
// and the derivative in U. This integrates G ~ p exactly when shear and volume
// change in proportion.
std::pair<double, double> mean_pressure_factor(double U)
{
    if (std::abs(U) < .1) {
        auto value      = 0.;
        auto derivative = 0.;
        auto term       = 1.; // U^n / n!
        for (int n = 0; n < 9; ++n) {
            value += term / (n + 1);
            derivative += term / (n + 2);
            term *= U / (n + 1);
        }
        return {value, derivative};
    }
    const auto value = std::expm1(U) / U;
    return {value, (std::exp(U) - value) / U};
}

struct Return {
    double Pressure;
    double Pc;
    double Scale; // s = Scale * s_trial
    double Ratio;
    double PlasticVolume;
    bool   Plastic;
};

// rShear(x) returns Z = q_trial/M and H = 3G/M^2 for the plastic volume x. Both depend
// on x when G is the mean over the elastic pressure change of the piece.
template <class TShear>
Return project(Surface Type, double TrialP, const TShear& rShear, double PreviousPc, double Kappa, double C)
{
    if (admissible(Type, TrialP, rShear(0.).first, PreviousPc))
        return {TrialP, PreviousPc, 1., 0., 0., false};

    // Eliminate the cap using the two logarithmic volume laws. Here
    // C = kappa*(lambda-kappa)/lambda (strain-based slopes).
    const auto log_ratio      = std::log(TrialP / PreviousPc);
    const auto volume         = [&](double R) { return C * (log_ratio + flow(Type, R).L); };
    const auto tip_volume     = volume(0.);
    const auto [tip_z, tip_h] = rShear(tip_volume);
    if (tip_volume >= 0. && (Type == Surface::Original ? tip_z <= tip_h * tip_volume : tip_z == 0.)) {
        // The CC normal cone absorbs the whole shear predictor. The smooth MCC
        // hydrostatic limit retains a nonzero shear stiffness. Neither needs a direction.
        const auto p     = TrialP * std::exp(-tip_volume / Kappa);
        const auto scale = Type == Surface::Original ? 0. : p / (p + 2. * tip_h * tip_volume);
        return {p, p, scale, 0., tip_volume, true};
    }

    const auto residual = [&](double R) {
        const auto f      = flow(Type, R);
        const auto x      = volume(R);
        const auto p      = TrialP * std::exp(-x / Kappa);
        const auto [Z, H] = rShear(x);
        return ((Z - p * R) * f.A - H * f.B * x) / std::max(TrialP, Z);
    };

    // The sign of the plastic volume at critical state separates hardening from softening.
    const auto hardening = volume(1.) >= 0.;
    const auto lower     = hardening ? 0. : 1.;
    const auto upper =
        hardening ? 1. : (Type == Surface::Original ? -log_ratio : std::sqrt(std::expm1(-log_ratio)));
    // Roundoff at critical state can collapse the softening bracket onto r=1.
    const auto at_critical =
        std::abs(log_ratio + flow(Type, 1.).L) <= 64. * std::numeric_limits<double>::epsilon();
    const auto ratio = at_critical ? 1. : BrentIteration::FindRoot(residual, lower, upper, 1.e-15, 100);
    const auto x      = volume(ratio);
    const auto p      = TrialP * std::exp(-x / Kappa);
    const auto pc     = p * std::exp(flow(Type, ratio).L);
    const auto [Z, H] = rShear(x);
    // Near the ellipse tip the volumetric equation avoids dividing by a tiny trial q.
    const auto scale = Type == Surface::Modified && ratio < .5
                           ? 1. / (1. + 2. * H * x / (p * (1. - ratio * ratio)))
                           : p * ratio / Z;
    // Check the component normal to (B,A) in the scaled shear/volume plane.
    // The unnormalised MCC determinant grows like r² on the dry side.
    const auto f          = flow(Type, ratio);
    const auto flow_error = std::abs(residual(ratio)) / std::hypot(f.A, f.B);
    KRATOS_ERROR_IF_NOT(scale >= 0. && scale <= 1. + yield_tolerance && std::isfinite(pc) && flow_error <= yield_tolerance)
        << "Cam Clay return mapping failed to converge. Reduce the strain increment.\n";
    return {p, pc, scale, ratio, x, true};
}

} // namespace

CamClay::CamClay(const Properties& rMaterialProperties, Surface YieldSurface)
    : mSurface(YieldSurface)
{
    const CheckProperties check(rMaterialProperties, "property", CheckProperties::Bounds::AllExclusive);
    check.Check(CRITICAL_STATE_LINE, std::numeric_limits<double>::infinity());
    check.Check(NORMAL_COMPRESSION_SLOPE, std::numeric_limits<double>::infinity());
    check.Check(SWELLING_SLOPE, rMaterialProperties[NORMAL_COMPRESSION_SLOPE]);

    mCriticalStateSlope = rMaterialProperties[CRITICAL_STATE_LINE];
    mCompressionSlope   = rMaterialProperties[NORMAL_COMPRESSION_SLOPE];
    mSwellingSlope      = rMaterialProperties[SWELLING_SLOPE];

    KRATOS_ERROR_IF(rMaterialProperties.Has(SHEAR_MODULUS) == rMaterialProperties.Has(POISSON_RATIO))
        << "Cam Clay requires exactly one of SHEAR_MODULUS and POISSON_RATIO.\n";
    if (rMaterialProperties.Has(SHEAR_MODULUS)) {
        check.Check(SHEAR_MODULUS, std::numeric_limits<double>::infinity());
        mShearModulus = rMaterialProperties[SHEAR_MODULUS];
    } else {
        check.Check(POISSON_RATIO, -1., .5);
        const auto nu             = rMaterialProperties[POISSON_RATIO];
        mShearModulusOverPressure = 1.5 * (1. - 2. * nu) / ((1. + nu) * mSwellingSlope);
    }
    if (rMaterialProperties.Has(GEO_MAX_NUMBER_OF_SUB_STEPS)) {
        check.Check(GEO_MAX_NUMBER_OF_SUB_STEPS);
        mMaxSubsteps = rMaterialProperties[GEO_MAX_NUMBER_OF_SUB_STEPS];
    }
}

void CamClay::CheckState(const State& rState) const
{
    KRATOS_ERROR_IF(rState.Stress.size() != VOIGT_SIZE_3D)
        << "Cam Clay requires six stress and strain components.\n";
    const auto p  = -StressStrainUtilities::CalculateMeanStress(rState.Stress);
    const auto pc = rState.PreconsolidationPressure;
    KRATOS_ERROR_IF_NOT(p > 0. && pc > 0. && std::isfinite(p) && std::isfinite(pc))
        << "Cam Clay requires positive mean and preconsolidation pressures.\n";
    const auto z = StressStrainUtilities::CalculateVonMisesStress(rState.Stress) / mCriticalStateSlope;
    KRATOS_ERROR_IF_NOT(std::isfinite(z) && admissible(mSurface, p, z, pc))
        << "Initial stress lies outside the "
        << (mSurface == Surface::Original ? "Original" : "Modified") << " Cam Clay yield surface.\n";
}

CamClay::Response CamClay::Integrate(const State& rState, const Vector& rStrainIncrement) const
{
    KRATOS_TRY
    CheckState(rState);
    KRATOS_ERROR_IF(rStrainIncrement.size() != VOIGT_SIZE_3D)
        << "Cam Clay requires six stress and strain components.\n";
    for (const auto value : rStrainIncrement) {
        KRATOS_ERROR_IF_NOT(std::isfinite(value))
            << "Cam Clay requires finite strain increments.\n";
    }

    // Limit each elastic log pressure increment to two and each equivalent shear to lambda*.
    // Within a piece G is its mean over the elastic pressure change, so that an elastic
    // response does not depend on the number of pieces.
    // Use a fixed integer partition, never a truncated last piece.
    const auto volume   = -StressStrainUtilities::CalculateTrace(rStrainIncrement);
    Vector     deviator = rStrainIncrement;
    for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i) {
        deviator[i] = i < 3 ? 2. * (deviator[i] + volume / 3.) : deviator[i];
    }
    const auto shear = StressStrainUtilities::CalculateVonMisesStress(deviator) / 3.;
    const auto count =
        std::ceil(std::max(std::abs(volume) / (2. * mSwellingSlope), shear / mCompressionSlope));
    KRATOS_ERROR_IF_NOT(count <= mMaxSubsteps)
        << "Cam Clay requires " << count << " substeps. Reduce the strain increment.\n";
    const auto pieces   = std::max(1, static_cast<int>(count));
    const auto fraction = 1. / pieces;
    deviator *= fraction;
    const auto c       = mSwellingSlope * (mCompressionSlope - mSwellingSlope) / mCompressionSlope;
    auto       state   = rState;
    Matrix     tangent = ZeroMatrix(VOIGT_SIZE_3D, VOIGT_SIZE_3D);
    array_1d<double, VOIGT_SIZE_3D> d_log_pc = ZeroVector(VOIGT_SIZE_3D);
    for (int step = 0; step < pieces; ++step) {
        const auto pn      = -StressStrainUtilities::CalculateMeanStress(state.Stress);
        const auto log_p   = fraction * volume / mSwellingSlope;
        const auto trial_p = pn * std::exp(log_p);
        Vector     old_s   = state.Stress;
        for (std::size_t i = 0; i < 3; ++i)
            old_s[i] += pn;
        const auto modulus = [&](double X) {
            return mShearModulus + mShearModulusOverPressure * pn *
                                       mean_pressure_factor(log_p - X / mSwellingSlope).first;
        };
        const auto shear_terms = [&](double X) {
            const auto   value = modulus(X);
            const Vector trial = old_s + value * deviator;
            return std::pair{StressStrainUtilities::CalculateVonMisesStress(trial) / mCriticalStateSlope,
                             3. * value / (mCriticalStateSlope * mCriticalStateSlope)};
        };
        const auto [elastic_z, elastic_h] = shear_terms(0.);
        KRATOS_ERROR_IF_NOT(trial_p > 0. && std::isfinite(trial_p) && std::isfinite(elastic_z) && elastic_h > 0. && std::isfinite(elastic_h))
            << "Invalid Cam Clay predictor. Reduce the strain increment.\n";

        const auto [p, pc, scale, r, x, plastic] =
            project(mSurface, trial_p, shear_terms, state.PreconsolidationPressure, mSwellingSlope, c);
        const auto   g               = modulus(x);
        const Vector trial_s         = old_s + g * deviator;
        const auto [z, h]            = shear_terms(x);
        const auto [mean, mean_rate] = mean_pressure_factor(log_p - x / mSwellingSlope);
        const auto f                 = flow(mSurface, r);
        const auto dx_dr             = c * f.LPrime;
        const auto dp_dr             = -p * dx_dr / mSwellingSlope;
        const auto dg_dr = -mShearModulusOverPressure * pn * mean_rate * dx_dr / mSwellingSlope;
        auto       dz_dr = 0.;
        if (r > 0.) {
            for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i)
                dz_dr += (i < 3 ? 1. : 2.) * trial_s[i] * deviator[i];
            dz_dr *= 1.5 * dg_dr / (mCriticalStateSlope * mCriticalStateSlope * z);
        }
        const auto d_residual_dr = (dz_dr - p - r * dp_dr) * f.A + (z - p * r) * f.APrime -
                                   h * (f.BPrime * x + f.B * (dx_dr + x * dg_dr / g));

        // Propagate each column from the beginning of the full increment. Keep
        // the cap and pressure dependence of G when crossing piece boundaries.
        for (std::size_t j = 0; j < VOIGT_SIZE_3D; ++j) {
            const auto d_pn        = -(tangent(0, j) + tangent(1, j) + tangent(2, j)) / 3.;
            const auto d_volume    = j < 3 ? -fraction : 0.;
            const auto d_log_trial = d_pn / pn + d_volume / mSwellingSlope;
            const auto dx          = plastic ? c * (d_log_trial - d_log_pc[j]) : 0.;
            const auto d_g = mShearModulusOverPressure *
                             (mean * d_pn + pn * mean_rate * (d_volume - dx) / mSwellingSlope);
            auto       contraction = 0.;
            for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i) {
                const auto direct = i == j ? fraction : 0.;
                const auto d_dev  = i < 3 ? 2. * (direct + d_volume / 3.) : direct;
                tangent(i, j) += g * d_dev + d_g * deviator[i] + (i < 3 ? d_pn : 0.);
                contraction += (i < 3 ? 1. : 2.) * trial_s[i] * tangent(i, j);
            }
            auto dp      = p * d_log_trial;
            auto d_scale = 0.;
            if (plastic) {
                dp -= p * dx / mSwellingSlope;
                auto dr = 0.;
                if (r > 0.) {
                    auto dz = 1.5 * contraction / (mCriticalStateSlope * mCriticalStateSlope * z);
                    const auto d_residual = (dz - r * dp) * f.A - h * (dx + x * d_g / g) * f.B;
                    KRATOS_ERROR_IF(std::abs(d_residual_dr) <= std::numeric_limits<double>::epsilon() * p)
                        << "Singular Cam Clay consistent tangent.\n";
                    dr = -d_residual / d_residual_dr;
                    dp += dp_dr * dr;
                    dz += dz_dr * dr;
                    for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i)
                        tangent(i, j) += dg_dr * dr * deviator[i];
                    d_scale = (p * dr + r * dp - scale * dz) / z;
                }
                d_log_pc[j] = dp / p + f.LPrime * dr;
            }
            for (std::size_t i = 0; i < VOIGT_SIZE_3D; ++i) {
                tangent(i, j) = scale * tangent(i, j) + d_scale * trial_s[i] - (i < 3 ? dp : 0.);
                KRATOS_ERROR_IF_NOT(std::isfinite(tangent(i, j)))
                    << "Non-finite Cam Clay tangent.\n";
            }
        }
        noalias(state.Stress) = scale * trial_s;
        for (std::size_t i = 0; i < 3; ++i)
            state.Stress[i] -= p;
        state.PreconsolidationPressure = pc;
        CheckState(state);
    }
    return {state, tangent};
    KRATOS_CATCH("")
}

} // namespace Kratos::Geo
