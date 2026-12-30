// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "small_strain_overlay.h"

#include "custom_utilities/math_utilities.hpp"
#include "utilities/math_utils.h"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace Kratos
{
namespace
{
using Tensor                 = Matrix;
using PrincipalVector        = HardeningSoilMaterial::PrincipalVector;
constexpr double coefficient = 0.385; // Benz (2007), p. 37
constexpr double tolerance   = 128.0 * std::numeric_limits<double>::epsilon();

Tensor Deviator(const Vector& rIncrement)
{
    Tensor result = MathUtils<>::StrainVectorToTensor(rIncrement);
    // Subtract before summing to preserve exact isotropy and small deviators.
    for (std::size_t i = 0; i < 3; ++i) {
        result(i, i) =
            ((rIncrement[i] - rIncrement[(i + 1) % 3]) + (rIncrement[i] - rIncrement[(i + 2) % 3])) / 3.0;
    }
    return result;
}

Tensor Rotate(const Tensor& rA, const Matrix& rAxes)
{
    return GeoMechanicsMathUtilities::RotateSecondOrderTensor(rA, rAxes);
}

double Product(const Tensor& rA, const Tensor& rB)
{
    double value = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        value += inner_prod(row(rA, i), row(rB, i));
    }
    return value;
}

// For a close but distinct pair, forming the unit deviator in double
// precision can change the reversal axes. Project the original strain
// onto the approximate plane, shifting the pair near zero before narrowing.
// The error from the orientation of this plane is second order.
std::pair<double, double> ResolvePair(const Vector& rIncrement, double Norm, double Shift, const Matrix& rAxes, std::size_t First)
{
    using Precise        = boost::multiprecision::cpp_bin_float_quad;
    using PreciseTensor  = BoundedMatrix<Precise, 3, 3>;
    PreciseTensor strain = MathUtils<>::StrainVectorToTensor(rIncrement);
    const Precise mean   = (strain(0, 0) + strain(1, 1) + strain(2, 2)) / 3;
    for (std::size_t i = 0; i < 3; ++i)
        strain(i, i) -= mean + Precise(Norm) * Shift;
    const PreciseTensor axes    = rAxes;
    const PreciseTensor partial = prod(strain, axes);
    const PreciseTensor local   = prod(trans(axes), partial);
    const auto          second  = First + 1;
    const double x = static_cast<double>((local(First, First) - local(second, second)) / Norm);
    const double y = static_cast<double>(2 * local(First, second) / Norm);
    return {std::hypot(x, y), 0.5 * std::atan2(y, x)};
}

// Directional reset, Eqs. 6.1-6.6. In a repeated eigenspace the
// eigenvectors of the restricted history pick the physical directions.
class Reversal
{
public:
    Reversal(const HardeningSoilMaterial& rMaterial, const Tensor& rDirection, const Tensor& rOld, const Vector& rIncrement, double Norm)
    {
        if (norm_frobenius(rOld) == 0.0) return;
        PrincipalVector values = ZeroVector(3);
        std::tie(values, mAxes) =
            rMaterial.DecomposeStress(-MathUtils<>::StressTensorToVector(rDirection, 6));
        mGaps = {values[0] - values[1], values[1] - values[2]};
        mOld  = Rotate(rOld, trans(mAxes));
        for (std::size_t i = 0; i < 2; ++i) {
            const auto j = i + 1;
            if (mGaps[i] > 64.0 * std::sqrt(std::numeric_limits<double>::epsilon())) continue;
            double angle = 0.0;
            if (mGaps[i] > tolerance) {
                std::tie(mGaps[i], angle) = ResolvePair(rIncrement, Norm, values[i], mAxes, i);
            }
            if (mGaps[i] <= tolerance) {
                angle = 0.5 * std::atan2(2.0 * mOld(i, j), mOld(i, i) - mOld(j, j));
            }
            Matrix rotation = IdentityMatrix(3);
            rotation(i, i) = rotation(j, j) = std::cos(angle);
            rotation(j, i)                  = std::sin(angle);
            rotation(i, j)                  = -rotation(j, i);
            mAxes                           = prod(mAxes, rotation);
            mOld                            = Rotate(rOld, trans(mAxes));
            break;
        }
        const double threshold = tolerance * norm_frobenius(mOld);
        for (std::size_t i = 0; i < 3; ++i) {
            mReset[i] = std::abs(values[i]) > tolerance && std::abs(mOld(i, i)) > threshold &&
                        values[i] * mOld(i, i) < 0.0;
            if (mReset[i]) {
                KRATOS_ERROR_IF_NOT(mOld(i, i) > -1.0)
                    << "HS-Small history outside the small-strain domain";
                mFactors[i] = 1.0 / std::sqrt(1.0 + mOld(i, i));
                mReversed   = true;
            }
        }
        if (!mReversed) return;
        mStart = mOld;
        for (std::size_t i = 0; i < 3; ++i) {
            if (mReset[i]) mStart(i, i) = 0.0;
            for (std::size_t j = i + 1; j < 3; ++j) {
                mStart(i, j) = mStart(j, i) = mOld(i, j) * mFactors[i] * mFactors[j];
            }
        }
    }

    [[nodiscard]] Tensor Start(const Tensor& rOld) const
    {
        return mReversed ? Rotate(mStart, mAxes) : rOld;
    }

    [[nodiscard]] Tensor Derivative(const Tensor& rOldRate, const Tensor& rDirectionRate) const
    {
        if (!mReversed) return rOldRate;
        const auto direction = Rotate(rDirectionRate, trans(mAxes));
        Tensor     spin      = ZeroMatrix(3, 3);
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = i + 1; j < 3; ++j) {
                const double gap = j == i + 1 ? -mGaps[i] : -(mGaps[0] + mGaps[1]);
                if (std::abs(gap) > tolerance) {
                    spin(i, j) = direction(i, j) / gap;
                    spin(j, i) = -spin(i, j);
                }
            }
        }
        // Differentiate the two frame rotations as well as the diagonal
        // inverse square roots. At a repeated increment take the derivative
        // along the tied branch.
        const Tensor local = Rotate(rOldRate, trans(mAxes));
        Tensor       rate  = local + prod(mOld, spin) - prod(spin, mOld);
        for (std::size_t i = 0; i < 2; ++i) {
            const auto   j   = i + 1;
            const double gap = mOld(j, j) - mOld(i, i);
            if (mGaps[i] <= tolerance && std::abs(gap) > tolerance * norm_frobenius(mOld)) {
                spin(i, j) = rate(i, j) / gap;
                spin(j, i) = -spin(i, j);
                rate       = local + prod(mOld, spin) - prod(spin, mOld);
            }
        }
        Tensor updated = rate;
        for (std::size_t i = 0; i < 3; ++i) {
            if (mReset[i]) updated(i, i) = 0.0;
            for (std::size_t j = i + 1; j < 3; ++j) {
                double value = rate(i, j) * mFactors[i] * mFactors[j];
                if (mReset[i]) value -= 0.5 * mStart(i, j) * rate(i, i) / (1.0 + mOld(i, i));
                if (mReset[j]) value -= 0.5 * mStart(i, j) * rate(j, j) / (1.0 + mOld(j, j));
                updated(i, j) = updated(j, i) = value;
            }
        }
        return Rotate(updated + prod(spin, mStart) - prod(mStart, spin), mAxes);
    }

private:
    std::array<double, 2> mGaps{};
    Matrix                mAxes;
    Tensor                mOld;
    Tensor                mStart;
    std::array<bool, 3>   mReset{};
    std::array<double, 3> mFactors{1.0, 1.0, 1.0};
    bool                  mReversed = false;
};

struct Projection {
    Projection(const Tensor& rDirection, const Tensor& rHistory)
        : mProduct(prod(rDirection, rHistory)), mStrain(std::sqrt(3.0) * norm_frobenius(mProduct))
    {
    }

    [[nodiscard]] double Derivative(const Tensor& rRate) const
    {
        return mStrain > 0.0 ? 3.0 * Product(mProduct, rRate) / mStrain : 0.0;
    }

    Tensor mProduct;
    double mStrain;
};

// Integral mean of max(1,R/(1+b*g)^2). The crossing formula integrates
// only the excess over the floor, avoiding cancellation near R=1.
struct Average {
    Average(double Initial, double Final, double Ratio, double Slope)
    {
        const double cutoff = (Ratio - 1.0) / (std::sqrt(Ratio) + 1.0) / Slope;
        const double x      = 1.0 + Slope * Initial;
        if (Initial >= cutoff) return;
        if (Final <= cutoff) {
            const double y = 1.0 + Slope * Final;
            mValue         = Ratio / (x * y);
            mFirst         = -mValue * Slope / x;
            mLast          = -mValue * Slope / y;
        } else {
            const double fraction = (cutoff - Initial) / (Final - Initial);
            const double excess   = Slope * (cutoff - Initial) / x;
            mValue                = 1.0 + fraction * excess;
            mFirst                = -fraction * Slope / x * (2.0 + excess - fraction);
            mLast                 = -fraction * excess / (Final - Initial);
        }
    }

    double mValue = 1.0;
    double mFirst = 0.0;
    double mLast  = 0.0;
};

} // namespace

double SmallStrainOverlay::StationaryStiffness(const HardeningSoilMaterial& rMaterial,
                                               const SmallStrainHistory&    rHistory)
{
    // No direction is defined. Use the proportional-path invariant.
    const double strain =
        std::sqrt(1.5) * norm_frobenius(MathUtils<>::StressVectorToTensor(rHistory.mTensor));
    const double factor = 1.0 + 0.5 * coefficient * strain / rMaterial.ThresholdStrain();
    return std::max(1.0, rMaterial.StiffnessRatio() / (factor * factor));
}

SmallStrainOverlay::SmallStrainOverlay(const HardeningSoilMaterial& rMaterial,
                                       const SmallStrainHistory&    rHistory,
                                       const Vector&                rIncrement,
                                       const Matrix&                rIncrementDerivative,
                                       const Matrix*                pSensitivity)
{
    const auto   size  = rIncrement.size();
    const auto   dev   = Deviator(rIncrement);
    const double norm  = norm_frobenius(dev);
    const double power = 1.0 + rMaterial.InitialModulusRatio();
    // Interpolation and re-equilibration at a displacement reset can leave
    // roundoff in all six strain components. Allow 32 ulps at unit strain
    // for the assembled gradient, capped relative to the material scale.
    // Only the history stays stationary. Stress still uses the increment.
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    const double resolution = std::min(32.0 * epsilon, std::sqrt(epsilon) * rMaterial.ThresholdStrain());
    if (norm <= std::max(resolution, tolerance * norm_inf(rHistory.mTensor))) {
        mHistory   = rHistory;
        mStiffness = StationaryStiffness(rMaterial, rHistory);
        mHardening = std::pow(mHistory.mMinimum, power);
        if (pSensitivity) {
            mLogHardeningDerivative = ZeroVector(size);
            mLogScaleDerivative     = ZeroVector(size);
            mHistoryDerivative      = subrange(*pSensitivity, size + 2, 2 * size + 3, 0, size);
        }
        return;
    }

    const Tensor   direction = dev / norm;
    const Tensor   old       = MathUtils<>::StressVectorToTensor(rHistory.mTensor);
    const Reversal reversal(rMaterial, direction, old, rIncrement, norm);
    const Tensor   start = reversal.Start(old);
    const Tensor   end   = start + dev;
    mHistory.mTensor     = MathUtils<>::StressTensorToVector(end, size);
    const Projection first(direction, start);
    const Projection last(direction, end);
    const double     ratio = rMaterial.StiffnessRatio();
    const double     slope = coefficient / rMaterial.ThresholdStrain();
    const Average    average(first.mStrain, last.mStrain, ratio, 0.5 * slope);
    mStiffness = average.mValue;
    // Both plastic mechanisms use the running primary minimum. A change
    // of direction can lower it already at the start of this interval.
    // Resolve this instantaneous change before refining the continuous
    // part. Halving cannot reduce a jump at the incoming direction.
    const double start_factor  = 1.0 + slope * first.mStrain;
    const double end_factor    = 1.0 + slope * last.mStrain;
    const double start_primary = ratio / (start_factor * start_factor);
    const double end_primary   = ratio / (end_factor * end_factor);
    const double minimum       = std::clamp(start_primary, 1.0, rHistory.mMinimum);
    mHistory.mMinimum          = std::clamp(end_primary, 1.0, minimum);
    mHardening                 = std::pow(std::sqrt(mHistory.mMinimum) * std::sqrt(minimum), power);
    mNeedsRefinement           = minimum > 1.1 * mHistory.mMinimum;
    if (!pSensitivity) return;

    mLogHardeningDerivative = ZeroVector(size);
    mLogScaleDerivative     = ZeroVector(size);
    mHistoryDerivative      = ZeroMatrix(size + 1, size);
    for (std::size_t j = 0; j < size; ++j) {
        const Tensor delta     = Deviator(column(rIncrementDerivative, j));
        const Tensor unit_rate = (delta - Product(direction, delta) * direction) / norm;
        const Vector previous  = subrange(column(*pSensitivity, j), size + 2, 2 * size + 2);
        const Tensor start_rate = reversal.Derivative(MathUtils<>::StressVectorToTensor(previous), unit_rate);
        const Tensor end_rate             = start_rate + delta;
        auto         history_column       = column(mHistoryDerivative, j);
        subrange(history_column, 0, size) = MathUtils<>::StressTensorToVector(end_rate, size);
        const double a = first.Derivative(prod(unit_rate, start) + prod(direction, start_rate));
        const double b = last.Derivative(prod(unit_rate, end) + prod(direction, end_rate));
        const double old_rate           = (*pSensitivity)(2 * size + 2, j);
        const double start_rate_minimum = start_primary <= 1.0 ? 0.0
                                          : start_primary < rHistory.mMinimum
                                              ? -2.0 * start_primary * slope * a / start_factor
                                              : old_rate;
        const double end_rate_minimum = end_primary <= 1.0 ? 0.0
                                        : end_primary < minimum ? -2.0 * end_primary * slope * b / end_factor
                                                                : start_rate_minimum;
        mHistoryDerivative(size, j) = end_rate_minimum;
        const double hardening_rate =
            0.5 * power * (start_rate_minimum / minimum + end_rate_minimum / mHistory.mMinimum);
        mLogScaleDerivative[j] = (average.mFirst * a + average.mLast * b) / mStiffness - hardening_rate;
        mLogHardeningDerivative[j] = hardening_rate;
    }
}
} // namespace Kratos
