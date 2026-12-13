// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "hardening_soil_integrator.h"

#include "custom_constitutive/constitutive_law_dimension.h"
#include "custom_utilities/math_utilities.hpp"
#include "custom_utilities/stress_strain_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "utilities/brent_iteration.h"
#include "utilities/math_utils.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>

namespace Kratos
{
namespace
{
using SoilMaterial    = HardeningSoilMaterial;
using StressUtilities = StressStrainUtilities;
using PrincipalVector = SoilMaterial::PrincipalVector;
using PrincipalMatrix = BoundedMatrix<double, 3, 3>;
using Dilatancy       = SoilMaterial::Dilatancy;
using Edge            = Geo::PrincipalStresses::AveragingType;

// Allow for roundoff in the spectral projections and the reconstructed cap.
constexpr double roundoff_tolerance = 64.0 * std::numeric_limits<double>::epsilon();
// Keep three orders of magnitude between the local solve and the admissibility check.
constexpr double       relative_tolerance      = 1.e-11;
constexpr double       admissibility_tolerance = 1.e-8;
constexpr unsigned int max_iterations          = 32;
constexpr unsigned int max_subdivisions        = 12;

double VolumetricStrain(const Vector& rIncrement)
{
    // Sum the extremes first to retain a small trace under axis permutations.
    auto normal = std::array{rIncrement[0], rIncrement[1], rIncrement[2]};
    std::sort(normal.begin(), normal.end());
    return (normal[0] + normal[2]) + normal[1];
}

PrincipalMatrix NormalCompliance(double Nu)
{
    return (1.0 + Nu) * IdentityMatrix(3) - ScalarMatrix(3, 3, Nu);
}

PrincipalMatrix Projector(Edge ActiveEdge)
{
    PrincipalMatrix result = IdentityMatrix(3);
    if (ActiveEdge != Edge::NO_AVERAGING) {
        const std::size_t i = ActiveEdge == Edge::HIGHEST_PRINCIPAL_STRESSES ? 0 : 1;
        result(i, i) = result(i, i + 1) = result(i + 1, i) = result(i + 1, i + 1) = 0.5;
    }
    return result;
}

Matrix ToPrincipalFrame(const Vector& rStress, const Matrix& rDirections)
{
    return GeoMechanicsMathUtilities::RotateSecondOrderTensor(
        MathUtils<>::StressVectorToTensor(rStress), trans(rDirections));
}

Matrix ToPrincipalStrainFrame(const Vector& rStrain, const Matrix& rDirections)
{
    return GeoMechanicsMathUtilities::RotateSecondOrderTensor(
        MathUtils<>::StrainVectorToTensor(rStrain), trans(rDirections));
}

PrincipalVector Diagonal(const Matrix& rMatrix)
{
    return GeoMechanicsMathUtilities::DiagonalOfMatrixToVector(rMatrix);
}

// A symmetric subgradient avoids selecting an arbitrary eigenvector at ties.
PrincipalVector MinorGradient(const PrincipalVector& rStress)
{
    const double tolerance = relative_tolerance * norm_inf(rStress);
    if (rStress[0] - rStress[2] <= tolerance) return ScalarVector(3, 1.0 / 3.0);
    if (rStress[1] - rStress[2] <= tolerance) return Geo::PrincipalStresses{0.0, 0.5, 0.5}.Values();
    return Geo::PrincipalStresses{0.0, 0.0, 1.0}.Values();
}

struct Correction {
    PrincipalVector             mTrial            = ZeroVector(3);
    PrincipalVector             mStress           = ZeroVector(3);
    PrincipalVector             mResidual         = ZeroVector(3);
    PrincipalVector             mPlasticStress    = ZeroVector(3);
    PrincipalMatrix             mStressDerivative = IdentityMatrix(3);
    double                      mJacobianScale    = 1.0;
    double                      mSlipColumnScale  = 1.0;
    double                      mMajorSlope       = 0.0;
    PrincipalMatrix             mJacobian         = IdentityMatrix(3);
    Matrix                      mDirections;
    SoilMaterial::ShearResponse mShear;
    SoilMaterial::CapResponse   mCap;
    double                      mModulus        = 0.0;
    double                      mEndDerivative  = 0.0;
    double                      mSlip           = 0.0;
    double                      mCompaction     = 0.0;
    double                      mSwitchDilation = 0.0;
    bool                        mIsochoric      = false;
    bool                        mUseCapSlope    = false;
    bool                        mAtPeak         = false;
    bool                        mApex           = false;
    Edge                        mEdge           = Edge::NO_AVERAGING;

    [[nodiscard]] bool HasHydrostaticPressure(double Shift) const
    {
        return mStress[0] == mStress[2] && mStress[0] + Shift > 0.0;
    }

    [[nodiscard]] bool IsElastic() const { return mSlip == 0.0 && mCompaction == 0.0; }

    [[nodiscard]] bool HasZeroPlasticTrace() const
    {
        return IsElastic() || (mCompaction == 0.0 && mShear.mDilatancy == 0.0 &&
                               norm_inf(mShear.mDilatancyGradient) == 0.0);
    }

    void RecoverElasticGaps()
    {
        // Only the minor stress enters the modulus. Preserve both elastic
        // principal differences even below the tolerance on confinement.
        if (!IsElastic()) return;
        // Do not split a hydrostatic state by roundoff in the trial stress.
        const double gap = mTrial[0] - mTrial[2];
        if (mStress[0] == mStress[2] && gap <= roundoff_tolerance * norm_inf(mTrial)) return;
        mStress[0] = mStress[2] + gap;
        mStress[1] = mStress[2] + (mTrial[1] - mTrial[2]);
    }
};

using Solution = std::optional<Correction>;

struct CapSeed {
    double mRadius;
    double mSlip;
};

/// Eliminate both hardening multipliers by consistency. Solve for the
/// principal stresses with the major one augmented by the shear slip.
class PrincipalReturn
{
public:
    PrincipalReturn(const HardeningSoilMaterial&      rMaterial,
                    const Matrix&                     rUnitStiffness,
                    const HardeningSoilMaterialState& rState,
                    const Vector&                     rIncrement,
                    bool                              AtCutOff)
        : mrMaterial(rMaterial),
          mrState(rState),
          mrIncrement(rIncrement),
          mAtCutOff(AtCutOff),
          mElasticIncrement(rIncrement),
          mrUnitStiffness(rUnitStiffness)
    {
        // Collect the volumetric strain before multiplying by the Lamé coefficient.
        mVolumeIncrement        = VolumetricStrain(rIncrement);
        const double shear      = rUnitStiffness(3, 3);
        const double volumetric = rUnitStiffness(0, 1) * mVolumeIncrement;
        for (std::size_t i = 0; i < 3; ++i) {
            mElasticIncrement[i] = 2.0 * shear * rIncrement[i] + volumetric;
        }
        subrange(mElasticIncrement, 3, rIncrement.size()) *= shear;

        auto [principal, directions] = mrMaterial.DecomposeStress(rState.mStressVector);
        mInitialConfinement          = std::max(0.0, principal[2]);
        const double shifted         = mInitialConfinement + mrMaterial.CohesionShift();
        const double gap             = principal[0] - principal[2];
        if (shifted > 0.0) mInitialRatio = gap / shifted;
        if (gap > 0.0) mInitialPosition = (principal[1] - principal[2]) / gap;
        mBranch = mAtCutOff ? Dilatancy::Suppressed : mrMaterial.DilatancyBranch(principal);
        mInitialMinorGradient = MinorGradient(principal);
        mInitialDirections    = std::move(directions);
        mAtOrigin             = mrMaterial.CohesionShift() == 0.0 && norm_inf(principal) == 0.0;
        if (mInitialMinorGradient[0] > 0.0) {
            // At hydrostatic stress classify loading from the imposed strains.
            // Near incompressibility the volumetric trial stress can mask
            // a resolved deviator. Keep the old frame for nonzero stresses.
            const auto tensor   = MathUtils<>::StrainVectorToTensor(rIncrement);
            const auto strain   = MathUtils<>::StressTensorToVector(tensor, rIncrement.size());
            auto [values, axes] = mrMaterial.DecomposeStress(-strain);
            mPrincipalStrain    = values;
            if (mAtOrigin) mInitialDirections = std::move(axes);
        }
        mInitialModulus   = mrMaterial.Eur(mInitialConfinement);
        mInitialMagnitude = norm_inf(principal);
        mScale            = std::max(mrMaterial.ReferencePressure(), mInitialMagnitude);
        mSlipScale        = mInitialModulus;
        if (mAtOrigin && mrState.mPreconsolidationStress == 0.0) {
            // Balance shear and elasticity with their geometric mean.
            // No initial stress enters the residual at the virgin origin.
            mSlipScale *= std::sqrt(mrMaterial.E50(0.0) / mInitialModulus);
            mScale = std::min(mScale, mInitialModulus * norm_inf(mPrincipalStrain));
        }
        mStartsAtSwitch = !mAtCutOff && mBranch != Dilatancy::Automatic && AtSwitch(principal);
        if (mInitialConfinement >= mrMaterial.PressureFloor() && mVolumeIncrement > 0.0 &&
            mBranch == Dilatancy::Mobilized && mrMaterial.PeakDilatancy() < 0.0) {
            mContractiveSeed = ContractiveGuess(principal);
        }
    }

    [[nodiscard]] Solution Solve(bool LastSubdivision);
    void                   UpdateConstitutiveSensitivity(const Correction& rPoint,
                                                         const Matrix&     rIncrementDerivative,
                                                         Matrix&           rSensitivity) const;

    [[nodiscard]] bool CrossesDilatancyJump(const Correction& rPoint) const
    {
        if (mAtCutOff || rPoint.mSlip <= 0.0 || mHoldMobilization) return false;
        return mBranch != mrMaterial.DilatancyBranch(rPoint.mStress) && !AtSwitch(rPoint.mStress);
    }

    [[nodiscard]] std::string FailureInfo() const
    {
        auto message = std::ostringstream{};
        message << "Minimum scaled residual = " << mResidual << ", ";
        if (mClosestEdge == Edge::LOWEST_PRINCIPAL_STRESSES) message << "lower edge";
        else if (mClosestEdge == Edge::HIGHEST_PRINCIPAL_STRESSES) message << "upper edge";
        else message << "interior";
        message << ", shear slip = " << mClosestSlip << ", cap volume = " << mClosestCompaction
                << ", peak = " << std::boolalpha << mClosestPeak
                << (mResidual <= relative_tolerance ? " (inadmissible)" : " (no convergence)");
        return message.str();
    }

private:
    // Resolve low-confinement increments and principal gaps at the current
    // stress scale. Bound the tolerance below by roundoff in the input data.
    [[nodiscard]] double LocalScale(const PrincipalVector& rStress) const
    {
        return std::max((roundoff_tolerance / relative_tolerance) * mScale, norm_inf(rStress));
    }

    [[nodiscard]] bool AtSwitch(const PrincipalVector& rStress) const
    {
        const double sum = rStress[0] + rStress[2] + 2.0 * mrMaterial.CohesionShift();
        const double gap = rStress[0] - rStress[2] - mrMaterial.DilatancyThreshold() * sum;
        return std::abs(gap) <=
               std::min(relative_tolerance * LocalScale(rStress), admissibility_tolerance * sum);
    }

    [[nodiscard]] double SwitchSlope() const
    {
        const double u = mrMaterial.DilatancyThreshold();
        return 2.0 * u / (1.0 - u);
    }

    [[nodiscard]] auto NormalStiffness() const { return subrange(mrUnitStiffness, 0, 3, 0, 3); }

    enum class Estimate { Cap, Reference, LowPressure };

    [[nodiscard]] Solution        TryUnloadingReturn(const PrincipalVector& rTrial);
    [[nodiscard]] Solution        SolveOnBranch(const PrincipalVector& rTrial);
    [[nodiscard]] Solution        TryPeakEdge(Edge ActiveEdge);
    void                          PreferPeakEdge(Correction& rPoint) const;
    [[nodiscard]] double          VirginCapPressure(double Volume) const;
    [[nodiscard]] CapSeed         ContractiveGuess(const PrincipalVector& rInitial) const;
    [[nodiscard]] PrincipalVector TrialGuess(const PrincipalVector& rTrial) const;
    [[nodiscard]] PrincipalVector WithShearSlip(PrincipalVector Stress) const;
    [[nodiscard]] PrincipalVector OriginGuess(const PrincipalVector& rTrial, Estimate Start) const;
    [[nodiscard]] bool            AtApex() const;
    [[nodiscard]] Solution        TryPeakRelease(const Correction& rPoint) const;
    [[nodiscard]] bool            IsAdmissible(const Correction& rPoint) const;
    [[nodiscard]] PrincipalVector RecoverShear(const PrincipalVector& rZ, Correction& rPoint) const;
    void                          CalculateTrial(Correction& rPoint) const;
    void ChangeCapCoordinates(Correction&            rPoint,
                              PrincipalMatrix&       rFlowDerivative,
                              const PrincipalVector& rSlipGradient,
                              const PrincipalVector& rDilatancyDerivative) const;
    void CheckNeutralCap(Correction& rPoint) const;
    [[nodiscard]] std::optional<double> MiddleRatio(const PrincipalVector& rTrial) const;
    [[nodiscard]] Correction Evaluate(const PrincipalVector& rZ, Edge Sector, bool UseTrace) const;
    [[nodiscard]] Solution   SolveOnEdge(PrincipalVector Unknown, Edge ActiveEdge, bool Isotropic);
    [[nodiscard]] std::optional<CapSeed> CapGuess(const PrincipalVector& rTrial, bool Peak) const;
    [[nodiscard]] PrincipalVector        OnCap(double Radius, double Ratio, double Position) const;

    const HardeningSoilMaterial&      mrMaterial;
    const HardeningSoilMaterialState& mrState;
    const Vector&                     mrIncrement;
    PrincipalVector                   mPrincipalStrain = ZeroVector(3);
    bool                              mAtOrigin        = false;
    bool                              mAtCutOff;
    bool                              mStartsAtSwitch       = false;
    bool                              mHoldMobilization     = false;
    Dilatancy                         mBranch               = Dilatancy::Automatic;
    PrincipalVector                   mInitialMinorGradient = ZeroVector(3);
    Vector                            mElasticIncrement;
    const Matrix&                     mrUnitStiffness;
    Matrix                            mInitialDirections;
    double                            mVolumeIncrement    = 0.0;
    bool                              mUseCompliance      = true;
    double                            mInitialMagnitude   = 0.0;
    double                            mInitialConfinement = 0.0;
    double                            mInitialRatio       = 0.0;
    double                            mInitialPosition    = 0.5;
    double                            mInitialModulus     = 0.0;
    CapSeed                           mContractiveSeed{0.0, 0.0};
    double                            mSlipScale         = 0.0;
    double                            mScale             = 0.0;
    Edge                              mClosestEdge       = Edge::NO_AVERAGING;
    double                            mClosestSlip       = 0.0;
    double                            mClosestCompaction = 0.0;
    bool                              mClosestPeak       = false;
    double                            mResidual          = std::numeric_limits<double>::infinity();
};

bool PrincipalReturn::AtApex() const
{
    if (mrMaterial.FailureDeviator(0.0) != 0.0) return false;
    const double modulus      = mrMaterial.MeanEur(mInitialConfinement, 0.0);
    const Vector trial_stress = mrState.mStressVector - modulus * mElasticIncrement;
    const auto   trial        = mrMaterial.PrincipalStresses(trial_stress);
    const double nu           = mrMaterial.PoissonRatio();
    const double volume       = (1.0 - 2.0 * nu) * sum(trial) / modulus;
    const double tolerance    = relative_tolerance * mScale / modulus;
    const double dilation     = mBranch == Dilatancy::Suppressed ? 0.0 : mrMaterial.PeakDilatancy();
    // For contractive peak flow the formal apex cone also contains ordinary
    // compression. Follow the regular branch unless unloading reaches the origin.
    if (dilation < 0.0) return norm_inf(trial) <= relative_tolerance * mScale;
    if (dilation == 0.0) return std::abs(volume) <= tolerance;

    // At given total slip, the trace and two extreme strain components bound
    // the convex hull of all permutations of the peak flow direction.
    const double          slip    = -volume / dilation;
    const double          lateral = nu * sum(trial);
    const PrincipalVector strain  = ((1.0 + nu) * trial - ScalarVector(3, lateral)) / modulus;
    return slip >= 0.0 && strain[0] <= 0.5 * (1.0 - dilation) * slip + tolerance &&
           strain[2] >= -0.5 * (1.0 + dilation) * slip - tolerance;
}

// At the boundary of the apex cone the zero-stress return and the
// incoming peak solution coincide. Use the compressive one-sided rate
// there. Retain the zero rate strictly inside the cone.
Solution PrincipalReturn::TryPeakRelease(const Correction& rPoint) const
{
    const double dilation = mrMaterial.PeakDilatancy();
    const bool   positive = dilation > 0.0 && mBranch != Dilatancy::Suppressed;
    if (mAtOrigin || mrMaterial.CohesionShift() > 0.0 || !positive) return std::nullopt;

    const double modulus = mrMaterial.MeanEur(mInitialConfinement, 0.0);
    const double scale = std::max(norm_inf(mrState.mStressVector), modulus * norm_inf(mrIncrement));
    const double tolerance = roundoff_tolerance * scale;
    // The regular iteration can end on a face within its residual
    // tolerance of zero. Recheck contact in the input strain scale.
    const double resolution = relative_tolerance * LocalScale(rPoint.mStress);
    if (norm_inf(rPoint.mStress) > std::max(tolerance, resolution)) return std::nullopt;

    // The residual at zero stress and slip gives the plastic strain
    // required for complete release, scaled by the unloading modulus.
    const auto      trial  = Evaluate(ZeroVector(3), Edge::NO_AVERAGING, false);
    PrincipalVector demand = -trial.mResidual;
    if (!mUseCompliance)
        demand = prod(NormalCompliance(mrMaterial.PoissonRatio()), -trial.mResidual);
    if (demand[0] <= tolerance || demand[2] >= -tolerance) return std::nullopt;

    // On a peak face the middle strain is zero. On an edge it shares
    // the compression or extension of a pair of coincident stresses.
    auto edge = Edge::NO_AVERAGING;
    if (demand[1] > tolerance) edge = Edge::HIGHEST_PRINCIPAL_STRESSES;
    if (demand[1] < -tolerance) edge = Edge::LOWEST_PRINCIPAL_STRESSES;
    const double extension = -(demand[2] + std::min(0.0, demand[1]));
    const double slip      = 2.0 * extension / ((1.0 + dilation) * modulus);
    const double major     = mSlipScale * slip;
    const double middle    = edge == Edge::HIGHEST_PRINCIPAL_STRESSES ? major : 0.0;
    auto         point = Evaluate(Geo::PrincipalStresses{major, middle, 0.0}.Values(), edge, false);
    if (norm_inf(point.mResidual) > tolerance || !IsAdmissible(point)) return std::nullopt;
    // A reversal of the principal axes can put the regular branch
    // inside the zero-stress cone. The projected determinant has the
    // sign of the compliance on the outgoing branch. Retain the apex
    // rate when there is no regular continuation out of the cone.
    point.mApex = MathUtils<>::Det3(point.mJacobian) <= std::numeric_limits<double>::epsilon();
    return point;
}

// Use z1 = s1 + kappa * slip. The map is continuous and strictly
// increasing onto the strength envelope. At failure only slip can grow.
// Return the gradient of slip with respect to the three Newton unknowns.
PrincipalVector PrincipalReturn::RecoverShear(const PrincipalVector& rZ, Correction& rPoint) const
{
    const double confinement = rZ[2];
    const double strength    = mrMaterial.FailureDeviator(confinement);
    const double limit       = confinement + strength;
    const double history     = mrState.mPlasticShearStrain;
    rPoint.mStress           = rZ;
    if (mHoldMobilization) {
        // At a sustained positive jump, the ratio fixes s1. Use z1 = s1 + kappa*v_s,
        // where v_s is the dilative volume carried by the mobilized part of the slip.
        const double slope = SwitchSlope();
        rPoint.mStress[0]  = confinement + slope * (confinement + mrMaterial.CohesionShift());
        rPoint.mStressDerivative(0, 0) = 0.0;
        rPoint.mStressDerivative(0, 2) = 1.0 + slope;
        const double major             = rPoint.mStress[0];
        rPoint.mShear = mrMaterial.CalculateShear(major, confinement, Dilatancy::Suppressed);
        rPoint.mSlip  = rPoint.mShear.mHardening - history;
        rPoint.mSwitchDilation = (rZ[0] - major) / mSlipScale;
        return prod(trans(rPoint.mStressDerivative), rPoint.mShear.mHardeningGradient);
    }

    rPoint.mShear = mrMaterial.CalculateShear(rZ[0], confinement, mBranch);
    if (rZ[0] <= limit && rPoint.mShear.mHardening <= history * (1.0 + roundoff_tolerance)) {
        rPoint.mShear.mHardening = std::min(history, rPoint.mShear.mHardening);
        return ZeroVector(3);
    }

    const double hardening = std::max(0.0, rPoint.mShear.mHardening - history);
    if (rZ[0] - limit >= mSlipScale * hardening) {
        if (strength == 0.0 && mBranch != Dilatancy::Suppressed)
            rPoint.mShear.mDilatancy = mrMaterial.PeakDilatancy();
        rPoint.mAtPeak                 = true;
        rPoint.mStress[0]              = limit;
        rPoint.mStressDerivative(0, 0) = 0.0;
        rPoint.mStressDerivative(0, 2) = 1.0 + mrMaterial.FailureSlope();
    } else {
        // Invert z1-b = q + kappa * (B(q,b)-history) using the root
        // in [0, q_f], rationalized to avoid cancellation.
        const double ratio = mrMaterial.FailureRatio();
        const double y     = rZ[0] - confinement + mSlipScale * history;
        const double r     = ratio * (y / strength);
        const double a     = 1.0 - 2.0 * mSlipScale / mrMaterial.Eur(confinement);
        const double d     = a + (2.0 - ratio) * mSlipScale / mrMaterial.E50(confinement) + r;
        const double q     = 2.0 * y / (d + std::sqrt(d * d - 4.0 * a * r));
        rPoint.mStress[0]  = confinement + q;
        rPoint.mShear      = mrMaterial.CalculateShear(rPoint.mStress[0], confinement, mBranch);
        const auto&  r_gradient        = rPoint.mShear.mHardeningGradient;
        const double inverse           = 1.0 / (1.0 + mSlipScale * r_gradient[0]);
        rPoint.mStressDerivative(0, 0) = inverse;
        rPoint.mStressDerivative(0, 2) = -mSlipScale * r_gradient[2] * inverse;
    }
    rPoint.mSlip             = std::max(0.0, rZ[0] - rPoint.mStress[0]) / mSlipScale;
    PrincipalVector gradient = ZeroVector(3);
    gradient[0]              = (1.0 - rPoint.mStressDerivative(0, 0)) / mSlipScale;
    gradient[2]              = -rPoint.mStressDerivative(0, 2) / mSlipScale;
    return gradient;
}

void PrincipalReturn::CalculateTrial(Correction& rPoint) const
{
    if (mAtOrigin) {
        rPoint.mDirections = mInitialDirections;
        // Only the trial gaps enter the strain formulation. Omit the
        // common volumetric term before testing the edge partition.
        const double twice_shear = rPoint.mModulus / (1.0 + mrMaterial.PoissonRatio());
        noalias(rPoint.mTrial)   = twice_shear * mPrincipalStrain;
    } else {
        Vector trial = mrState.mStressVector - rPoint.mModulus * mElasticIncrement;
        if (mUseCompliance) {
            // A hydrostatic translation leaves the trial frame and gaps
            // unchanged. Omit it before diagonalization to preserve both.
            const double twice_shear = rPoint.mModulus / (1.0 + mrMaterial.PoissonRatio());
            for (std::size_t i = 0; i < 3; ++i) {
                trial[i] = mrState.mStressVector[i] - twice_shear * mrIncrement[i];
            }
        }
        std::tie(rPoint.mTrial, rPoint.mDirections) = mrMaterial.DecomposeStress(trial);
    }
}

void PrincipalReturn::ChangeCapCoordinates(Correction&            rPoint,
                                           PrincipalMatrix&       rFlowDerivative,
                                           const PrincipalVector& rSlipGradient,
                                           const PrincipalVector& rDilatancyDerivative) const
{
    const auto flow = rPoint.mShear.FlowDirection();
    if (rPoint.mAtPeak) {
        // At peak Q/(p+a) and the flow directions are constant. Use the
        // scaled trace as the second coordinate. Varying b at fixed
        // trace leaves the cap unchanged, even on a very soft cap.
        const double shift             = mrMaterial.CohesionShift();
        const double pc                = rPoint.mCap.mPressure;
        const double slope             = (pc + shift) / (sum(rPoint.mStress) + 3.0 * shift);
        const double h                 = mrMaterial.CapCompliance(pc) * slope;
        const double scale             = 1.0 / (1.0 + rPoint.mModulus * h);
        rPoint.mStressDerivative(1, 1) = scale;
        rPoint.mStressDerivative(1, 2) = -1.0 - rPoint.mStressDerivative(0, 2);
        column(rFlowDerivative, 1)     = (h * scale) * rPoint.mCap.mNormal;
        column(rFlowDerivative, 2)     = rSlipGradient[2] * flow;
    } else if (!mHoldMobilization && rPoint.mStress[0] != rPoint.mStress[1] &&
               rPoint.mStress[1] != rPoint.mStress[2]) {
        // At fixed p and Q, d(s1,s2,s3)/db = (k,-1-k,1) where
        // k = (2 alpha - 1) / (2 - alpha). No cap term enters this
        // derivative, even when the cap is much softer than the shear law.
        const double k             = 1.0 + mrMaterial.FailureSlope();
        auto&        r_map         = rPoint.mStressDerivative;
        rPoint.mMajorSlope         = (k - r_map(0, 2)) / r_map(0, 0);
        r_map(0, 2)                = k;
        r_map(1, 2)                = -1.0 - k;
        const auto&  r_gradient    = rPoint.mShear.mDilatancyGradient;
        const double dilation      = k * r_gradient[0] + r_gradient[2];
        const double slip          = rPoint.mMajorSlope * rSlipGradient[0] + rSlipGradient[2];
        column(rFlowDerivative, 2) = slip * flow + (rPoint.mSlip * dilation) * rDilatancyDerivative;
    }
}

Correction PrincipalReturn::Evaluate(const PrincipalVector& rZ, Edge Sector, bool UseTrace) const
{
    auto point               = Correction{};
    point.mEdge              = Sector;
    const double confinement = rZ[2];
    point.mModulus           = mrMaterial.MeanEur(mInitialConfinement, confinement);
    point.mEndDerivative     = mrMaterial.MeanEurDerivative(mInitialConfinement, confinement);
    CalculateTrial(point);

    const auto slip_gradient = RecoverShear(rZ, point);
    if (Sector == Edge::HIGHEST_PRINCIPAL_STRESSES) {
        point.mStress[1]                = point.mStress[0];
        row(point.mStressDerivative, 1) = row(point.mStressDerivative, 0);
    }
    point.mCap        = mrMaterial.CalculateCap(point.mStress);
    point.mCompaction = mrMaterial.CapVolume(mrState.mPreconsolidationStress, point.mCap.mPressure);
    const auto      flow    = point.mShear.FlowDirection();
    const auto      change  = Geo::PrincipalStresses{-0.5, 0.0, -0.5}.Values();
    PrincipalVector plastic = point.mSlip * flow + point.mCompaction * point.mCap.mNormal;
    if (mHoldMobilization) noalias(plastic) += point.mSwitchDilation * change;
    noalias(point.mPlasticStress) = prod(NormalStiffness(), plastic);
    const auto      projection    = Projector(Sector);
    PrincipalVector residual      = ZeroVector(3);
    PrincipalVector elastic       = ZeroVector(3);
    if (mUseCompliance) {
        // Work in strain to avoid subtracting large volumetric stresses near
        // incompressibility. Only the diagonal enters in the trial principal frame.
        const double    nu     = mrMaterial.PoissonRatio();
        auto            strain = mPrincipalStrain;
        PrincipalVector delta  = point.mStress;
        if (!mAtOrigin) {
            delta += Diagonal(ToPrincipalFrame(mrState.mStressVector, point.mDirections));
            strain = Diagonal(ToPrincipalStrainFrame(mrIncrement, point.mDirections));
            // The trace is invariant even when the trial basis rotates.
            strain[1] = mVolumeIncrement - (strain[0] + strain[2]);
        }
        point.mIsochoric = UseTrace && point.HasZeroPlasticTrace();
        if (point.mIsochoric) {
            // The plastic trace vanishes exactly. Use the known volume
            // increment before subtracting large opposing shear strains.
            elastic = (1.0 + nu) * delta;
            strain += ScalarVector(3, nu * mVolumeIncrement / (1.0 - 2.0 * nu));
        } else if (delta[0] == delta[1] && delta[1] == delta[2]) {
            elastic = (1.0 - 2.0 * nu) * delta;
        } else {
            elastic = prod(NormalCompliance(nu), delta);
        }
        residual = elastic + point.mModulus * (plastic - strain);
    } else {
        residual = point.mStress - point.mTrial + point.mModulus * point.mPlasticStress;
    }
    noalias(point.mResidual) = prod(projection, residual);

    // Differentiate the flow with respect to the corrected principal stresses.
    PrincipalMatrix derivative = ZeroMatrix(3, 3);
    if (point.mSlip > 0.0 && !mHoldMobilization) {
        noalias(derivative) += point.mSlip * outer_prod(change, point.mShear.mDilatancyGradient);
    }
    // At a cap tie, roundoff in the enclosing pressure must not select
    // the Newton direction. Use the loading slope for an outward residual
    // correction. Keep the integrated volume and converged tangent exact.
    const double cap      = mrState.mPreconsolidationStress;
    const double roundoff = roundoff_tolerance * (cap + mrMaterial.CohesionShift());
    point.mUseCapSlope    = point.mCompaction > 0.0;
    if (!point.mIsochoric && roundoff > 0.0 && std::abs(point.mCap.mPressure - cap) <= roundoff &&
        norm_inf(point.mResidual) > relative_tolerance * LocalScale(point.mStress)) {
        point.mUseCapSlope = inner_prod(point.mResidual, point.mCap.mNormal) < 0.0;
    }
    if (point.mUseCapSlope) {
        const auto& r_cap = point.mCap;
        noalias(derivative) += point.mCompaction * r_cap.mNormalDerivative;
        noalias(derivative) += mrMaterial.CapCompliance(r_cap.mPressure) *
                               outer_prod(r_cap.mNormal, r_cap.mPressureGradient);
    }
    PrincipalMatrix flow_derivative =
        prod(derivative, point.mStressDerivative) + outer_prod(flow, slip_gradient);
    if (mHoldMobilization) {
        const auto            major    = row(point.mStressDerivative, 0);
        const PrincipalVector gradient = (UnitVector(3, 0) - major) / mSlipScale;
        noalias(flow_derivative) += outer_prod(change, gradient);
    }
    const bool soft_cap = mUseCompliance && point.mCompaction > 0.0;
    if (soft_cap && Sector == Edge::NO_AVERAGING) {
        ChangeCapCoordinates(point, flow_derivative, slip_gradient, change);
    }
    PrincipalMatrix jacobian = ZeroMatrix(3, 3);
    if (mUseCompliance) {
        const double nu = mrMaterial.PoissonRatio();
        if (point.mIsochoric) {
            jacobian = (1.0 + nu) * point.mStressDerivative;
        } else {
            jacobian = prod(NormalCompliance(nu), point.mStressDerivative);
        }
        noalias(jacobian) += point.mModulus * flow_derivative;
        // Scale the strain residual and its derivative by E* after differentiation.
        column(jacobian, 2) -= (point.mEndDerivative / point.mModulus) * elastic;
    } else {
        jacobian = point.mStressDerivative;
        noalias(jacobian) += point.mModulus * prod(NormalStiffness(), flow_derivative);
        const auto loading = Diagonal(ToPrincipalFrame(mElasticIncrement, point.mDirections));
        column(jacobian, 2) += point.mEndDerivative * (point.mPlasticStress - loading);
    }
    // The virgin cap compliance can be many orders of magnitude above
    // elasticity. Scale before adding the identity on the orthogonal subspace.
    point.mJacobianScale = std::max<double>(1.0, norm_inf(jacobian));
    if (soft_cap && (point.mAtPeak || mHoldMobilization)) {
        // At fixed stress ratio only the flow varies with the first
        // unknown. Preserve its column under projection on a soft cap.
        auto slip              = column(jacobian, 0);
        point.mSlipColumnScale = point.mJacobianScale / norm_inf(slip);
        slip *= point.mSlipColumnScale;
    }
    const PrincipalMatrix projected = prod(jacobian, projection) / point.mJacobianScale;
    noalias(point.mJacobian) = prod(projection, projected) + (IdentityMatrix(3) - projection);
    return point;
}

bool PrincipalReturn::IsAdmissible(const Correction& rPoint) const
{
    const auto&  r_stress  = rPoint.mStress;
    const double scale     = std::max(mScale, norm_inf(r_stress));
    const double tolerance = relative_tolerance * LocalScale(r_stress);
    // Near the apex input roundoff can exceed the returned stresses.
    // Enforce the principal ordering at their own scale.
    const double ordering = std::min(tolerance, admissibility_tolerance * norm_inf(r_stress));
    if (!(r_stress[0] + ordering >= r_stress[1])) return false;
    if (!(r_stress[1] + ordering >= r_stress[2] && r_stress[2] >= 0.0)) return false;

    // At a corner the trial stress difference must be carried by a nonnegative
    // partition of shear slip and cap flow between the two adjoining faces.
    const double shear = (1.0 + mrMaterial.PoissonRatio()) / rPoint.mModulus;
    const double cap   = rPoint.mCompaction * rPoint.mCap.mSlope;
    const auto   flow  = rPoint.mShear.FlowDirection();
    if (rPoint.mEdge == Edge::LOWEST_PRINCIPAL_STRESSES) {
        const double extension = -flow[2] * rPoint.mSlip + 0.5 * rPoint.mSwitchDilation;
        const double available = extension + (2.0 * mrMaterial.Alpha() - 1.0) * cap;
        if (shear * (rPoint.mTrial[1] - rPoint.mTrial[2] - tolerance) > available) return false;
    } else if (rPoint.mEdge == Edge::HIGHEST_PRINCIPAL_STRESSES) {
        const double compression = flow[0] * rPoint.mSlip - 0.5 * rPoint.mSwitchDilation;
        const double available   = compression + (2.0 - mrMaterial.Alpha()) * cap;
        if (shear * (rPoint.mTrial[0] - rPoint.mTrial[1] - tolerance) > available) return false;
    }

    // The extreme pair bounds both adjacent pairs by monotonicity. Check all
    // three explicitly, including states just within the ordering tolerance.
    const double history     = std::max(mrState.mPlasticShearStrain, rPoint.mShear.mHardening);
    const double reference   = mrMaterial.ReferencePressure();
    const double shear_scale = std::max(history, reference / mrMaterial.E50(reference));
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = i + 1; j < 3; ++j) {
            const double q       = r_stress[i] - r_stress[j];
            const double failure = q - mrMaterial.FailureDeviator(r_stress[j]);
            if (!(failure <= admissibility_tolerance * scale)) return false;
            const auto face = mrMaterial.CalculateShear(r_stress[i], r_stress[j]);
            if (!(face.mHardening - history <= admissibility_tolerance * shear_scale)) return false;
        }
    }
    return std::isfinite(rPoint.mCap.mPressure) && std::isfinite(history);
}

std::optional<PrincipalVector> NewtonCorrection(const Correction& rPoint)
{
    const double det = MathUtils<>::Det3(rPoint.mJacobian);
    if (!std::isfinite(norm_inf(rPoint.mResidual)) || !std::isfinite(det) ||
        std::abs(det) <= std::numeric_limits<double>::epsilon())
        return std::nullopt;
    PrincipalMatrix inverse     = ZeroMatrix(3, 3);
    double          determinant = 0.0;
    MathUtils<>::InvertMatrix3(rPoint.mJacobian, inverse, determinant);
    PrincipalVector step = prod(inverse, rPoint.mResidual) / rPoint.mJacobianScale;
    step[0] *= rPoint.mSlipColumnScale;
    if (rPoint.mEdge == Edge::HIGHEST_PRINCIPAL_STRESSES) step[1] *= rPoint.mSlipColumnScale;
    // Recover the original major and middle unknowns after changing
    // coordinates on the compression cap.
    if (rPoint.mEdge == Edge::NO_AVERAGING) {
        step[1] = inner_prod(row(rPoint.mStressDerivative, 1), step);
        step[0] += rPoint.mMajorSlope * step[2];
    }
    return step;
}

// Invert the hardening integral at the virgin cohesionless origin (m < 1).
double PrincipalReturn::VirginCapPressure(double Volume) const
{
    const double power     = 1.0 - mrMaterial.PressureExponent();
    const double reference = mrMaterial.ReferencePressure();
    const double scaled    = power * Volume * mrMaterial.ReferenceCapModulus() / reference;
    return reference * std::pow(scaled, 1.0 / power);
}

// At a peak edge the volumetric strain and the untied component
// determine compaction and slip independently of the face partition.
Solution PrincipalReturn::TryPeakEdge(Edge ActiveEdge)
{
    const bool        lower  = ActiveEdge == Edge::LOWEST_PRINCIPAL_STRESSES;
    const std::size_t i      = lower ? 0 : 2;
    const double      major  = 1.0 + mrMaterial.FailureSlope();
    const auto        ray    = Geo::PrincipalStresses{major, lower ? 1.0 : major, 1.0}.Values();
    const auto        cap    = mrMaterial.CalculateCap(ray);
    const double      d      = mrMaterial.PeakDilatancy();
    const double      n      = lower ? 0.5 * (1.0 - d) : -0.5 * (1.0 + d);
    const double      trace  = sum(mPrincipalStrain);
    const double      normal = cap.mNormal[i];
    const double      slip   = (mPrincipalStrain[i] - normal * trace) / (n + d * normal);
    const double      volume = trace + d * slip;
    if (!(volume > 0.0 && slip > 0.0)) return std::nullopt;
    const double b = VirginCapPressure(volume) / cap.mPressure;
    if (!(b > 0.0 && b <= mrMaterial.PressureFloor())) return std::nullopt;
    PrincipalVector guess = b * ray;
    guess[0] += mSlipScale * slip;
    return SolveOnEdge(guess, ActiveEdge, false);
}

// At peak the trace fixes the cap. Prefer a feasible edge when the
// elastic strain difference at constant trace is below roundoff.
// Keep the slip and check both the residual and the face partition.
void PrincipalReturn::PreferPeakEdge(Correction& rPoint) const
{
    using enum Geo::PrincipalStresses::AveragingType;
    const double trace = sum(rPoint.mStress);
    const double x     = mrMaterial.FailureSlope();
    const double lower = trace / (3.0 + x);
    const double upper = trace / (3.0 + 2.0 * x);
    // At either endpoint the largest change is in the middle stress.
    if ((2.0 + x) * (lower - upper) > roundoff_tolerance * norm_inf(rPoint.mTrial)) return;
    for (const auto edge : {LOWEST_PRINCIPAL_STRESSES, HIGHEST_PRINCIPAL_STRESSES}) {
        if (rPoint.mEdge == edge) return;
        const double b         = edge == LOWEST_PRINCIPAL_STRESSES ? lower : upper;
        const double z         = (1.0 + x) * b + mSlipScale * rPoint.mSlip;
        const double middle    = edge == LOWEST_PRINCIPAL_STRESSES ? b : z;
        const auto   guess     = Geo::PrincipalStresses{z, middle, b}.Values();
        auto         candidate = Evaluate(guess, edge, false);
        if (!candidate.mAtPeak || candidate.mCompaction <= 0.0) continue;
        if (norm_inf(candidate.mResidual) <= relative_tolerance * LocalScale(candidate.mStress) &&
            IsAdmissible(candidate)) {
            rPoint = std::move(candidate);
            return;
        }
    }
}

PrincipalVector PrincipalReturn::TrialGuess(const PrincipalVector& rTrial) const
{
    double       minor     = std::max(0.0, rTrial[2]);
    const double slope     = 1.0 + mrMaterial.FailureSlope();
    const double intercept = mrMaterial.FailureDeviator(0.0);
    if (rTrial[0] > intercept + slope * minor) {
        const double projection_minor = 0.5 * (rTrial[0] - intercept) / slope;
        minor = mInitialConfinement > 0.0 ? mInitialConfinement : projection_minor;
    }
    const double major  = std::max(minor, rTrial[0]);
    const double middle = std::clamp(rTrial[1], minor, major);
    return Geo::PrincipalStresses{major, middle, minor}.Values();
}

// Start on a compressive ray with the middle stress bisecting the principal
// range. The first estimate uses the intersection of the cap and activation ray.
PrincipalVector PrincipalReturn::OriginGuess(const PrincipalVector& rTrial, Estimate Start) const
{
    double x = SwitchSlope();
    if (Start == Estimate::Reference && !mHoldMobilization) {
        // Pick the midpoint in hyperbolic shear strain between activation and failure.
        const double slope  = mrMaterial.FailureSlope();
        const double factor = 1.0 - mrMaterial.FailureRatio() * x / slope;
        x = mBranch == Dilatancy::Suppressed
                ? 0.0
                : x + (slope - x) * factor / (factor + 1.0 - mrMaterial.FailureRatio());
    }
    const double gap           = mPrincipalStrain[0] - mPrincipalStrain[2];
    const bool   estimate_flow = !mHoldMobilization && mBranch != Dilatancy::Suppressed;
    if (Start == Estimate::LowPressure && estimate_flow && gap > 0.0) {
        // Estimate dilation ignoring elasticity, cap flow and edge sharing.
        const double dilation = std::max(0.0, -sum(mPrincipalStrain) / gap);
        const bool   virgin   = mrState.mPreconsolidationStress == 0.0;
        if ((dilation > 0.0 || virgin) && dilation < mrMaterial.PeakDilatancy()) {
            const double critical = mrMaterial.CriticalFrictionSine();
            const double ratio    = std::max(mrMaterial.DilatancyThreshold(),
                                             (dilation + critical) / (1.0 + dilation * critical));
            x                     = 2.0 * ratio / (1.0 - ratio);
        }
    }
    const auto ray         = Geo::PrincipalStresses{1.0 + x, 1.0 + 0.5 * x, 1.0}.Values();
    double     confinement = mrMaterial.ReferencePressure();
    if (Start == Estimate::Cap) {
        double pressure = mrState.mPreconsolidationStress;
        if (pressure == 0.0) {
            pressure = norm_inf(rTrial);
            if (sum(rTrial) > 0.0) pressure = mrMaterial.CalculateCap(rTrial).mPressure;
        }
        confinement = pressure / mrMaterial.CalculateCap(ray).mPressure;
    } else if (Start == Estimate::LowPressure) {
        // Below the stiffness floor both the elastic strain difference
        // and B are linear in the confinement at fixed stress ratio.
        const double floor = mrMaterial.PressureFloor();
        const auto   shear = mrMaterial.CalculateShear((1. + x) * floor, floor);
        const double spread =
            (1.0 + mrMaterial.PoissonRatio()) * x * floor / mInitialModulus + shear.mHardening;
        confinement = floor * std::min(1.0, gap / spread);
    }
    return WithShearSlip(confinement * ray);
}

PrincipalVector PrincipalReturn::WithShearSlip(PrincipalVector Stress) const
{
    const auto   shear = mrMaterial.CalculateShear(Stress[0], Stress[2], Dilatancy::Mobilized);
    const double slip  = std::max(0.0, shear.mHardening - mrState.mPlasticShearStrain);
    Stress[0] += mSlipScale * slip * (mHoldMobilization ? 0.5 * shear.mDilatancy : 1.0);
    return Stress;
}

PrincipalVector PrincipalReturn::OnCap(double Radius, double Ratio, double Position) const
{
    const double pressure = 1.0 + (1.0 + Position) * Ratio / 3.0;
    const double q        = Ratio * (1.0 + (mrMaterial.Alpha() - 1.0) * Position);
    const double shifted  = Radius / std::hypot(pressure, q / mrMaterial.CapAspectRatio());
    const double b        = shifted - mrMaterial.CohesionShift();
    const double gap      = shifted * Ratio;
    return Geo::PrincipalStresses{b + gap, b + Position * gap, b}.Values();
}

// Invert the compliance integral along a shifted stress ray, including m = 1.
double LogPressureRatio(double Value, double Power)
{
    return Power == 0.0 ? Value : std::log1p(Power * Value) / Power;
}

// For a positive increase y in integrated compliance, the volume is
// E y + max(S y - ds, 0) + max(C y - dc, 0). Each delayed mechanism
// increases this slope, so the first intersection is the minimum of
// the four affine inverses. See the cap continuation derivation.
CapSeed PrincipalReturn::ContractiveGuess(const PrincipalVector& rInitial) const
{
    const double shift       = mrMaterial.CohesionShift();
    const double power       = 1.0 - mrMaterial.PressureExponent();
    const double trace       = sum(rInitial) + 3.0 * shift;
    const double elastic     = (1.0 - 2.0 * mrMaterial.PoissonRatio()) * trace / mInitialModulus;
    const double contraction = -mrMaterial.PeakDilatancy();
    const auto   response    = mrMaterial.CalculateShear(rInitial[0], rInitial[2]);
    const double hardening   = response.mHardening;
    const double shear       = contraction * power * hardening;
    const double history     = std::max(0.0, mrState.mPlasticShearStrain - hardening);
    const double shear_delay = contraction * history;
    const double pressure    = mrMaterial.CalculateCap(rInitial).mPressure;
    const double radius      = pressure + shift;
    const double cap         = radius * mrMaterial.CapCompliance(pressure);
    const double cap_delay   = mrMaterial.CapVolume(pressure, mrState.mPreconsolidationStress);
    const double volume      = mVolumeIncrement;
    const double value = std::min({volume / elastic, (volume + shear_delay) / (elastic + shear),
                                   (volume + cap_delay) / (elastic + cap),
                                   (volume + shear_delay + cap_delay) / (elastic + shear + cap)});
    // B(t) - B(1) = (1 - m) B(1) y. Subtracting two hardening
    // values near m = 1 can change the initial active set by roundoff.
    const double scale = std::exp(LogPressureRatio(value, power));
    double       slip  = std::max(0.0, power * hardening * value - history);
    // On the shear surface, bias only the first Newton estimate
    // towards active shear for a resolved relative rate (1 - m).
    // For small q include the error of the principal stress difference.
    const double slope_scale = rInitial[0] * response.mHardeningGradient[0];
    const double margin = roundoff_tolerance * std::max(mrState.mPlasticShearStrain, slope_scale);
    if (power > roundoff_tolerance && history <= margin) {
        slip = std::max(slip, 2.0 * roundoff_tolerance * mrState.mPlasticShearStrain);
    }
    return {radius * scale, slip};
}

// On a soft cap the trial stress can exceed the return by orders of
// magnitude. Estimate cap growth at fixed shifted stress ratios, then
// restore elasticity and solve for all three principal stresses.
std::optional<CapSeed> PrincipalReturn::CapGuess(const PrincipalVector& rTrial, bool Peak) const
{
    const double pressure = mrState.mPreconsolidationStress;
    const double shift    = mrMaterial.CohesionShift();
    const double trial    = norm_inf(rTrial);
    if (mInitialConfinement + shift <= 0.0 || trial <= pressure) return std::nullopt;

    double volume = mVolumeIncrement;
    double slip   = 0.0;
    if (Peak || volume <= 0.0) {
        // On a dilating peak face the cap can grow even in net expansion.
        // Eliminate slip using the change in the extreme strain difference.
        if (mHoldMobilization) return std::nullopt;
        const double d    = mBranch == Dilatancy::Suppressed ? 0.0 : mrMaterial.PeakDilatancy();
        const double peak = mrMaterial.FailureSlope() * (1.0 - relative_tolerance);
        if (!Peak && (d <= 0.0 || mInitialRatio < peak)) return std::nullopt;
        const double gap = (rTrial[0] - rTrial[2]) - mInitialRatio * (mInitialConfinement + shift);
        const double spread = (1.0 + mrMaterial.PoissonRatio()) * gap / mInitialModulus;
        const double alpha  = mrMaterial.Alpha();
        const double shape  = mrMaterial.CapAspectRatio();
        const double normal = 3.0 * (alpha * alpha - 1.0) / (shape * shape);
        const double factor = 1.0 + d * normal;
        if (factor <= 0.0) return std::nullopt;
        volume = (volume + d * spread) / factor;
        if (volume <= 0.0) return std::nullopt;
        slip = spread - normal * volume;
    }

    // Invert the cap integral, including its logarithmic limit at m = 1.
    const double power     = 1.0 - mrMaterial.PressureExponent();
    const double radius    = pressure + shift;
    const double value     = volume / (radius * mrMaterial.CapCompliance(pressure));
    const double log_ratio = LogPressureRatio(value, power);
    if (log_ratio >= std::log((trial + shift) / radius)) return std::nullopt;

    return CapSeed{radius * std::exp(log_ratio), slip};
}

// B is constant along a shifted ray for m = 1 above the pressure
// floor. Test the zero-slip limit without crossing peak by roundoff.
void PrincipalReturn::CheckNeutralCap(Correction& rPoint) const
{
    if (rPoint.mSlip > roundoff_tolerance * mrState.mPlasticShearStrain) return;
    auto         stress = rPoint.mStress;
    const double b      = stress[2];
    const double x      = std::min(mInitialRatio, mrMaterial.FailureSlope());
    stress[0]           = b + x * (b + mrMaterial.CohesionShift());
    if (rPoint.mEdge == Edge::HIGHEST_PRINCIPAL_STRESSES) stress[1] = stress[0];
    auto         neutral   = Evaluate(stress, rPoint.mEdge, false);
    const double tolerance = relative_tolerance * LocalScale(stress);
    if (neutral.mSlip == 0.0 && neutral.mCompaction > 0.0 &&
        norm_inf(neutral.mResidual) <= tolerance && IsAdmissible(neutral)) {
        rPoint = std::move(neutral);
    }
}

// In the open sector shear flow has no middle component. Estimate
// Q/(p+a) from the middle deviatoric strain, neglecting the elastic
// strains, previous deviator and dilation. Start with s2 at midrange.
std::optional<double> PrincipalReturn::MiddleRatio(const PrincipalVector& rTrial) const
{
    const double alpha = mrMaterial.Alpha();
    if (mVolumeIncrement <= 0.0 || alpha <= 1.0) return std::nullopt;
    const double shape  = mrMaterial.CapAspectRatio();
    const double dev    = (rTrial[1] - rTrial[0]) + (rTrial[1] - rTrial[2]);
    const double strain = (1.0 + mrMaterial.PoissonRatio()) * dev / (3.0 * mInitialModulus);
    const double ratio  = (shape * shape * strain) / ((alpha - 1.0) * mVolumeIncrement);
    if (!(ratio > 0.0 && ratio < 3.0 * (alpha - 1.0))) return std::nullopt;
    return 2.0 * ratio / (1.0 + alpha - ratio);
}

Solution PrincipalReturn::SolveOnEdge(PrincipalVector Unknown, Edge ActiveEdge, bool Isotropic)
{
    const auto projection = Projector(ActiveEdge);
    if (ActiveEdge == Edge::LOWEST_PRINCIPAL_STRESSES) Unknown[1] = Unknown[2];
    if (ActiveEdge == Edge::HIGHEST_PRINCIPAL_STRESSES) Unknown[1] = Unknown[0];

    const auto prepare_candidate = [Isotropic, this](PrincipalVector& rCandidate) {
        if (Isotropic) rCandidate = ScalarVector(3, sum(rCandidate) / 3.);
        // Intermediate estimates may use the full shifted pressure domain.
        // IsAdmissible still requires compression in the converged state.
        const double lower = -mrMaterial.CohesionShift();
        return rCandidate[2] >= lower && rCandidate[0] >= rCandidate[2] && rCandidate[1] >= lower;
    };
    if (!prepare_candidate(Unknown)) return std::nullopt;
    const auto error = [this](const Correction& rPoint) {
        return norm_inf(rPoint.mResidual) / (mUseCompliance ? rPoint.mModulus : 1.0);
    };
    bool       resolve_pressure = false;
    const auto evaluate         = [&](const PrincipalVector& rTrial) {
        return Evaluate(rTrial, ActiveEdge, resolve_pressure);
    };
    // One extra correction resolves small shear increments and zero
    // slip at a discontinuity.
    // Retain the converged solution when roundoff prevents improvement.
    const auto refine = [&](Correction& rPoint) {
        const auto step = NewtonCorrection(rPoint);
        if (!step) return;
        PrincipalVector refined = prod(projection, Unknown - *step);
        if (!prepare_candidate(refined)) return;
        auto next = evaluate(refined);
        if (error(next) >= error(rPoint)) return;
        if (norm_inf(next.mResidual) > relative_tolerance * LocalScale(next.mStress)) return;
        next.RecoverElasticGaps();
        if (IsAdmissible(next)) rPoint = std::move(next);
    };
    auto point = evaluate(Unknown);
    for (unsigned int iteration = 0; iteration < max_iterations; ++iteration) {
        const double residual = error(point);
        double       scaled   = norm_inf(point.mResidual) / LocalScale(point.mStress);
        // For purely elastic hydrostatic loading, test the pressure
        // residual itself even in the nearly incompressible limit.
        if (mUseCompliance && !point.mIsochoric && Isotropic && point.IsElastic()) {
            scaled /= 1.0 - 2.0 * mrMaterial.PoissonRatio();
        }
        if (scaled < mResidual) {
            mResidual          = scaled;
            mClosestEdge       = ActiveEdge;
            mClosestSlip       = point.mSlip;
            mClosestCompaction = point.mCompaction;
            mClosestPeak       = point.mAtPeak;
        }
        if (scaled <= relative_tolerance) {
            // Near incompressibility the inverse elastic volume compliance
            // magnifies roundoff beyond the residual tolerance. Resolve the
            // pressure once the active set has a vanishing plastic trace.
            const double bulk_compliance = 1.0 - 2.0 * mrMaterial.PoissonRatio();
            const bool   near_limit = bulk_compliance < roundoff_tolerance / relative_tolerance;
            if (!resolve_pressure && mUseCompliance && !mHoldMobilization && !mAtOrigin &&
                near_limit && point.HasZeroPlasticTrace()) {
                resolve_pressure = true;
                point            = evaluate(Unknown);
                continue;
            }
            const bool   small_slip = iteration == 0 && point.mSlip > 0.0;
            const double floor      = mrMaterial.PressureFloor();
            const bool neutral_cap  = !mHoldMobilization && point.mCompaction > 0.0 &&
                                      mInitialRatio > 0.0 && mrMaterial.PressureExponent() == 1.0 &&
                                      mInitialConfinement >= floor && point.mStress[2] >= floor;
            if (mStartsAtSwitch || mHoldMobilization || small_slip || neutral_cap) refine(point);
            if (neutral_cap) CheckNeutralCap(point);
            point.RecoverElasticGaps();
            if (!IsAdmissible(point)) return std::nullopt;
            // Resolve a collapsed dilation interval on a one-sided branch.
            if (mHoldMobilization) {
                // On neutral unloading the difference between B and the
                // incoming history can consist entirely of roundoff.
                if (point.mSlip <= roundoff_tolerance * mrState.mPlasticShearStrain)
                    return std::nullopt;
                const auto& r_stress  = point.mStress;
                const auto  branch    = Dilatancy::Mobilized;
                const auto  mobilized = mrMaterial.CalculateShear(r_stress[0], r_stress[2], branch);
                // At either endpoint use the one-sided rate. Resolve v_s only
                // above the roundoff in z1 - s1, in the current stress units.
                const double margin = roundoff_tolerance * norm_inf(point.mStress) / mSlipScale;
                const double limit  = point.mSlip * mobilized.mDilatancy;
                if (!(point.mSwitchDilation > margin && point.mSwitchDilation < limit - margin))
                    return std::nullopt;
            }
            if (mAtOrigin && point.mAtPeak && point.mCompaction > 0.0) PreferPeakEdge(point);
            return point;
        }
        const auto correction = NewtonCorrection(point);
        if (!correction) return std::nullopt;

        // Backtrack before subdividing, keeping the pressure power in its domain.
        bool improved = false;
        for (double factor = 1.0; factor >= 1.0 / 4096.0; factor *= 0.5) {
            PrincipalVector candidate = prod(projection, Unknown - factor * correction.value());
            if (!prepare_candidate(candidate)) continue;
            auto next = evaluate(candidate);
            // Crossing a yield surface can increase the residual until the new
            // active set enters the Jacobian. Test both corrections together
            // before shortening the step back to the switch.
            const bool switching = (point.mSlip == 0.0) != (next.mSlip == 0.0) ||
                                   point.mUseCapSlope != next.mUseCapSlope;
            if (switching && error(next) >= residual) {
                const auto extra = NewtonCorrection(next);
                if (!extra) continue;
                candidate -= prod(projection, *extra);
                if (!prepare_candidate(candidate)) continue;
                next = evaluate(candidate);
            }
            if (error(next) < residual) {
                Unknown  = candidate;
                point    = std::move(next);
                improved = true;
                break;
            }
        }
        if (!improved) return std::nullopt;
    }
    return std::nullopt;
}

// A predictor at the initial stiffness can hide a compressive
// elastic solution. For b <= b0, (S0-b I)/E*(b) decreases strictly in
// matrix order. Its sum with the unit elastic increment has at most one
// zero of the least eigenvalue. Bracket this root before trying plasticity.
Solution PrincipalReturn::TryUnloadingReturn(const PrincipalVector& rTrial)
{
    const double b0 = mInitialConfinement;
    if (b0 <= 0.0 || rTrial[2] >= b0) return std::nullopt;
    const auto trial = [this, b0](double B) {
        const double modulus = mrMaterial.MeanEur(b0, B);
        return mrMaterial.PrincipalStresses(mrState.mStressVector - modulus * mElasticIncrement);
    };
    const bool fixed   = b0 <= mrMaterial.PressureFloor();
    const auto at_zero = fixed ? rTrial : trial(0.0);
    // Near incompressibility, rounding the normal strains can amplify
    // the mean stress error. Check the deviator at the initial stress
    // scale and the volume at the strain scale. Bound both in stress.
    const double scale   = norm_inf(mrState.mStressVector);
    const double modulus = mrMaterial.MeanEur(b0, 0.0);
    const double mean    = sum(at_zero) / 3.0;
    const double strain  = (1.0 - 2.0 * mrMaterial.PoissonRatio()) * mean / modulus;
    if (norm_inf(at_zero) <= admissibility_tolerance * scale &&
        at_zero[0] - at_zero[2] <= roundoff_tolerance * scale &&
        std::abs(strain) <= roundoff_tolerance * norm_inf(mrIncrement)) {
        // Elastic release to zero. Take the one-sided limit along the
        // incoming ray. The trial directions at zero are indeterminate.
        auto point           = Correction{};
        point.mDirections    = mInitialDirections;
        point.mShear         = mrMaterial.CalculateShear(0.0, 0.0, mBranch);
        point.mModulus       = modulus;
        point.mEndDerivative = mrMaterial.MeanEurDerivative(b0, 0.0);
        return point;
    }
    if (at_zero[2] < 0.0) return std::nullopt;
    // Use b/b0 and a dimensionless residual. Reuse both endpoint spectra.
    const auto residual = [&](double Ratio) {
        if (Ratio == 0.0) return at_zero[2] / b0;
        if (Ratio == 1.0) return rTrial[2] / b0 - 1.0;
        return trial(Ratio * b0)[2] / b0 - Ratio;
    };
    constexpr double eps    = std::numeric_limits<double>::epsilon();
    constexpr int    digits = std::numeric_limits<double>::digits;
    double           b      = rTrial[2];
    if (!fixed) b = b0 * BrentIteration::FindRoot(residual, 0.0, 1.0, eps, digits);
    // Compare the elastic stress ratio with its previous value before
    // introducing slip. Along an unloading ray B cannot increase.
    auto elastic           = Correction{};
    elastic.mModulus       = mrMaterial.MeanEur(b0, b);
    elastic.mEndDerivative = mrMaterial.MeanEurDerivative(b0, b);
    std::tie(elastic.mTrial, elastic.mDirections) =
        mrMaterial.DecomposeStress(mrState.mStressVector - elastic.mModulus * mElasticIncrement);
    elastic.mStress    = elastic.mTrial;
    elastic.mStress[2] = b;
    elastic.RecoverElasticGaps();
    const auto&  r_stress  = elastic.mStress;
    const double q         = r_stress[0] - b;
    const double shifted   = b + mrMaterial.CohesionShift();
    const double tolerance = relative_tolerance * LocalScale(r_stress);
    const double margin    = std::min(tolerance, admissibility_tolerance * shifted);
    const bool unloading = mInitialRatio == 0.0 ? q == 0.0 : q <= mInitialRatio * shifted + margin;
    if (unloading && std::abs(elastic.mTrial[2] - b) <= tolerance &&
        mrMaterial.CalculateCap(r_stress).mPressure <= mrState.mPreconsolidationStress &&
        IsAdmissible(elastic)) {
        elastic.mShear    = mrMaterial.CalculateShear(r_stress[0], b, mBranch);
        auto& r_hardening = elastic.mShear.mHardening;
        r_hardening       = std::min(r_hardening, mrState.mPlasticShearStrain);
        return elastic;
    }
    if (fixed) return std::nullopt;
    // When both confinement and deviator decrease, form the residual in
    // stress at the bracketed trial to resolve very small shear increments.
    mUseCompliance = q > mInitialRatio * (b0 + mrMaterial.CohesionShift());
    auto point     = SolveOnEdge(r_stress, Edge::NO_AVERAGING, false);
    if (!point || point->IsElastic()) return point;
    // Preserve the branch selection at a dilatancy jump.
    if (mStartsAtSwitch || point->mStress[2] >= b0 || point->mCompaction > 0.0) return std::nullopt;
    return point;
}

Solution PrincipalReturn::Solve(bool LastSubdivision)
{
    const Vector trial_stress = mrState.mStressVector - mInitialModulus * mElasticIncrement;
    const auto   trial        = mrMaterial.PrincipalStresses(trial_stress);
    if (auto point = TryUnloadingReturn(trial)) return point;
    const bool positive_jump =
        !mAtCutOff && mBranch != Dilatancy::Automatic && mrMaterial.PeakDilatancy() > 0.0;
    if (positive_jump && (mStartsAtSwitch || LastSubdivision)) {
        // At a positive jump the two one-sided flows can both point towards
        // the switch. Test the interior before resolving the limiting cases.
        mHoldMobilization = true;
        if (auto held = SolveOnBranch(trial)) return held;
        mHoldMobilization = false;
    }
    // At the cohesionless origin the ratio is undefined. Prefer a
    // compressive departure below the switch if both branches are possible.
    if (mStartsAtSwitch && (positive_jump || mAtOrigin)) {
        mBranch = Dilatancy::Suppressed;
        if (auto point = SolveOnBranch(trial); point && !CrossesDilatancyJump(*point)) {
            if (point->mStress[2] + mrMaterial.CohesionShift() > 0.0) return point;
        }
        mBranch = Dilatancy::Mobilized;
    }
    auto point = SolveOnBranch(trial);
    if (point && (point->mApex || point->mAtPeak)) {
        if (auto released = TryPeakRelease(*point)) return released;
    }
    return point;
}

Solution PrincipalReturn::SolveOnBranch(const PrincipalVector& rTrial)
{
    auto         trial  = rTrial;
    const bool   virgin = mrState.mPreconsolidationStress == 0.0;
    const double volume = sum(mPrincipalStrain);
    if (mAtOrigin && virgin && volume > roundoff_tolerance * norm_inf(mPrincipalStrain)) {
        // Estimate a pressure scale and retain the trial direction.
        const double bound     = VirginCapPressure(volume);
        const double enclosing = mrMaterial.CalculateCap(trial).mPressure;
        if (bound > 0.0 && bound < enclosing) trial *= bound / enclosing;
    }
    using enum Geo::PrincipalStresses::AveragingType;
    std::array   edges{NO_AVERAGING, LOWEST_PRINCIPAL_STRESSES, HIGHEST_PRINCIPAL_STRESSES};
    const double tolerance = relative_tolerance * LocalScale(trial);
    if (trial[1] - trial[2] <= tolerance) {
        std::swap(edges[0], edges[1]);
    } else if (trial[0] - trial[1] <= tolerance) {
        std::swap(edges[0], edges[2]);
    }
    const double gap         = trial[0] - trial[2];
    const double spread      = mPrincipalStrain[0] - mPrincipalStrain[2];
    const double strain_norm = norm_inf(mPrincipalStrain);
    const double gap_limit   = relative_tolerance * strain_norm;
    const bool   isotropic   = mInitialMinorGradient[0] > 0.0 && spread <= gap_limit;
    const auto   solve       = [&](const PrincipalVector& rEstimate) -> Solution {
        for (const auto edge : edges) {
            if (auto point = SolveOnEdge(rEstimate, edge, isotropic)) return point;
        }
        return std::nullopt;
    };
    // From zero stress with zero dilation, only trace-free loading can
    // stay at the apex. Decide this before a regular solve can introduce
    // a spurious slip and a frame-dependent tangent at roundoff pressure.
    const bool no_dilation = mBranch == Dilatancy::Suppressed || mrMaterial.PeakDilatancy() == 0.0;
    const bool check_trace = mAtOrigin && !mHoldMobilization && no_dilation;
    const bool apex_only   = check_trace && std::abs(volume) <= roundoff_tolerance * strain_norm;
    const bool from_origin = mAtOrigin && !isotropic;
    // A contractive material can have both a receding and a loading root.
    // Start on the continuation of the old ray, subject to the same residual
    // and admissibility checks as the elastic predictor.
    if (mContractiveSeed.mRadius > 0.0 && std::isfinite(mContractiveSeed.mRadius)) {
        auto start = OnCap(mContractiveSeed.mRadius, mInitialRatio, mInitialPosition);
        // Resolve both the slip and the augmented stress. Before peak,
        // convexity gives dB/dq >= B/q. For a neutral or inactive seed
        // start just inside the elastic domain, also at small q.
        const double margin = 2.0 * roundoff_tolerance * start[0];
        if (mContractiveSeed.mSlip > roundoff_tolerance * mrState.mPlasticShearStrain) {
            start[0] += std::max(mSlipScale * mContractiveSeed.mSlip, margin);
        } else {
            start[0] = std::max(start[2], start[0] - margin);
        }
        auto point = solve(start);
        if (point && point->mStress[2] > mInitialConfinement) return point;
    }
    const auto first = from_origin ? OriginGuess(trial, Estimate::Cap) : TrialGuess(trial);
    if (!apex_only) {
        if (auto point = solve(first)) return point;
    }
    if (apex_only || (!check_trace && !mHoldMobilization && AtApex())) {
        auto apex  = Correction{};
        apex.mApex = true;
        return apex;
    }

    if (from_origin) {
        // Trial volume can vanish when dilation balances compression.
        if (auto point = solve(OriginGuess(trial, Estimate::Reference))) return point;
        const auto low = OriginGuess(trial, Estimate::LowPressure);
        if (auto point = solve(low)) return point;
        if (mHoldMobilization) {
            // Several roots can coexist at fixed mobilization. Start the
            // interior equations at both ends of the interval for s2.
            const double x = SwitchSlope();
            for (auto guess : {low, first}) {
                for (const auto middle : {guess[2], guess[2] + x * guess[2]}) {
                    guess[1] = middle;
                    if (auto point = SolveOnEdge(guess, NO_AVERAGING, false)) return point;
                }
            }
        }
        if (virgin && mBranch != Dilatancy::Suppressed) {
            // Trace + d times the extreme strain difference eliminates
            // slip. Ignore elasticity to estimate the cap pressure.
            const double x   = mHoldMobilization ? SwitchSlope() : mrMaterial.FailureSlope();
            const auto   ray = Geo::PrincipalStresses{1.0 + x, 1.0 + 0.5 * x, 1.0}.Values();
            double       d   = mrMaterial.PeakDilatancy();
            if (mHoldMobilization) {
                const auto flow = mrMaterial.CalculateShear(ray[0], ray[2], Dilatancy::Mobilized);
                d               = 0.5 * flow.mDilatancy;
            }
            const auto   cap        = mrMaterial.CalculateCap(ray);
            const double factor     = 1.0 + d * (cap.mNormal[0] - cap.mNormal[2]);
            const double compressed = volume + d * spread;
            if (factor > 0.0 && compressed > 0.0) {
                const double    pressure = VirginCapPressure(compressed / factor);
                const double    b = std::min(mrMaterial.PressureFloor(), pressure / cap.mPressure);
                PrincipalVector estimate = b * ray;
                estimate[0] += mSlipScale * spread * (mHoldMobilization ? d : 1.0);
                if (auto point = solve(estimate)) return point;
            }
            if (!mHoldMobilization && d > 0.0) {
                if (auto point = TryPeakEdge(LOWEST_PRINCIPAL_STRESSES)) return point;
                return TryPeakEdge(HIGHEST_PRINCIPAL_STRESSES);
            }
        }
    } else if (mrState.mPreconsolidationStress + mrMaterial.CohesionShift() > 0.0) {
        if (const auto guess = CapGuess(trial, false)) {
            const auto [radius, slip] = *guess;
            const auto estimate       = OnCap(radius, mInitialRatio, mInitialPosition);
            if (slip > 0.0) {
                auto z = estimate;
                z[0] += mSlipScale * slip;
                if (auto point = solve(z)) return point;
            }
            if (auto point = solve(estimate)) return point;
            if (auto point = solve(WithShearSlip(estimate))) return point;
            // An edge can release during compression. Use the ends and
            // midpoint of the middle stress interval for the open sector.
            for (double position : {0.5, 1., 0.}) {
                if (mInitialRatio == 0.0 || mInitialPosition == position) continue;
                const auto ray = OnCap(radius, mInitialRatio, position);
                for (const auto& r_start : {ray, WithShearSlip(ray)}) {
                    if (auto point = SolveOnEdge(r_start, NO_AVERAGING, false)) return point;
                }
            }
            if (const auto ratio = MiddleRatio(trial)) {
                const auto stress = OnCap(radius, *ratio, 0.5);
                if (auto point = solve(WithShearSlip(stress))) return point;
            }
            const double x = SwitchSlope();
            for (double position : {0.5, 0., 1.}) {
                const auto ray = OnCap(radius, x, position);
                if (auto point = solve(WithShearSlip(ray))) return point;
                if (auto point = solve(ray)) return point;
            }
        }
        if (const auto guess = CapGuess(trial, true)) {
            const auto [radius, slip] = *guess;
            for (double position : {0.5, 0., 1.}) {
                auto z = OnCap(radius, mrMaterial.FailureSlope(), position);
                z[0] += mSlipScale * std::max(0.0, slip);
                if (auto point = solve(z)) return point;
            }
        }
        const double pressure = mrState.mPreconsolidationStress;
        // A tensile predictor can collapse both principal differences.
        // Restart at the previous cap with the trial elastic strain spread.
        const double difference = (1.0 + mrMaterial.PoissonRatio()) * gap;
        return solve(Geo::PrincipalStresses{pressure + difference, pressure, pressure}.Values());
    }
    return std::nullopt;
}

// At hydrostatic cap yield the normal is unique but its derivative is directional.
// Select an isotropic tangent matching compression and the simple shear direction
// (1,0,-1). In the deviatoric plane the cap and virgin shear each add a rank-one
// term to compliance. If the lower two stresses would exchange order, use their edge.
double HydrostaticShearRatio(const SoilMaterial& rMaterial, const Correction& rPoint, bool Virgin)
{
    const double g          = rPoint.mModulus / (2.0 * (1.0 + rMaterial.PoissonRatio()));
    const double alpha      = rMaterial.Alpha();
    const double shape      = rMaterial.CapAspectRatio();
    const double pressure   = rPoint.mStress[0] + rMaterial.CohesionShift();
    const double beta       = 2.0 * g * rPoint.mCompaction / (shape * shape * pressure);
    const double squared    = 1.0 + (alpha - 1.0) * (alpha - 1.0) + alpha * alpha;
    const double correction = (1.0 + alpha) * beta / (1.0 + squared * beta);
    const bool   lower_edge = correction * (2.0 * alpha - 1.0) > 1.0;
    const double interior   = 1.0 - 0.5 * (1.0 + alpha) * correction;
    const double ratio      = lower_edge ? 0.75 / (1.0 + 1.5 * beta) : interior;
    const double compliance = Virgin ? rPoint.mShear.mHardeningGradient[0] : 0.0;
    return ratio / (1.0 + 2.0 * g * compliance * ratio);
}

PrincipalMatrix StressMap(const HardeningSoilMaterial& rMaterial,
                          const Correction&            rPoint,
                          const PrincipalVector&       rLoading,
                          const PrincipalVector&       rMinor,
                          double                       RepeatedShearRatio,
                          double                       EndSlope)
{
    const bool elastic = rPoint.IsElastic();
    // On complete elastic release the incoming minor direction need
    // not be isotropic, even when the cohesion shift is positive.
    if (rMinor[0] > 0.0 && rPoint.HasHydrostaticPressure(rMaterial.CohesionShift())) {
        const double bulk = rPoint.mModulus / (3.0 * (1.0 - 2.0 * rMaterial.PoissonRatio()));
        const double compliance =
            rPoint.mCompaction > 0.0 ? rMaterial.CapCompliance(rPoint.mCap.mPressure) : 0.0;
        const double change   = sum(rPoint.mPlasticStress - rLoading) / 3.0;
        const double ratio    = 1.0 / (1.0 + bulk * compliance + EndSlope * change);
        const double coupling = (ratio - RepeatedShearRatio) / 3.0;
        return RepeatedShearRatio * IdentityMatrix(3) + ScalarMatrix(3, 3, coupling);
    }

    // An elastic tie constrains only the eigenvalue used in the modulus. The
    // stress perturbation itself is free to separate either pair.
    PrincipalMatrix jacobian = rPoint.mJacobian;
    if (elastic) {
        jacobian = IdentityMatrix(3);
        noalias(jacobian) -= EndSlope * outer_prod(rLoading, rMinor);
    }
    PrincipalMatrix inverse     = ZeroMatrix(3, 3);
    double          determinant = 0.0;
    MathUtils<>::InvertMatrix3(jacobian, inverse, determinant);
    if (elastic) return inverse;
    const PrincipalMatrix projected = prod(inverse, Projector(rPoint.mEdge));
    // The slip column scaling cancels here. The affected unknowns
    // (including the tied second one) have zero stress derivative.
    return prod(rPoint.mStressDerivative, projected) / rPoint.mJacobianScale;
}

// Columns of rSensitivity contain stress, shear history and cap pressure
// derivatives with respect to the complete applied engineering strain increment.
void PrincipalReturn::UpdateConstitutiveSensitivity(const Correction& rPoint,
                                                    const Matrix&     rIncrementDerivative,
                                                    Matrix&           rSensitivity) const
{
    const std::size_t size = mElasticIncrement.size();
    if (rPoint.mApex) {
        subrange(rSensitivity, 0, size, 0, size) = ZeroMatrix(size, size);
        return;
    }

    const bool released = rPoint.IsElastic() && rPoint.mStress[0] == 0.;
    std::optional<SoilMaterial::ElasticRate> refined;
    if (rPoint.IsElastic()) {
        // The axis at a small gap and the active fraction in a short
        // crossing of the floor both involve ratios of small differences.
        const double scale = norm_inf(rPoint.mStress);
        const double gap   = rPoint.mStress[1] - rPoint.mStress[2];
        const double floor = mrMaterial.PressureFloor();
        const double distance =
            std::max(std::abs(mInitialConfinement - floor), std::abs(rPoint.mStress[2] - floor));
        const double threshold   = std::sqrt(relative_tolerance);
        const double trial_scale = std::max(scale, mInitialMagnitude);
        const bool   close    = rPoint.mEndDerivative != 0. && gap > relative_tolerance * scale &&
                                gap <= threshold * trial_scale;
        const bool   incoming = released && rPoint.mEndDerivative != 0.;
        if (incoming || close || distance <= threshold * LocalScale(rPoint.mStress)) {
            refined = mrMaterial.RefineElasticRate(mrState.mStressVector, mInitialDirections,
                                                   mrIncrement, rPoint.mStress, rPoint.mDirections,
                                                   admissibility_tolerance * scale);
        }
    }
    const auto&  r_axes = refined ? refined->mDirections : rPoint.mDirections;
    const double b1     = rPoint.mStress[2];
    const double start_slope =
        refined ? refined->mStartDerivative : mrMaterial.MeanEurDerivative(b1, mInitialConfinement);
    const double end_slope   = refined ? refined->mEndDerivative : rPoint.mEndDerivative;
    const bool   hardening   = rPoint.mShear.mHardening > mrState.mPlasticShearStrain;
    const bool   compacting  = rPoint.mCompaction > 0.0;
    const double nu          = mrMaterial.PoissonRatio();
    const bool   hydrostatic = rPoint.HasHydrostaticPressure(mrMaterial.CohesionShift());
    const bool   use_strain  = mUseCompliance && !rPoint.IsElastic() && !hydrostatic;
    auto         compliance  = NormalCompliance(nu);
    if (rPoint.mIsochoric) compliance = (1.0 + nu) * IdentityMatrix(3);
    Matrix          loading;
    Matrix          elastic_derivative;
    PrincipalVector elastic = ZeroVector(3);
    if (use_strain) {
        loading             = ToPrincipalStrainFrame(mrIncrement, r_axes) / (1.0 + nu);
        const auto previous = ToPrincipalFrame(mrState.mStressVector, r_axes);
        elastic             = prod(compliance, rPoint.mStress + Diagonal(previous));
    } else {
        loading            = ToPrincipalFrame(mElasticIncrement, r_axes);
        elastic_derivative = prod(mrUnitStiffness, rIncrementDerivative);
    }
    double shear_ratio = rPoint.IsElastic() ? 1.0 : 0.0;
    if (hydrostatic) {
        const bool virgin = mrState.mPlasticShearStrain == 0.0;
        shear_ratio       = HydrostaticShearRatio(mrMaterial, rPoint, virgin);
    }
    const double gap_tolerance  = relative_tolerance * LocalScale(rPoint.mTrial);
    const auto   load           = Diagonal(loading);
    const auto&  r_initial_axes = released ? r_axes : mInitialDirections;
    const auto   minor          = released ? mInitialMinorGradient : MinorGradient(rPoint.mStress);
    const auto   stress_map = StressMap(mrMaterial, rPoint, load, minor, shear_ratio, end_slope);

    for (std::size_t j = 0; j < size; ++j) {
        auto            sensitivity_column = column(rSensitivity, j);
        const Vector    previous           = subrange(sensitivity_column, 0, size);
        const auto      initial            = Diagonal(ToPrincipalFrame(previous, r_initial_axes));
        const double    old_minor          = inner_prod(mInitialMinorGradient, initial);
        const double    change             = start_slope * old_minor;
        PrincipalVector history            = ZeroVector(3);
        if (hardening) noalias(history) += rSensitivity(size, j) * rPoint.mShear.FlowDirection();
        if (compacting && rSensitivity(size + 1, j) != 0.0) {
            const double compliance = mrMaterial.CapCompliance(mrState.mPreconsolidationStress);
            noalias(history) += compliance * rSensitivity(size + 1, j) * rPoint.mCap.mNormal;
        }
        Matrix          rotated;
        PrincipalVector rhs = ZeroVector(3);
        if (use_strain) {
            // Differentiate the strain residual directly. Forming the
            // elastic trial stress first loses precision as nu approaches 1/2.
            rotated           = ToPrincipalFrame(previous, r_axes);
            const auto step   = column(rIncrementDerivative, j);
            const auto strain = ToPrincipalStrainFrame(step, r_axes);
            rhs = prod(compliance, Diagonal(rotated)) + (change / rPoint.mModulus) * elastic +
                  rPoint.mModulus * (Diagonal(strain) + history);
            if (rPoint.mIsochoric) {
                const double volume = step[0] + step[1] + step[2];
                rhs += ScalarVector(3, rPoint.mModulus * nu * volume / (1.0 - 2.0 * nu));
            }
            noalias(rotated) += (rPoint.mModulus / (1.0 + nu)) * strain + change * loading;
        } else {
            const auto   step  = column(elastic_derivative, j);
            const Vector trial = previous + rPoint.mModulus * step + change * mElasticIncrement;
            rotated            = ToPrincipalFrame(trial, r_axes);
            rhs                = Diagonal(rotated) - change * rPoint.mPlasticStress +
                                 rPoint.mModulus * prod(NormalStiffness(), history);
        }
        const PrincipalVector principal = prod(stress_map, rhs);
        if (hardening)
            rSensitivity(size, j) = inner_prod(rPoint.mShear.mHardeningGradient, principal);
        if (compacting)
            rSensitivity(size + 1, j) = inner_prod(rPoint.mCap.mPressureGradient, principal);

        // Spectral derivative of the rotating frame. On a persistent plastic
        // edge the relative rotation within the tied eigenspace has no effect.
        noalias(rotated) += (end_slope * inner_prod(principal, minor)) * loading;
        for (std::size_t a = 0; a < 3; ++a) {
            rotated(a, a) = principal[a];
            for (std::size_t b = a + 1; b < 3; ++b) {
                const double gap          = rPoint.mTrial[a] - rPoint.mTrial[b];
                const double returned_gap = rPoint.mStress[a] - rPoint.mStress[b];
                if (gap > gap_tolerance) {
                    if (!rPoint.IsElastic()) rotated(a, b) *= returned_gap / gap;
                } else {
                    rotated(a, b) *= shear_ratio;
                }
                rotated(b, a) = rotated(a, b);
            }
        }
        const auto tensor = GeoMechanicsMathUtilities::RotateSecondOrderTensor(rotated, r_axes);
        subrange(sensitivity_column, 0, size) = MathUtils<>::StressTensorToVector(tensor, size);
    }
}

bool IsFinite(const auto& rValues)
{
    return std::all_of(rValues.begin(), rValues.end(),
                       [](double Value) { return std::isfinite(Value); });
}

} // namespace

HardeningSoilIntegrator::HardeningSoilIntegrator(const Properties& rConstitutiveProperties,
                                                 const ConstitutiveLawDimension& rStressDimension)
    : mMaterial(rConstitutiveProperties), mUnitStiffness(mMaterial.UnitStiffness(rStressDimension))
{
    if (rConstitutiveProperties.Has(GEO_HS_INITIAL_VOID_RATIO)) {
        mInitialVoidRatio  = rConstitutiveProperties[GEO_HS_INITIAL_VOID_RATIO];
        mCriticalVoidRatio = rConstitutiveProperties[GEO_HS_CRITICAL_VOID_RATIO];
    }
}

bool HardeningSoilIntegrator::IsValidState(const MaterialState& rState) const
{
    return IsFinite(rState.mStressVector) && std::isfinite(rState.mPlasticShearStrain) &&
           rState.mPlasticShearStrain >= 0.0 && std::isfinite(rState.mPreconsolidationStress) &&
           rState.mPreconsolidationStress >= 0.0 && std::isfinite(rState.mVoidRatio) &&
           (mCriticalVoidRatio > 0.0 ? rState.mVoidRatio > 0.0 : rState.mVoidRatio == 0.0);
}

HardeningSoilMaterialState HardeningSoilIntegrator::Initialize(const Vector& rEffectiveStress,
                                                               const MaterialState* pHistory) const
{
    KRATOS_TRY
    const bool valid_size = rEffectiveStress.size() == mUnitStiffness.size1();
    KRATOS_ERROR_IF_NOT(valid_size && IsFinite(rEffectiveStress))
        << "Invalid initial stress in Hardening Soil property with Id " << mMaterial.PropertyId();

    const auto   principal = mMaterial.PrincipalStresses(rEffectiveStress);
    const double scale     = std::max(mMaterial.ReferencePressure(), norm_inf(principal));
    const double tolerance = admissibility_tolerance * scale;
    const double roundoff  = roundoff_tolerance * norm_inf(principal);
    const double failure   = principal[0] - principal[2] - mMaterial.FailureDeviator(principal[2]);
    KRATOS_ERROR_IF(principal[2] < -roundoff || failure > tolerance)
        << "Inadmissible initial effective stress " << rEffectiveStress << " in property with Id "
        << mMaterial.PropertyId();
    const auto shear = mMaterial.CalculateShear(principal[0], principal[2]);
    if (!pHistory) {
        const auto initial = MaterialState{rEffectiveStress, shear.mHardening,
                                           mMaterial.InitialCap(principal), mInitialVoidRatio};
        KRATOS_ERROR_IF_NOT(IsValidState(initial))
            << "Invalid state from initial stress " << rEffectiveStress
            << " in Hardening Soil property with Id " << mMaterial.PropertyId();
        return initial;
    }

    // A restored cap may already have grown beyond the initial material input.
    const double shifted     = pHistory->mPreconsolidationStress + mMaterial.CohesionShift();
    const double cap         = mMaterial.CalculateCap(principal).mPressure;
    const double reference   = mMaterial.ReferencePressure();
    const double shear_scale = std::max(reference / mMaterial.E50(reference), shear.mHardening);
    KRATOS_ERROR_IF_NOT(
        pHistory->mPlasticShearStrain + admissibility_tolerance * shear_scale >= shear.mHardening &&
        pHistory->mPreconsolidationStress + tolerance >= cap && IsValidState(*pHistory) &&
        (mMaterial.PressureExponent() < 1.0 || shifted > 0.0))
        << "Incompatible STATE_VARIABLES at effective stress " << rEffectiveStress
        << " in Hardening Soil property with Id " << mMaterial.PropertyId()
        << ". Required shear history >= " << shear.mHardening << ", cap >= " << cap;
    return {rEffectiveStress, pHistory->mPlasticShearStrain, pHistory->mPreconsolidationStress,
            pHistory->mVoidRatio};
    KRATOS_CATCH("")
}

void HardeningSoilIntegrator::Advance(MaterialState& rState,
                                      const Vector&  rIncrement,
                                      bool           AtCutOff,
                                      const Matrix&  rIncrementDerivative,
                                      Matrix*        pSensitivity,
                                      unsigned int   Depth) const
{
    auto       system = PrincipalReturn{mMaterial, mUnitStiffness, rState, rIncrement, AtCutOff};
    const auto point  = system.Solve(Depth == max_subdivisions);
    // Resolve the jump in the mobilized flow by bisection. Use the incoming
    // branch on the last crossing interval unless the ratio stays at the jump.
    if (!point || (Depth < max_subdivisions && system.CrossesDilatancyJump(*point))) {
        const double history = rState.mPlasticShearStrain;
        KRATOS_ERROR_IF(Depth == max_subdivisions)
            << "Hardening Soil failed after " << Depth << " subdivision levels in property with Id "
            << mMaterial.PropertyId() << ". No admissible compressive shear/peak/cap return. "
            << system.FailureInfo() << ", stress = " << rState.mStressVector
            << ", strain increment = " << -rIncrement << ", shear history = " << history
            << ", cap = " << rState.mPreconsolidationStress;
        const Vector half       = 0.5 * rIncrement;
        const Matrix derivative = 0.5 * rIncrementDerivative;
        Advance(rState, half, AtCutOff, derivative, pSensitivity, Depth + 1);
        Advance(rState, half, AtCutOff, derivative, pSensitivity, Depth + 1);
        return;
    }

    if (pSensitivity) {
        system.UpdateConstitutiveSensitivity(*point, rIncrementDerivative, *pSensitivity);
    }
    if (point->mApex) {
        rState.mStressVector.clear();
        return;
    }

    const auto& r_axes   = point->mDirections;
    const auto  size     = rIncrement.size();
    rState.mStressVector = -StressUtilities::RotatePrincipalStresses(point->mStress, r_axes, size);
    rState.mPlasticShearStrain = std::max(rState.mPlasticShearStrain, point->mShear.mHardening);
    auto& r_pressure           = rState.mPreconsolidationStress;
    r_pressure                 = std::max(r_pressure, point->mCap.mPressure);
}

HardeningSoilMaterialState HardeningSoilIntegrator::Integrate(const MaterialState& rInitialState,
                                                              const Vector&        rStrainIncrement,
                                                              Matrix*              pTangent) const
{
    KRATOS_TRY
    const auto size = mUnitStiffness.size1();
    KRATOS_ERROR_IF_NOT(rStrainIncrement.size() == size && IsFinite(rStrainIncrement) &&
                        rInitialState.mStressVector.size() == size)
        << "Invalid Hardening Soil increment in property with Id " << mMaterial.PropertyId();
    KRATOS_ERROR_IF_NOT(IsValidState(rInitialState))
        << "Invalid Hardening Soil state in property with Id " << mMaterial.PropertyId();
    const auto set_tangent = [this, pTangent, size](const Matrix& rSensitivity) {
        KRATOS_ERROR_IF_NOT(IsFinite(rSensitivity.data()))
            << "Invalid Hardening Soil tangent in property with Id " << mMaterial.PropertyId();
        *pTangent = subrange(rSensitivity, 0, size, 0, size);
    };
    auto result = rInitialState;
    if (norm_inf(rStrainIncrement) == 0.0) {
        if (pTangent) {
            const auto principal = mMaterial.PrincipalStresses(rInitialState.mStressVector);
            set_tangent(mMaterial.Eur(principal[2]) * mUnitStiffness);
        }
        return result;
    }

    Matrix sensitivity;
    Matrix derivative;
    if (pTangent) {
        sensitivity = ZeroMatrix(size + 2, size);
        derivative  = IdentityMatrix(size);
    }
    const Vector increment  = -rStrainIncrement;
    const double critical   = mCriticalVoidRatio;
    const double volume     = critical > 0.0 ? VolumetricStrain(increment) : 0.0;
    bool         at_cut_off = false;
    double       fraction   = 1.0;
    if (critical > 0.0) {
        // Roundoff in a rotated isochoric slip must not reopen dilation.
        const double initial = rInitialState.mVoidRatio;
        // At equality a change in relative volume smaller than machine
        // precision is unresolved when subtracting accumulated strains.
        const double resolution = initial == critical ? std::numeric_limits<double>::epsilon() : 0.;
        const double tolerance  = std::max(roundoff_tolerance * norm_inf(increment), resolution);
        at_cut_off = initial > critical || (initial == critical && volume <= tolerance);
        if (std::abs(volume) > tolerance) {
            const double crossing = std::log1p((initial - critical) / (1.0 + critical));
            if (std::abs(crossing - volume) <= tolerance) {
                result.mVoidRatio = critical;
            } else {
                result.mVoidRatio  = initial + (1.0 + initial) * std::expm1(-volume);
                const double ratio = crossing / volume;
                if (ratio > 0.0 && ratio < 1.0) fraction = ratio;
            }
        }
        KRATOS_ERROR_IF_NOT(result.mVoidRatio > 0.0 && std::isfinite(result.mVoidRatio))
            << "Invalid void ratio in Hardening Soil property with Id " << mMaterial.PropertyId();
    }
    auto* p_sensitivity = pTangent ? &sensitivity : nullptr;
    if (fraction < 1.0) {
        Matrix first;
        if (pTangent) {
            first = fraction * derivative;
            for (std::size_t j = 0; j < 3; ++j) {
                noalias(column(first, j)) -= (fraction / volume) * increment;
            }
            noalias(derivative) -= first;
        }
        Advance(result, fraction * increment, at_cut_off, first, p_sensitivity, 0);
        Advance(result, (1.0 - fraction) * increment, !at_cut_off, derivative, p_sensitivity, 0);
    } else {
        Advance(result, increment, at_cut_off, derivative, p_sensitivity, 0);
    }

    KRATOS_ERROR_IF_NOT(IsValidState(result))
        << "Invalid Hardening Soil result in property with Id " << mMaterial.PropertyId();
    if (pTangent) set_tangent(sensitivity);
    return result;
    KRATOS_CATCH("")
}

} // namespace Kratos
