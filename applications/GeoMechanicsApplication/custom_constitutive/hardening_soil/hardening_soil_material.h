// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#pragma once

#include "custom_constitutive/principal_stresses.hpp"
#include "includes/properties.h"

#include <optional>
#include <utility>

namespace Kratos
{
class ConstitutiveLawDimension;

/// Material equations in compression-positive principal coordinates. For
/// HS-Small the return uses pressures measured from the tensile cutoff,
/// i.e. add TensileStrength() to physical principal stresses and cap pressure.
class KRATOS_API(GEO_MECHANICS_APPLICATION) HardeningSoilMaterial
{
public:
    using PrincipalVector        = Geo::PrincipalStresses::InternalVectorType;
    using PrincipalSystem        = std::pair<PrincipalVector, Matrix>;
    using BoundedPrincipalSystem = std::pair<PrincipalVector, BoundedMatrix<double, 3, 3>>;

    enum class Model { Standard, SmallStrain };
    enum class Dilatancy { Automatic, Suppressed, Mobilized };

    /// Gradients use (major, intermediate, minor) order on the bounded branch.
    struct KRATOS_API(GEO_MECHANICS_APPLICATION) ShearResponse {
        double          mHardening         = 0.0;
        double          mDilatancy         = 0.0;
        PrincipalVector mHardeningGradient = ZeroVector(3);
        PrincipalVector mDilatancyGradient = ZeroVector(3);

        [[nodiscard]] PrincipalVector FlowDirection() const;
    };

    struct ElasticRate {
        Matrix mDirections;
        double mStartDerivative = 0.0;
        double mEndDerivative   = 0.0;
    };

    struct CapResponse {
        double                      mSlope            = 0.0;
        double                      mDeviator         = 0.0;
        double                      mPressure         = 0.0;
        PrincipalVector             mNormal           = ScalarVector(3, 1.0 / 3.0);
        PrincipalVector             mPressureGradient = ZeroVector(3);
        BoundedMatrix<double, 3, 3> mNormalDerivative = ZeroMatrix(3, 3);
    };

    explicit HardeningSoilMaterial(const Properties& rMaterialProperties, Model Variant = Model::Standard);

    [[nodiscard]] bool HasSmallStrain() const { return mStiffnessRatio > 0.0; }

    [[nodiscard]] double TensileStrength() const { return mTensileStrength; }

    /// Always active in HS-Small. In HS the presence of GEO_TENSILE_STRENGTH enables it.
    [[nodiscard]] bool HasTensionCutOff() const { return mHasTensionCutOff; }

    [[nodiscard]] double StiffnessRatio() const { return mStiffnessRatio; }

    [[nodiscard]] double ThresholdStrain() const { return mThresholdStrain; }

    [[nodiscard]] double InitialModulusRatio() const { return mInitialModulusRatio; }

    [[nodiscard]] double ReferenceEur() const { return mEurRef; }

    [[nodiscard]] std::size_t PropertyId() const { return mPropertyId; }

    [[nodiscard]] double ReferencePressure() const { return mReferencePressure; }

    [[nodiscard]] double PressureFloor() const { return mPressureFloor; }

    [[nodiscard]] double PoissonRatio() const { return mPoissonRatio; }

    [[nodiscard]] double FailureRatio() const { return mFailureRatio; }

    [[nodiscard]] double CriticalFrictionSine() const { return mSinPhiCritical; }

    [[nodiscard]] double PeakDilatancy() const { return mSinPsi; }

    [[nodiscard]] double CohesionShift() const { return mShift; }

    [[nodiscard]] double PressureExponent() const { return mExponent; }

    [[nodiscard]] double DilatancyThreshold() const { return mobilization_threshold * mSinPhi; }

    [[nodiscard]] Dilatancy DilatancyBranch(const PrincipalVector& rStress) const;

    [[nodiscard]] double Alpha() const { return mAlpha; }

    /// Return compression-positive principal stresses and their directions, major first.
    [[nodiscard]] PrincipalSystem        DecomposeStress(Vector KratosStress) const;
    [[nodiscard]] BoundedPrincipalSystem DecomposeStressBounded(const BoundedVector<double, 6>& rStress) const;
    [[nodiscard]] PrincipalVector        PrincipalStresses(const Vector& rStress) const;

    [[nodiscard]] double E50(double Confinement) const;
    [[nodiscard]] double Eur(double Confinement) const;
    [[nodiscard]] double MeanEur(double InitialPressure, double FinalPressure) const;
    [[nodiscard]] double MeanEurDerivative(double InitialPressure, double FinalPressure) const;
    [[nodiscard]] Matrix UnitStiffness(const ConstitutiveLawDimension& rLawDimension) const;
    [[nodiscard]] Matrix ElasticMatrix(double                          MinorPrincipalStress,
                                       const ConstitutiveLawDimension& rLawDimension) const;

    /// Resolve a small principal gap or a short pressure interval across the stiffness floor.
    /// Initial stress uses Kratos signs. The engineering strain increment and returned
    /// principal stresses use positive compression. Columns of each frame are principal axes.
    /// On complete release the derivative uses the incoming principal frame.
    [[nodiscard]] std::optional<ElasticRate> RefineElasticRate(const Vector& rInitialStress,
                                                               const Matrix& rOldAxes,
                                                               const Vector& rIncrement,
                                                               const PrincipalVector& rStress,
                                                               const Matrix&          rAxes,
                                                               double Tolerance) const;

    [[nodiscard]] double        FailureSlope() const;
    [[nodiscard]] double        FailureDeviator(double MinorStress) const;
    [[nodiscard]] ShearResponse CalculateShear(double    MajorStress,
                                               double    MinorStress,
                                               Dilatancy Branch = Dilatancy::Automatic) const;

    [[nodiscard]] double      CapAspectRatio() const;
    [[nodiscard]] double      ReferenceCapModulus() const;
    [[nodiscard]] CapResponse CalculateCap(const PrincipalVector& rStress) const;
    [[nodiscard]] double      CapCompliance(double Pressure) const;
    [[nodiscard]] double      CapVolume(double InitialPressure, double FinalPressure) const;
    [[nodiscard]] double      InitialCap(const PrincipalVector& rStress) const;

private:
    [[nodiscard]] std::pair<double, double> SmallStrainDilatancy(double Mobilized) const;
    void                                    CalibrateSmallStrain(double K, double EoedRef);
    void CalibrateCap(double K0, double EoedRef);
    template <typename T>
    [[nodiscard]] T PressureFactor(T Pressure) const;
    template <typename T>
    [[nodiscard]] T IntegratedCompliance(T LowerPressure, T UpperPressure) const;
    template <typename T>
    [[nodiscard]] T CalculateMeanEur(T InitialPressure, T FinalPressure) const;
    template <typename T>
    [[nodiscard]] double MeanSlope(T InitialPressure, T FinalPressure, double Modulus) const;

    std::size_t             mPropertyId             = 0;
    double                  mAlpha                  = 0.0;
    double                  mCapAspectRatio         = 0.0;
    double                  mReferenceCapModulus    = 0.0;
    double                  mPreconsolidationStress = 0.0;
    double                  mTensileStrength        = 0.0;
    bool                    mHasTensionCutOff       = false;
    double                  mStiffnessRatio         = 0.0;
    double                  mThresholdStrain        = 0.0;
    double                  mInitialModulusRatio    = 0.0;
    double                  mE50Ref                 = 0.0;
    double                  mEurRef                 = 0.0;
    double                  mPoissonRatio           = 0.0;
    double                  mReferencePressure      = 0.0;
    double                  mPressureFloor          = 0.0;
    double                  mExponent               = 0.0;
    double                  mShift                  = 0.0;
    double                  mFailureRatio           = 0.0;
    double                  mSinPhi                 = 0.0;
    double                  mSinPsi                 = 0.0;
    static constexpr double mobilization_threshold  = 0.75; // PLAXIS Eq. 148
    double                  mSinPhiCritical         = 0.0;
};

} // namespace Kratos
