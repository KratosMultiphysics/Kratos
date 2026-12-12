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

namespace Kratos
{
class ConstitutiveLawDimension;

/// Material constants and equations in compression-positive principal coordinates.
class KRATOS_API(GEO_MECHANICS_APPLICATION) HardeningSoilMaterial
{
public:
    using PrincipalVector = Geo::PrincipalStresses::InternalVectorType;

    /// Gradients use (major, intermediate, minor) order on the bounded branch.
    struct ShearResponse {
        double          mHardening         = 0.0;
        double          mDilatancy         = 0.0;
        PrincipalVector mHardeningGradient = ZeroVector(3);
        PrincipalVector mDilatancyGradient = ZeroVector(3);

        [[nodiscard]] PrincipalVector FlowDirection() const;
    };

    struct CapResponse {
        double                      mDeviator         = 0.0;
        double                      mPressure         = 0.0;
        PrincipalVector             mNormal           = ScalarVector(3, 1.0 / 3.0);
        PrincipalVector             mPressureGradient = ZeroVector(3);
        BoundedMatrix<double, 3, 3> mNormalDerivative = ZeroMatrix(3, 3);
    };

    explicit HardeningSoilMaterial(const Properties& rMaterialProperties);

    [[nodiscard]] static PrincipalVector PrincipalStresses(const Vector& rKratosStress);
    [[nodiscard]] double E50(double Confinement) const;
    [[nodiscard]] double Eur(double Confinement) const;
    [[nodiscard]] double MeanEur(double InitialConfinement, double FinalConfinement) const;
    [[nodiscard]] Matrix ElasticMatrix(double Confinement, const ConstitutiveLawDimension& rDimension) const;

    [[nodiscard]] double FailureDeviator(double MinorStress) const;
    [[nodiscard]] ShearResponse CalculateShear(double MajorStress, double MinorStress, bool AtCutOff = false) const;

    [[nodiscard]] double      CapAspectRatio() const;
    [[nodiscard]] double      ReferenceCapModulus() const;
    [[nodiscard]] CapResponse CalculateCap(const PrincipalVector& rStress) const;
    [[nodiscard]] double      CapVolume(double InitialPressure, double FinalPressure) const;
    [[nodiscard]] double      InitialCap(const PrincipalVector& rStress) const;

private:
    void                 CalibrateCap(double K0, double EoedRef);
    [[nodiscard]] double PressureFactor(double Pressure) const;
    [[nodiscard]] double IntegratedCompliance(double LowerPressure, double UpperPressure) const;

    std::size_t mPropertyId             = 0;
    double      mAlpha                  = 0.0;
    double      mCapAspectRatio         = 0.0;
    double      mReferenceCapModulus    = 0.0;
    double      mPreconsolidationStress = 0.0;
    double mE50Ref            = 0.0;
    double mEurRef            = 0.0;
    double mPoissonRatio      = 0.0;
    double mReferencePressure = 0.0;
    double mPressureFloor     = 0.0;
    double mExponent          = 0.0;
    double mShift             = 0.0;
    double mFailureRatio      = 0.0;
    double mSinPhi            = 0.0;
    double mSinPsi            = 0.0;
    double mSinPhiCritical    = 0.0;
};

} // namespace Kratos
