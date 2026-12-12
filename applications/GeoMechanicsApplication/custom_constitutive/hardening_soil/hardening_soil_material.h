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
    explicit HardeningSoilMaterial(const Properties& rMaterialProperties);

    [[nodiscard]] static Geo::PrincipalStresses::InternalVectorType PrincipalStresses(const Vector& rKratosStress);
    [[nodiscard]] double E50(double Confinement) const;
    [[nodiscard]] double Eur(double Confinement) const;
    [[nodiscard]] double MeanEur(double InitialConfinement, double FinalConfinement) const;
    [[nodiscard]] Matrix ElasticMatrix(double Confinement, const ConstitutiveLawDimension& rDimension) const;

private:
    [[nodiscard]] double PressureFactor(double Pressure) const;
    [[nodiscard]] double IntegratedCompliance(double LowerPressure, double UpperPressure) const;

    double mE50Ref            = 0.0;
    double mEurRef            = 0.0;
    double mPoissonRatio      = 0.0;
    double mReferencePressure = 0.0;
    double mPressureFloor     = 0.0;
    double mExponent          = 0.0;
    double mShift             = 0.0;
};

} // namespace Kratos
