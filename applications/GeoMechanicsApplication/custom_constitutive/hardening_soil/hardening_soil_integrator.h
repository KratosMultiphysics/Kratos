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

#include "hardening_soil_material.h"

namespace Kratos
{
struct HardeningSoilMaterialState {
    Vector mStressVector;
    double mPlasticShearStrain     = 0.0;
    double mPreconsolidationStress = 0.0;
    double mVoidRatio              = 0.0;
};

/// Small-strain, effective-stress point update. The boundary uses Kratos signs
/// and engineering shears. Inputs are immutable, including on a failed return.
class KRATOS_API(GEO_MECHANICS_APPLICATION) HardeningSoilIntegrator
{
public:
    HardeningSoilIntegrator(const Properties& rMaterialProperties, const ConstitutiveLawDimension& rDimension);

    [[nodiscard]] HardeningSoilMaterialState Initialize(const Vector& rStressVector,
                                                        const HardeningSoilMaterialState* pHistory = nullptr) const;
    [[nodiscard]] HardeningSoilMaterialState Integrate(const HardeningSoilMaterialState& rInitialState,
                                                       const Vector& rStrainIncrement,
                                                       Matrix*       pTangent = nullptr) const;

private:
    [[nodiscard]] bool IsValidState(const HardeningSoilMaterialState& rState) const;
    void               Advance(HardeningSoilMaterialState& rState,
                               const Vector&               rIncrement,
                               bool                        AtCutOff,
                               const Matrix&               rIncrementDerivative,
                               Matrix*                     pSensitivity,
                               unsigned int                Depth) const;

    HardeningSoilMaterial mMaterial;
    Matrix                mUnitStiffness;
    double                mInitialVoidRatio  = 0.0;
    double                mCriticalVoidRatio = 0.0;
};

} // namespace Kratos
