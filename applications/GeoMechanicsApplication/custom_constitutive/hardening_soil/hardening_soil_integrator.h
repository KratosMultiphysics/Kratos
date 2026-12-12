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
    using MaterialState = HardeningSoilMaterialState;

    HardeningSoilIntegrator(const Properties&               rConstitutiveProperties,
                            const ConstitutiveLawDimension& rStressDimension);

    [[nodiscard]] MaterialState Initialize(const Vector&        rEffectiveStress,
                                           const MaterialState* pHistory = nullptr) const;
    [[nodiscard]] MaterialState Integrate(const MaterialState& rInitialState,
                                          const Vector&        rStrainIncrement,
                                          Matrix*              pTangent = nullptr) const;

private:
    [[nodiscard]] bool IsValidState(const MaterialState& rState) const;
    void               Advance(MaterialState& rState,
                               const Vector&  rIncrement,
                               bool           AtCutOff,
                               const Matrix&  rIncrementDerivative,
                               Matrix*        pSensitivity,
                               unsigned int   Depth) const;

    HardeningSoilMaterial mMaterial;
    Matrix                mUnitStiffness;
    double                mInitialVoidRatio  = 0.0;
    double                mCriticalVoidRatio = 0.0;
};

} // namespace Kratos
