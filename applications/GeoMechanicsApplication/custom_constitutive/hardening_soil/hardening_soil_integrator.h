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

#include "small_strain_overlay.h"

namespace Kratos
{
struct HardeningSoilMaterialState {
    Vector mStressVector;
    double mPlasticShearStrain     = 0.0;
    double mPreconsolidationStress = 0.0;
    double mVoidRatio              = 0.0;
    SmallStrainHistory mSmallStrain{};
};

/// Small-strain, effective-stress point update. The boundary uses Kratos signs
/// and engineering shears. Inputs are immutable, including on a failed return.
class KRATOS_API(GEO_MECHANICS_APPLICATION) HardeningSoilIntegrator
{
public:
    using MaterialState = HardeningSoilMaterialState;

    HardeningSoilIntegrator(const Properties&               rConstitutiveProperties,
                            const ConstitutiveLawDimension& rStressDimension,
                            HardeningSoilMaterial::Model Variant = HardeningSoilMaterial::Model::Standard,
                            bool ErrorControl = true);

    [[nodiscard]] MaterialState Initialize(const Vector&        rEffectiveStress,
                                           const MaterialState* pHistory = nullptr) const;
    /// pErrorLevel holds the bisection level that error control has needed for
    /// this load step. Pass it to every trial from the same initial state, so
    /// that a split is not undone between global iterations.
    [[nodiscard]] MaterialState Integrate(const MaterialState& rInitialState,
                                          const Vector&        rStrainIncrement,
                                          Matrix*              pTangent    = nullptr,
                                          unsigned int*        pErrorLevel = nullptr) const;

private:
    [[nodiscard]] bool IsValidState(const MaterialState& rState) const;
    [[nodiscard]] bool Advance(MaterialState& rState,
                               const Vector&  rIncrement,
                               bool           AtCutOff,
                               const Matrix&  rIncrementDerivative,
                               Matrix*        pSensitivity,
                               unsigned int   Depth,
                               unsigned int&  rLevel) const;
    [[nodiscard]] bool AdvanceHalves(MaterialState& rState,
                                     const Vector&  rIncrement,
                                     bool           AtCutOff,
                                     const Matrix&  rIncrementDerivative,
                                     Matrix*        pSensitivity,
                                     unsigned int   Depth,
                                     unsigned int&  rLevel) const;
    [[nodiscard]] bool SingleStep(MaterialState& rState, const Vector& rIncrement, bool AtCutOff) const;
    [[nodiscard]] bool NeedsErrorControl(const MaterialState& rInitial,
                                         const MaterialState& rCoarse,
                                         const Vector&        rIncrement,
                                         bool                 AtCutOff) const;

    HardeningSoilMaterial mMaterial;
    Matrix                mUnitStiffness;
    double                mInitialVoidRatio  = 0.0;
    double                mCriticalVoidRatio = 0.0;
    bool                  mErrorControl      = true;
};

} // namespace Kratos
