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
struct SmallStrainHistory {
    Vector mTensor;        // Physical tensor components, including tensor shear
    double mMinimum = 1.0; // Lowest primary tangent normalized by Gur
};

/// Trial data for one accepted or rejected subincrement (Benz, Chapters 6 and 7).
struct KRATOS_API(GEO_MECHANICS_APPLICATION) SmallStrainOverlay {
    SmallStrainOverlay(const HardeningSoilMaterial& rMaterial,
                       const SmallStrainHistory&    rHistory,
                       const Vector&                rIncrement,
                       const Matrix&                rIncrementDerivative,
                       const Matrix*                pSensitivity);

    [[nodiscard]] static double StationaryStiffness(const HardeningSoilMaterial& rMaterial,
                                                    const SmallStrainHistory&    rHistory);

    SmallStrainHistory mHistory;
    double             mStiffness       = 1.0;
    double             mHardening       = 1.0;
    bool               mNeedsRefinement = false;
    Matrix             mHistoryDerivative;
    Vector             mLogHardeningDerivative;
    Vector             mLogScaleDerivative;
};
} // namespace Kratos
