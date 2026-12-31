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

#include "includes/properties.h"

namespace Kratos::Geo
{

/// Implicit small-strain effective-stress update in (xx,yy,zz,xy,yz,xz) order.
class KRATOS_API(GEO_MECHANICS_APPLICATION) CamClay
{
public:
    enum class Surface { Original, Modified };

    struct State {
        Vector Stress; // Effective Cauchy stress, tension positive
        double PreconsolidationPressure = 0.0;
    };

    struct Response {
        State  UpdatedState;
        Matrix Tangent;
    };

    CamClay(const Properties& rMaterialProperties, Surface YieldSurface);

    void CheckState(const State& rState) const;

    /// Engineering shear strains. Commit the returned state only after convergence.
    [[nodiscard]] Response Integrate(const State& rState, const Vector& rStrainIncrement) const;

private:
    Surface mSurface;
    double  mCriticalStateSlope       = 0.0;
    double  mCompressionSlope         = 0.0;
    double  mSwellingSlope            = 0.0;
    double  mShearModulus             = 0.0;
    double  mShearModulusOverPressure = 0.0;
    int     mMaxSubsteps              = 64;
};

} // namespace Kratos::Geo
