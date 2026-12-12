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

/// Small-strain Modified Cam Clay at one material point, with compression-positive pressures.
class KRATOS_API(GEO_MECHANICS_APPLICATION) ModifiedCamClay
{
public:
    struct State {
        Vector Stress; // Effective Cauchy stress, tension positive
        double PreconsolidationPressure = 0.0;
    };

    struct Response {
        State  UpdatedState;
        Matrix Tangent;
    };

    explicit ModifiedCamClay(const Properties& rMaterialProperties);

    /// Use engineering shear strains. Commit the returned state only after convergence.
    [[nodiscard]] Response Integrate(const State& rState, const Vector& rStrainIncrement) const;

private:
    double mCriticalStateSlope = 0.0;
    double mCompressionSlope   = 0.0;
    double mSwellingSlope      = 0.0;
    double mShearModulus       = 0.0;
};

} // namespace Kratos::Geo
