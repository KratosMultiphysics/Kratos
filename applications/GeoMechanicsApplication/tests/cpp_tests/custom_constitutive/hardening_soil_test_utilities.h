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

#include "geo_mechanics_application_variables.h"
#include "includes/properties.h"
#include "utilities/math_utils.h"

#include <cmath>

namespace Kratos::Testing
{
// Loose Hostun sand, Schanz et al. (1999), Table 1 and the assumptions in the HS README.
inline Properties MakeHostunProperties(double Scale = 1.0)
{
    auto result = Properties{42};
    result.SetValue(GEO_HS_E50_REF, 20000.0 * Scale);
    result.SetValue(GEO_HS_EOED_REF, 16000.0 * Scale);
    result.SetValue(GEO_HS_EUR_REF, 60000.0 * Scale);
    result.SetValue(GEO_PRESSURE_REFERENCE, 100.0 * Scale);
    result.SetValue(GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS, -0.01 * Scale);
    result.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.65);
    result.SetValue(POISSON_UNLOADING_RELOADING, 0.2);
    result.SetValue(K0_NC, 1.0 - std::sin(MathUtils<>::DegreesToRadians(34.0)));
    result.SetValue(GEO_COHESION, 0.0);
    result.SetValue(GEO_FRICTION_ANGLE, 34.0);
    result.SetValue(GEO_DILATANCY_ANGLE, 0.0);
    result.SetValue(GEO_HS_FAILURE_RATIO, 0.9);
    return result;
}

// Loose Hostun sand, Benz (2007), Table D.1.
inline Properties MakeHostunSmallStrainProperties(double Scale = 1.0)
{
    auto properties = MakeHostunProperties(Scale);
    properties.SetValue(GEO_HS_E50_REF, 12000.0 * Scale);
    properties.SetValue(K0_NC, 0.44);
    properties.SetValue(POISSON_UNLOADING_RELOADING, 0.25);
    properties.SetValue(GEO_STRESS_DEPENDENCY_EXPONENT, 0.75);
    properties.SetValue(GEO_HS_G0_REF, 67200.0 * Scale);
    properties.SetValue(GEO_HS_GAMMA_0_7, 0.0001);
    return properties;
}
} // namespace Kratos::Testing
