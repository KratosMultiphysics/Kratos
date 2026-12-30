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

#include "custom_constitutive/cam_clay.h"

namespace Kratos::Geo
{

/// Retain the original material-point interface for Modified Cam Clay.
class KRATOS_API(GEO_MECHANICS_APPLICATION) ModifiedCamClay : public CamClay
{
public:
    explicit ModifiedCamClay(const Properties& rMaterialProperties)
        : CamClay(rMaterialProperties, Surface::Modified)
    {
    }
};

} // namespace Kratos::Geo
