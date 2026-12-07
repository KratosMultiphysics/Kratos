//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

#pragma once

// System includes

// External includes

// Project includes
#include "includes/define.h"
#include "includes/model_part.h"

namespace Kratos
{

class KRATOS_API(KRATOS_CORE) AdjointUtilities
{
public:

    static void AddAdjointVariables(ModelPart& rModelPart);

    static void AddAdjointDofs(ModelPart& rModelPart);

    static void ApplyAdjointFixities(ModelPart& rModelPart);

};

} // namespace Kratos
