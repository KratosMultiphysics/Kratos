//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: SystemIdentificationApplication/license.txt
//
//  Main author:     Suneth Warnakulasuriya
//

#pragma once

// System includes

// Project includes
#include "includes/define.h"
#include "includes/model_part.h"
#include "tensor_adaptors/tensor_adaptor.h"

// Application includes
#include "custom_utilities/distance_matrix.h"

namespace Kratos
{

///@name Kratos Classes
///@{

class KRATOS_API(SYSTEM_IDENTIFICATION_APPLICATION) SensorIsolationResponseUtils
{
public:
    ///@name Type definitions
    ///@{

    using IndexType = std::size_t;

    ///@}
    ///@name Static operations
    ///@{

    static double CalculateValue(
        ModelPart& rModelPart,
        const double Radius,
        const DistanceMatrix& rDistanceMatrix,
        const double PenaltyFactor = 1.0);

    static TensorAdaptor<double>::Pointer CalculateGradient(
        ModelPart& rModelPart,
        const double Radius,
        const DistanceMatrix& rDistanceMatrix,
        const double PenaltyFactor = 1.0);

    ///@}
};

///@}
}