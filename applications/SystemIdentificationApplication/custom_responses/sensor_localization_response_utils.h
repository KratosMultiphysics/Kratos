//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         SystemIdentificationApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

#pragma once

// System includes

// External includes
#include <Eigen/Dense>

// Project includes
#include "includes/define.h"

// Application includes
#include "custom_utilities/boltzmann_operator.h"
#include "custom_utilities/sensor_mask_status_kd_tree.h"

namespace Kratos {
///@name Kratos Classes
///@{

class KRATOS_API(SYSTEM_IDENTIFICATION_APPLICATION) SensorLocalizationResponseUtils
{
public:
    ///@name Type definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(SensorLocalizationResponseUtils);

    ///@}
    ///@name Life cycle
    ///@{

    SensorLocalizationResponseUtils(
        SensorMaskStatusKDTree::Pointer pSensorMaskKDTree,
        const double BoltzmannBeta,
        const double RequiredNumberOfSensors,
        const double Epsilon = 0.02);

    ///@}
    ///@name Public operations
    ///@{

    double CalculateValue(const double Alpha);

    TensorAdaptor<double>::Pointer CalculateGradient(const double Alpha) const;

    TensorAdaptor<double>::Pointer GetClusterSizes() const;

    ///@}

private:
    ///@name Private member variables
    ///@{

    SensorMaskStatusKDTree::Pointer mpSensorMaskStatusKDTree;

    BoltzmannOperator mBoltzmannOperator;

    const double mRequiredNumberOfSensors;

    const double mEpsilon;

    std::vector<double> mDomainSizeRatio;

    std::vector<double> mClusterSizeRatios;

    TensorAdaptor<double>::Pointer mpSensitivities;

    bool mIsBinaryMask = false;

    std::vector<IndexType> mUniqueIndices;

    std::vector<IndexType> mElementToUniqueIndex;

    std::vector<double> mUniqueDomainSizeRatio;

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mUniqueMasksEigen;

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mWorkMatrix;

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mWorkSensMatrix;

    ///@}
    ///@name Private operations
    ///@{

    double CalculateValueBinary(const double Alpha, const double SearchRadius);

    double CalculateValueGeneral(const double Alpha, const double SearchRadius);

    ///@}
};

///@} // Kratos Classes

} /* namespace Kratos.*/