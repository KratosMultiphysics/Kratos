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
#include <string>
#include <vector>

// External includes
#include <Eigen/Dense>

// Project includes
#include "includes/define.h"

// Application includes
#include "custom_utilities/boltzmann_operator.h"
#include "custom_utilities/distance_matrix.h"
#include "custom_utilities/sensor_mask_status.h"

namespace Kratos {
///@name Kratos Classes
///@{

/**
 * @class CrowdDiscountedSensorLocalizationResponseUtils
 * @brief Evaluates binary-mask sensor localization with crowd-discounted sensor weights.
 * @details Discounts each sensor status by nearby active neighbors:
 *          D_i = 1 + gamma * sum_{l != i} K_{il} * phi_l, tilde_phi_i = phi_i / D_i,
 *          where K is symmetric with zero diagonal. Uses deduplicated binary masks to
 *          evaluate weighted Hamming distances p_uv, softplus-clamped cluster weights
 *          w(p_uv; alpha, epsilon), and Boltzmann aggregation over domain-size ratios.
 */
class KRATOS_API(SYSTEM_IDENTIFICATION_APPLICATION) CrowdDiscountedSensorLocalizationResponseUtils
{
public:
    ///@name Type definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(CrowdDiscountedSensorLocalizationResponseUtils);

    ///@}
    ///@name Life cycle
    ///@{

    /**
     * @brief Precomputes domain ratios, unique binary masks, and the sparse proximity kernel.
     * @param pSensorMaskStatus Sensor mask container providing binary masks and sensor statuses.
     * @param rDistanceMatrix Symmetric pairwise sensor distance matrix.
     * @param BoltzmannBeta Boltzmann aggregation exponent applied to cluster size ratios.
     * @param RequiredNumberOfSensors Target number of distinguishing sensors K > 0.
     * @param CrowdingRadius Cutoff radius R > 0 for crowding discounting (required if CrowdingFactor > 0).
     * @param CrowdingFactor Discounting strength gamma >= 0 (0 disables discounting).
     * @param rKernelFunctionType Spatial kernel type ("smooth_clamper" or FilterFunction name).
     * @param Epsilon Softplus smoothing width > 0 for upper clamping at x = 1.
     * @param EchoLevel Verbosity level for diagnostic logging.
     */
    CrowdDiscountedSensorLocalizationResponseUtils(
        SensorMaskStatus::Pointer pSensorMaskStatus,
        const DistanceMatrix& rDistanceMatrix,
        const double BoltzmannBeta,
        const double RequiredNumberOfSensors,
        const double CrowdingRadius,
        const double CrowdingFactor = 1.0,
        const std::string& rKernelFunctionType = "linear",
        const double Epsilon = 0.02,
        const IndexType EchoLevel = 0);

    ///@}
    ///@name Public operations
    ///@{

    /**
     * @brief Evaluates the response for Alpha and caches sensitivities, cluster sizes, and effective weights.
     * @param Alpha Exponential decay parameter in the cluster weight kernel.
     * @return Aggregated Boltzmann localization response value.
     */
    double CalculateValue(const double Alpha);

    /**
     * @brief Returns cached sensor-status sensitivities from the last CalculateValue call.
     * @param Alpha Unused here; kept for interface consistency with CalculateValue.
     * @return Nodal tensor adaptor containing dJ/d(phi) for each sensor.
     */
    TensorAdaptor<double>::Pointer CalculateGradient(const double Alpha) const;

    /** @brief Returns cached per-element/condition cluster size ratios from the last CalculateValue call. */
    TensorAdaptor<double>::Pointer GetClusterSizes() const;

    /** @brief Returns cached crowd-discounted effective weights tilde_phi_i from the last CalculateValue call. */
    TensorAdaptor<double>::Pointer GetEffectiveSensorWeights() const;

    ///@}

private:
    ///@name Private member variables
    ///@{

    SensorMaskStatus::Pointer mpSensorMaskStatus; /// Sensor mask and status source.

    BoltzmannOperator mBoltzmannOperator; /// Aggregates element cluster size ratios.

    const double mRequiredNumberOfSensors; /// Target distinguishing sensor count K.

    const double mCrowdingRadius; /// Spatial cutoff radius R for crowding kernel.

    const double mCrowdingFactor; /// Crowding discount strength gamma.

    const double mEpsilon; /// Softplus smoothing width epsilon.

    const IndexType mEchoLevel; /// Logging verbosity level.

    bool mIsCalculated = false; /// True after CalculateValue caches outputs.

    std::vector<double> mDomainSizeRatio; /// Normalized domain size per element/condition.

    std::vector<double> mClusterSizeRatios; /// Cached cluster size ratio per element/condition.

    TensorAdaptor<double>::Pointer mpSensitivities; /// Cached nodal sensitivities dJ/d(phi).

    std::vector<IndexType> mUniqueIndices; /// First element index for each unique mask row.

    std::vector<IndexType> mElementToUniqueIndex; /// Maps element index to unique mask index.

    std::vector<double> mUniqueDomainSizeRatio; /// Summed domain size ratio per unique mask.

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mUniqueMasksEigen; /// Unique binary masks (n_unique x n_sensors).

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mWorkMatrix; /// Scratch matrix (n_unique x n_unique) for distances/weights.

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mWorkSensMatrix; /// Scratch matrix (n_unique x n_sensors) for GEMMs.

    std::vector<IndexType> mKernelRowPtr; /// CSR row pointers for spatial proximity kernel K.

    std::vector<IndexType> mKernelColIdx; /// CSR column indices (excluding diagonal) for K.

    std::vector<double> mKernelWeights; /// CSR kernel weights K_{il} = K(d_{il}).

    std::vector<double> mDenominators; /// Cached denominators D_i = 1 + gamma * sum_l K_{il} phi_l.

    std::vector<double> mEffectiveWeights; /// Cached effective weights tilde_phi_i = phi_i / D_i.

    ///@}
};

///@} // Kratos Classes

} /* namespace Kratos.*/
