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
 * @class InverseDistanceDiscountedSensorLocalizationResponseUtils
 * @brief Evaluates binary-mask sensor localization with radius-free inverse-distance discounting.
 * @details Discounts each sensor status using normalized pairwise distances d_{il} / d_max:
 *          K_{il} = (1 + d_{il} / d_max)^{-P} for i != l (0 on diagonal),
 *          D_i = 1 + gamma * sum_{l != i} K_{il} * phi_l, tilde_phi_i = phi_i / D_i.
 *          Uses deduplicated binary masks to evaluate weighted Hamming distances p_uv,
 *          softplus-clamped cluster weights w(p_uv; alpha, epsilon), and Boltzmann aggregation.
 */
class KRATOS_API(SYSTEM_IDENTIFICATION_APPLICATION) InverseDistanceDiscountedSensorLocalizationResponseUtils
{
public:
    ///@name Type definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(InverseDistanceDiscountedSensorLocalizationResponseUtils);

    ///@}
    ///@name Life cycle
    ///@{

    /**
     * @brief Precomputes domain ratios, unique binary masks, and normalized inverse-distance kernel.
     * @param pSensorMaskStatus Sensor mask container providing binary masks and sensor statuses.
     * @param rDistanceMatrix Symmetric pairwise sensor distance matrix.
     * @param BoltzmannBeta Boltzmann aggregation exponent applied to cluster size ratios.
     * @param RequiredNumberOfSensors Target number of distinguishing sensors K > 0.
     * @param CrowdingFactor Discounting strength gamma >= 0 (0 disables discounting).
     * @param DecayExponent Inverse-distance decay exponent P > 0.
     * @param Epsilon Softplus smoothing width > 0 for upper clamping at x = 1.
     * @param EchoLevel Verbosity level for diagnostic logging.
     */
    InverseDistanceDiscountedSensorLocalizationResponseUtils(
        SensorMaskStatus::Pointer pSensorMaskStatus,
        const DistanceMatrix& rDistanceMatrix,
        const double BoltzmannBeta,
        const double RequiredNumberOfSensors,
        const double CrowdingFactor = 1.0,
        const double DecayExponent = 2.0,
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

    /** @brief Returns cached discounted effective weights tilde_phi_i from the last CalculateValue call. */
    TensorAdaptor<double>::Pointer GetEffectiveSensorWeights() const;

    /** @brief Returns the maximum pairwise sensor distance d_max used to normalize distances. */
    double GetMaxDistance() const;

    ///@}

private:
    ///@name Private member variables
    ///@{

    SensorMaskStatus::Pointer mpSensorMaskStatus; /// Sensor mask and status source.

    BoltzmannOperator mBoltzmannOperator; /// Aggregates element cluster size ratios.

    const double mRequiredNumberOfSensors; /// Target distinguishing sensor count K.

    const double mCrowdingFactor; /// Discounting strength gamma.

    const double mDecayExponent; /// Inverse-distance decay exponent P.

    const double mEpsilon; /// Softplus smoothing width epsilon.

    const IndexType mEchoLevel; /// Logging verbosity level.

    double mMaxDistance = 0.0; /// Maximum pairwise distance d_max for normalization.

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

    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mKernelMatrix; /// Symmetric inverse-distance kernel K (n_sensors x n_sensors, zero diagonal).

    std::vector<double> mDenominators; /// Cached denominators D_i = 1 + gamma * sum_{l!=i} K_{il} phi_l.

    std::vector<double> mEffectiveWeights; /// Cached effective weights tilde_phi_i = phi_i / D_i.

    ///@}
};

///@} // Kratos Classes

} /* namespace Kratos.*/
