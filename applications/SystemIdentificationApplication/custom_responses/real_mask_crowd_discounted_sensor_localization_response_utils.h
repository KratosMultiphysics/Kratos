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
#include <utility>
#include <vector>

// External includes

// Project includes
#include "includes/define.h"

// Application includes
#include "custom_utilities/boltzmann_operator.h"
#include "custom_utilities/distance_matrix.h"
#include "custom_utilities/sensor_mask_status.h"
#include "custom_utilities/spatial_crowding_kernel.h"

namespace Kratos {
///@name Kratos Classes
///@{

/**
 * @class RealMaskCrowdDiscountedSensorLocalizationResponseUtils
 * @brief Evaluates real-valued-mask sensor localization with crowd-discounted sensor weights.
 * @details Discounts each sensor status by nearby active neighbors:
 *          D_i = 1 + gamma * sum_{l != i} K_{il} * phi_l, tilde_phi_i = phi_i / D_i,
 *          where K is symmetric with zero diagonal. Evaluates normalized weighted L1 dissimilarities
 *          p_kj = sum_i tilde_phi_i |M_{ki} - M_{ji}| / sqrt(2), softplus-clamped cluster weights
 *          w(p_kj; alpha, epsilon), and Boltzmann aggregation directly over real-valued masks.
 */
class KRATOS_API(SYSTEM_IDENTIFICATION_APPLICATION) RealMaskCrowdDiscountedSensorLocalizationResponseUtils
{
public:
    ///@name Type definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(RealMaskCrowdDiscountedSensorLocalizationResponseUtils);

    ///@}
    ///@name Life cycle
    ///@{

    /**
     * @brief Precomputes domain ratios and real-valued masks using a shared spatial crowding kernel.
     * @param pSensorMaskStatus Sensor mask container providing real-valued masks and sensor statuses.
     * @param pSpatialCrowdingKernel Shared precomputed sparse spatial crowding kernel.
     * @param BoltzmannBeta Boltzmann aggregation exponent applied to cluster size ratios.
     * @param RequiredNumberOfSensors Target weighted dissimilarity scale K > 0.
     * @param CrowdingFactor Discounting strength gamma >= 0 (0 disables discounting).
     * @param Epsilon Softplus smoothing width > 0 for upper clamping at x = 1.
     * @param EchoLevel Verbosity level for diagnostic logging.
     */
    RealMaskCrowdDiscountedSensorLocalizationResponseUtils(
        SensorMaskStatus::Pointer pSensorMaskStatus,
        SpatialCrowdingKernel::Pointer pSpatialCrowdingKernel,
        const double BoltzmannBeta,
        const double RequiredNumberOfSensors,
        const double CrowdingFactor = 1.0,
        const double Epsilon = 0.02,
        const IndexType EchoLevel = 0);

    /**
     * @brief Precomputes domain ratios, real-valued masks, and the sparse proximity kernel.
     * @param pSensorMaskStatus Sensor mask container providing real-valued masks and sensor statuses.
     * @param rDistanceMatrix Symmetric pairwise sensor distance matrix.
     * @param BoltzmannBeta Boltzmann aggregation exponent applied to cluster size ratios.
     * @param RequiredNumberOfSensors Target weighted dissimilarity scale K > 0.
     * @param CrowdingRadius Cutoff radius R > 0 for crowding discounting (required if CrowdingFactor > 0).
     * @param CrowdingFactor Discounting strength gamma >= 0 (0 disables discounting).
     * @param rKernelFunctionType Spatial kernel type ("smooth_clamper" or FilterFunction name).
     * @param Epsilon Softplus smoothing width > 0 for upper clamping at x = 1.
     * @param EchoLevel Verbosity level for diagnostic logging.
     */
    RealMaskCrowdDiscountedSensorLocalizationResponseUtils(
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
     * @param Alpha Exponential shape/decay parameter in the cluster weight kernel.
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

    const double mRequiredNumberOfSensors; /// Target dissimilarity normalization scale K.

    const double mCrowdingRadius; /// Spatial cutoff radius R for crowding kernel.

    const double mCrowdingFactor; /// Crowding discount strength gamma.

    const double mEpsilon; /// Softplus smoothing width epsilon.

    const IndexType mEchoLevel; /// Logging verbosity level.

    bool mIsCalculated = false; /// True after CalculateValue caches outputs.

    std::vector<double> mDomainSizeRatio; /// Normalized domain size per element/condition.

    std::vector<double> mClusterSizeRatios; /// Cached cluster size ratio per element/condition.

    TensorAdaptor<double>::Pointer mpSensitivities; /// Cached nodal sensitivities dJ/d(phi).

    std::vector<double> mScaledMasks; /// Scratch scaled masks S_{k,i} = M_{k,i} * tilde_phi_i / sqrt(2).

    SpatialCrowdingKernel::Pointer mpSpatialCrowdingKernel; /// Shared spatial crowding kernel K_{il}.

    std::vector<double> mDenominators; /// Cached denominators D_i = 1 + gamma * sum_l K_{il} phi_l.

    std::vector<double> mEffectiveWeights; /// Cached effective weights tilde_phi_i = phi_i / D_i.

    ///@}
    ///@name Private operations
    ///@{

    void ComputeDomainSizeRatios();

    void InitializeRealMasks(const IndexType ExpectedNumberOfSensors);

    void ComputeEffectiveSensorWeights(const Vector& rSensorStatus);

    void ComputeScaledMasks();

    void ComputeClusterSizesAndActivePairs(
        const double Alpha,
        const double SearchRadius,
        std::vector<std::vector<std::pair<IndexType, double>>>& rActiveUpperPairs);

    double StoreClusterSizesAndEvaluateBoltzmann(
        std::vector<double>& rBoltzmannGrad);

    void ComputeEffectiveWeightGradient(
        const std::vector<double>& rBoltzmannGrad,
        const std::vector<std::vector<std::pair<IndexType, double>>>& rActiveUpperPairs,
        std::vector<double>& rEffectiveGrad) const;

    void ApplyCrowdingChainRule(const std::vector<double>& rEffectiveGrad);

    ///@}
};

///@} // Kratos Classes

} /* namespace Kratos.*/
