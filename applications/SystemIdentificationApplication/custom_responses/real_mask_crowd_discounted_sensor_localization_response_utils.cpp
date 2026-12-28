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

// System includes
#include <algorithm>
#include <cmath>
#include <utility>

// External includes

// Project includes
#include "containers/nd_data.h"
#include "utilities/data_type_traits.h"
#include "utilities/openmp_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "system_identification_application_variables.h"

// Include base h
#include "real_mask_crowd_discounted_sensor_localization_response_utils.h"

namespace Kratos {

namespace {

// Computes softplus-clamped normalized dissimilarity x_tilde = 1 - eps * ln(1 + exp((1 - p / K) / eps)),
// cluster weight w(x_tilde; alpha) = (exp(-alpha * x_tilde) - exp(-alpha)) / (1 - exp(-alpha))
// (limit 1 - x_tilde at alpha = 0), and its negative derivative -dw/dp, returning {w, -dw/dp}.
// Alpha is the exponential shape/decay parameter controlling how fast w drops from 1 to 0 over [0, 1]
// (alpha > 0: rapid/convex decay; alpha = 0: linear 1 - x_tilde; alpha < 0: slow/concave decay).
inline std::pair<double, double> EvaluateClampedWeightAndNegDerivative(
    const double Distance,
    const double InvRequiredSensors,
    const double Alpha,
    const double Epsilon)
{
    // Normalized distance x = p / K and shifted argument u = (1 - x) / eps.
    const double x = Distance * InvRequiredSensors;
    const double u = (1.0 - x) / Epsilon;

    // Softplus upper clamp: t = 1 - x_tilde = eps * ln(1 + exp(u)), x_tilde = 1 - t ≈ min(x, 1), dx_tilde/dx = sigma(u) = 1 / (1 + exp(-u)).
    double t = 0.0;
    double dx_tilde_dx = 0.0;
    if (u >= 0.0) {
        const double eu = std::exp(-u);
        t = Epsilon * (u + std::log1p(eu));
        dx_tilde_dx = 1.0 / (1.0 + eu);
    } else {
        const double eu = std::exp(u);
        t = Epsilon * std::log1p(eu);
        dx_tilde_dx = eu / (1.0 + eu);
    }
    const double x_tilde = 1.0 - t;

    // Kernel w(x_tilde; alpha) = (exp(-alpha * x_tilde) - exp(-alpha)) / (1 - exp(-alpha)), -dw/dx_tilde = alpha * exp(-alpha * x_tilde) / (1 - exp(-alpha)).
    double w = 0.0;
    double neg_dw_dx_tilde = 0.0;
    if (std::abs(Alpha) <= 1e-10) {
        // Limit alpha -> 0: w = 1 - x_tilde = t, -dw/dx_tilde = 1.
        w = t;
        neg_dw_dx_tilde = 1.0;
    } else if (Alpha > 0.0) {
        // Overflow-safe form for alpha > 0: w = exp(-alpha * x_tilde) * (1 - exp(-alpha * t)) / (1 - exp(-alpha)).
        const double denom = -std::expm1(-Alpha);
        const double exp_ax = std::exp(-Alpha * x_tilde);
        w = exp_ax * (-std::expm1(-Alpha * t)) / denom;
        neg_dw_dx_tilde = Alpha * exp_ax / denom;
    } else {
        // Overflow-safe form for alpha < 0 (beta = -alpha > 0): w = (1 - exp(-beta * t)) / (1 - exp(-beta)), -dw/dx_tilde = beta * exp(-beta * t) / (1 - exp(-beta)).
        const double beta = -Alpha;
        const double denom = -std::expm1(-beta);
        w = (-std::expm1(-beta * t)) / denom;
        neg_dw_dx_tilde = beta * std::exp(-beta * t) / denom;
    }

    // Chain rule: -dw/dp = (-dw/dx_tilde) * (dx_tilde/dx) * (1 / K).
    return {w, neg_dw_dx_tilde * dx_tilde_dx * InvRequiredSensors};
}

} // namespace

RealMaskCrowdDiscountedSensorLocalizationResponseUtils::RealMaskCrowdDiscountedSensorLocalizationResponseUtils(
    SensorMaskStatus::Pointer pSensorMaskStatus,
    SpatialCrowdingKernel::Pointer pSpatialCrowdingKernel,
    const double BoltzmannBeta,
    const double RequiredNumberOfSensors,
    const double CrowdingFactor,
    const double Epsilon,
    const IndexType EchoLevel)
    : mpSensorMaskStatus(pSensorMaskStatus),
      mpSpatialCrowdingKernel(pSpatialCrowdingKernel),
      mBoltzmannOperator(BoltzmannBeta),
      mRequiredNumberOfSensors(RequiredNumberOfSensors),
      mCrowdingRadius(pSpatialCrowdingKernel ? pSpatialCrowdingKernel->GetCrowdingRadius() : 0.0),
      mCrowdingFactor(CrowdingFactor),
      mEpsilon(Epsilon),
      mEchoLevel(EchoLevel)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mpSensorMaskStatus) << "SensorMaskStatus pointer must not be null.\n";
    KRATOS_ERROR_IF_NOT(mpSpatialCrowdingKernel) << "SpatialCrowdingKernel pointer must not be null.\n";
    KRATOS_ERROR_IF(mRequiredNumberOfSensors <= 0.0)
        << "RequiredNumberOfSensors must be positive [ required_number_of_sensors = " << mRequiredNumberOfSensors << " ].\n";
    KRATOS_ERROR_IF(mEpsilon <= 0.0)
        << "Epsilon must be positive [ epsilon = " << mEpsilon << " ].\n";
    KRATOS_ERROR_IF(mCrowdingFactor < 0.0)
        << "CrowdingFactor must be non-negative [ crowding_factor = " << mCrowdingFactor << " ].\n";
    KRATOS_ERROR_IF(mCrowdingRadius < 0.0)
        << "CrowdingRadius must be non-negative [ crowding_radius = " << mCrowdingRadius << " ].\n";
    KRATOS_ERROR_IF(mCrowdingFactor > 0.0 && mCrowdingRadius <= 0.0)
        << "CrowdingRadius must be positive when CrowdingFactor > 0 [ crowding_radius = " << mCrowdingRadius << " ].\n";

    if (mpSensorMaskStatus->GetMasks().size1() == 0 || mpSensorMaskStatus->GetMasks().size2() == 0) {
        mpSensorMaskStatus->Update();
    }

    ComputeDomainSizeRatios();

    auto p_sensor_container = mpSensorMaskStatus->pGetSensorModelPart()->pNodes();
    mpSensitivities = Kratos::make_shared<TensorAdaptor<double>>(p_sensor_container, Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, p_sensor_container->size())), false);

    InitializeRealMasks(mpSpatialCrowdingKernel->GetNumberOfItems());

    const IndexType n_sensors = mpSensorMaskStatus->GetMasks().size2();
    mDenominators.assign(n_sensors, 1.0);
    mEffectiveWeights.assign(n_sensors, 0.0);

    KRATOS_CATCH("");
}

RealMaskCrowdDiscountedSensorLocalizationResponseUtils::RealMaskCrowdDiscountedSensorLocalizationResponseUtils(
    SensorMaskStatus::Pointer pSensorMaskStatus,
    const DistanceMatrix& rDistanceMatrix,
    const double BoltzmannBeta,
    const double RequiredNumberOfSensors,
    const double CrowdingRadius,
    const double CrowdingFactor,
    const std::string& rKernelFunctionType,
    const double Epsilon,
    const IndexType EchoLevel)
    : RealMaskCrowdDiscountedSensorLocalizationResponseUtils(
          pSensorMaskStatus,
          Kratos::make_shared<SpatialCrowdingKernel>(rDistanceMatrix, CrowdingRadius, rKernelFunctionType),
          BoltzmannBeta,
          RequiredNumberOfSensors,
          CrowdingFactor,
          Epsilon,
          EchoLevel)
{
}

double RealMaskCrowdDiscountedSensorLocalizationResponseUtils::CalculateValue(const double Alpha)
{
    KRATOS_TRY

    // Cutoff radius p_max = K * (1 + 40 * eps): for p > p_max, u < -40 so w ≈ 0.
    const double search_radius = mRequiredNumberOfSensors * (1.0 + 40.0 * mEpsilon);

    KRATOS_INFO_IF("RealMaskCrowdDiscountedSensorLocalizationResponseUtils", mEchoLevel > 0)
        << "Search radius = " << search_radius << ", alpha = " << Alpha
        << ", required_number_of_sensors = " << mRequiredNumberOfSensors
        << ", crowding_factor = " << mCrowdingFactor
        << ", crowding_radius = " << mCrowdingRadius
        << ", epsilon = " << mEpsilon << std::endl;

    const IndexType n_elements = mDomainSizeRatio.size();
    const IndexType number_of_sensors = mEffectiveWeights.size();

    // Validate non-negative sensor statuses required by crowding denominators and weights.
    const Vector sensor_status = mpSensorMaskStatus->GetSensorStatus();
    for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
        KRATOS_ERROR_IF(sensor_status[i_sensor] < 0.0)
            << "Sensor status must be non-negative [ sensor index = " << i_sensor
            << ", sensor_status = " << sensor_status[i_sensor] << " ].\n";
    }

    ComputeEffectiveSensorWeights(sensor_status);
    ComputeScaledMasks();

    std::vector<std::vector<std::pair<IndexType, double>>> active_upper_pairs(n_elements);
    ComputeClusterSizesAndActivePairs(Alpha, search_radius, active_upper_pairs);

    std::vector<double> boltzmann_grad(n_elements, 0.0);
    const double value = StoreClusterSizesAndEvaluateBoltzmann(boltzmann_grad);

    std::vector<double> effective_grad(number_of_sensors, 0.0);
    ComputeEffectiveWeightGradient(boltzmann_grad, active_upper_pairs, effective_grad);
    ApplyCrowdingChainRule(effective_grad);

    mIsCalculated = true;
    return value;

    KRATOS_CATCH("");
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::ComputeDomainSizeRatios()
{
    // Normalized domain-size ratio: omega_k = |Omega_k| / sum_j |Omega_j| (sum_k omega_k = 1).
    std::visit([&](const auto& pContainer) {
        const auto& r_container = *pContainer;
        using container_type = BareType<decltype(r_container)>;

        mDomainSizeRatio.resize(r_container.size());
        mClusterSizeRatios.resize(r_container.size());

        const double local_domain_size = IndexPartition<IndexType>(r_container.size()).for_each<SumReduction<double>>([&](const auto i_entity) {
            if constexpr(IsInList<container_type, ModelPart::ConditionsContainerType, ModelPart::ElementsContainerType>) {
                const double domain_size = (r_container.begin() + i_entity)->GetGeometry().DomainSize();
                mDomainSizeRatio[i_entity] = domain_size;
                return domain_size;
            } else {
                KRATOS_ERROR << "Only condition and element containers are supported.";
                return 0.0;
            }
        });

        const double total_domain_size = mpSensorMaskStatus->pGetSensorModelPart()->GetCommunicator().GetDataCommunicator().SumAll(local_domain_size);

        block_for_each(mDomainSizeRatio, [total_domain_size](auto& rValue) {
            rValue /= total_domain_size;
        });
    }, mpSensorMaskStatus->pGetMaskContainer());
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::InitializeRealMasks(const IndexType ExpectedNumberOfSensors)
{
    const auto& r_masks = mpSensorMaskStatus->GetMasks();
    const IndexType n_elements = r_masks.size1();
    const IndexType n_sensors = r_masks.size2();

    KRATOS_ERROR_IF(n_elements == 0 || n_sensors == 0)
        << "Masks must be non-empty [ n_elements = " << n_elements << ", n_sensors = " << n_sensors << " ].\n";
    KRATOS_ERROR_IF(ExpectedNumberOfSensors != n_sensors)
        << "DistanceMatrix item count mismatch [ distance_matrix = " << ExpectedNumberOfSensors
        << ", n_sensors = " << n_sensors << " ].\n";

    // Validate finite real-valued masks and allocate scaled-mask scratch buffer.
    const double* p_masks = r_masks.data().begin();
    mScaledMasks.resize(n_elements * n_sensors);
    IndexPartition<IndexType>(n_elements).for_each([&](const auto i_element) {
        const double* p_src = p_masks + i_element * n_sensors;
        for (IndexType i_sensor = 0; i_sensor < n_sensors; ++i_sensor) {
            const double val = p_src[i_sensor];
            KRATOS_ERROR_IF_NOT(std::isfinite(val))
                << "RealMaskCrowdDiscountedSensorLocalizationResponseUtils requires finite mask values. "
                << "Found value = " << val << " at element index " << i_element << ", sensor index " << i_sensor << ".\n";
        }
    });
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::ComputeEffectiveSensorWeights(const Vector& rSensorStatus)
{
    const IndexType number_of_sensors = mEffectiveWeights.size();
    // Crowd-discounted weights: D_i = 1 + gamma * sum_{l != i} K_{il} * phi_l, tilde_phi_i = phi_i / D_i (D_i = 1, tilde_phi_i = phi_i when gamma = 0).
    if (mCrowdingFactor > 0.0) {
        const auto& r_offsets = mpSpatialCrowdingKernel->GetCrowdingNeighborOffsets();
        const auto& r_indices = mpSpatialCrowdingKernel->GetCrowdingNeighborIndices();
        const auto& r_weights = mpSpatialCrowdingKernel->GetCrowdingNeighborWeights();
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            double crowd_sum = 0.0;
            const IndexType row_begin = r_offsets[i_sensor];
            const IndexType row_end = r_offsets[i_sensor + 1];
            for (IndexType i_entry = row_begin; i_entry < row_end; ++i_entry) {
                crowd_sum += r_weights[i_entry] * rSensorStatus[r_indices[i_entry]];
            }
            const double denom = 1.0 + mCrowdingFactor * crowd_sum;
            mDenominators[i_sensor] = denom;
            mEffectiveWeights[i_sensor] = rSensorStatus[i_sensor] / denom;
        });
    } else {
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            mDenominators[i_sensor] = 1.0;
            mEffectiveWeights[i_sensor] = rSensorStatus[i_sensor];
        });
    }
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::ComputeScaledMasks()
{
    const IndexType n_elements = mDomainSizeRatio.size();
    const IndexType number_of_sensors = mEffectiveWeights.size();
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    std::vector<double> scaled_eff_weights(number_of_sensors);
    for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
        scaled_eff_weights[i_sensor] = mEffectiveWeights[i_sensor] * inv_sqrt2;
    }
    // Precompute scaled masks: S_{k,i} = M_{k,i} * tilde_phi_i / sqrt(2).
    const double* p_masks = mpSensorMaskStatus->GetMasks().data().begin();
    const double* p_scaled_eff_weights = scaled_eff_weights.data();
    double* p_scaled_masks = mScaledMasks.data();
    IndexPartition<IndexType>(n_elements).for_each([&](const auto i_element) {
        const double* p_src = p_masks + i_element * number_of_sensors;
        double* p_dst = p_scaled_masks + i_element * number_of_sensors;
        #pragma omp simd
        for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
            p_dst[i_sensor] = p_src[i_sensor] * p_scaled_eff_weights[i_sensor];
        }
    });
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::ComputeClusterSizesAndActivePairs(
    const double Alpha,
    const double SearchRadius,
    std::vector<std::vector<std::pair<IndexType, double>>>& rActiveUpperPairs)
{
    const double inv_required_sensors = 1.0 / mRequiredNumberOfSensors;
    const IndexType n_elements = mDomainSizeRatio.size();
    const IndexType number_of_sensors = mEffectiveWeights.size();
    const double* p_scaled_masks = mScaledMasks.data();
    const double* p_weights = mDomainSizeRatio.data();

    // Evaluate diagonal self-weight at p = 0 and initialize C_k = omega_k * w(0; alpha, eps).
    const auto [w_zero, neg_dw_dp_zero] = EvaluateClampedWeightAndNegDerivative(0.0, inv_required_sensors, Alpha, mEpsilon);
    for (IndexType i_element = 0; i_element < n_elements; ++i_element) {
        mClusterSizeRatios[i_element] = p_weights[i_element] * w_zero;
    }

    // Symmetric upper-triangle weighted L1 dissimilarity: p_kj = sum_i tilde_phi_i |M_{k,i} - M_{j,i}| / sqrt(2) = sum_i |S_{k,i} - S_{j,i}|.
    // Balanced row pairing (i_pair, n_elements - 1 - i_pair) equalizes triangular work across threads.
    const int max_threads = ParallelUtilities::GetNumThreads();
    std::vector<std::vector<double>> thread_cluster_sizes(max_threads, std::vector<double>(n_elements, 0.0));

    auto process_upper_row = [&](const IndexType i_element, double* p_tls_cluster) {
        const double* p_k_scaled = p_scaled_masks + i_element * number_of_sensors;
        auto& r_pairs = rActiveUpperPairs[i_element];
        double k_accum = 0.0;
        for (IndexType j_element = i_element + 1; j_element < n_elements; ++j_element) {
            const double* p_j_scaled = p_scaled_masks + j_element * number_of_sensors;
            double d = 0.0;
            #pragma omp simd reduction(+:d)
            for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
                d += std::abs(p_k_scaled[i_sensor] - p_j_scaled[i_sensor]);
            }
            if (d <= SearchRadius) {
                const auto [w_val, neg_dw_dp] = EvaluateClampedWeightAndNegDerivative(d, inv_required_sensors, Alpha, mEpsilon);
                k_accum += p_weights[j_element] * w_val;
                p_tls_cluster[j_element] += p_weights[i_element] * w_val;
                r_pairs.emplace_back(j_element, neg_dw_dp);
            }
        }
        p_tls_cluster[i_element] += k_accum;
    };

    const IndexType n_pairs = n_elements / 2;
    IndexPartition<IndexType>(n_pairs).for_each([&](const auto i_pair) {
        const int tid = OpenMPUtils::ThisThread();
        double* p_tls_cluster = thread_cluster_sizes[tid].data();
        process_upper_row(i_pair, p_tls_cluster);
        const IndexType k_high = n_elements - 1 - i_pair;
        if (k_high != i_pair) {
            process_upper_row(k_high, p_tls_cluster);
        }
    });
    if (n_elements % 2 == 1) {
        process_upper_row(n_pairs, thread_cluster_sizes[0].data());
    }

    for (int i_thread = 0; i_thread < max_threads; ++i_thread) {
        for (IndexType i_element = 0; i_element < n_elements; ++i_element) {
            mClusterSizeRatios[i_element] += thread_cluster_sizes[i_thread][i_element];
        }
    }
}

double RealMaskCrowdDiscountedSensorLocalizationResponseUtils::StoreClusterSizesAndEvaluateBoltzmann(
    std::vector<double>& rBoltzmannGrad)
{
    const IndexType number_of_elements = mDomainSizeRatio.size();

    // Store C_k = sum_j omega_j * w(p_kj; alpha, eps) and evaluate Boltzmann objective:
    // J = sum_k (C_k * exp(beta * C_k)) / sum_k exp(beta * C_k), g_k = dJ/dC_k = p_k * (1 + beta * (C_k - J)), p_k = exp(beta * C_k) / sum_j exp(beta * C_j).
    std::visit([&](const auto& pContainer) {
        const auto& r_container = *pContainer;
        using container_type = BareType<decltype(r_container)>;
        IndexPartition<IndexType>(number_of_elements).for_each([&](const auto i_element) {
            const double val = mClusterSizeRatios[i_element];
            if constexpr(IsInList<container_type, ModelPart::ConditionsContainerType, ModelPart::ElementsContainerType>) {
                (r_container.begin() + i_element)->SetValue(CLUSTER_SIZE_RATIO, val);
            }
        });
    }, mpSensorMaskStatus->pGetMaskContainer());

    auto p_nd_data = Kratos::make_shared<NDData<double>>(&mClusterSizeRatios[0], DenseVector<unsigned int>(1, mClusterSizeRatios.size()), false);
    mBoltzmannOperator.Update(p_nd_data);
    const double value = mBoltzmannOperator.CalculateValue();

    auto p_boltzmann_operator_gradient = mBoltzmannOperator.CalculateGradient();
    auto boltzmann_operator_gradient_view = p_boltzmann_operator_gradient->ViewData();

    std::copy(boltzmann_operator_gradient_view.begin(), boltzmann_operator_gradient_view.end(), rBoltzmannGrad.begin());

    return value;
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::ComputeEffectiveWeightGradient(
    const std::vector<double>& rBoltzmannGrad,
    const std::vector<std::vector<std::pair<IndexType, double>>>& rActiveUpperPairs,
    std::vector<double>& rEffectiveGrad) const
{
    const IndexType n_elements = mDomainSizeRatio.size();
    const IndexType number_of_sensors = mEffectiveWeights.size();
    const double* p_masks = mpSensorMaskStatus->GetMasks().data().begin();
    const double* p_weights = mDomainSizeRatio.data();
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    const int max_threads = ParallelUtilities::GetNumThreads();

    // Effective-weight gradient over symmetric active upper pairs:
    // dJ/d(tilde_phi_i) = -sum_{k < j} (g_k * omega_j + g_j * omega_k) * (-dw/dp(p_kj)) * |M_{k,i} - M_{j,i}| / sqrt(2).
    std::vector<std::vector<double>> thread_eff_grad(max_threads, std::vector<double>(number_of_sensors, 0.0));
    IndexPartition<IndexType>(n_elements).for_each([&](const auto i_element) {
        const auto& r_pairs = rActiveUpperPairs[i_element];
        if (r_pairs.empty()) {
            return;
        }
        const int tid = OpenMPUtils::ThisThread();
        double* p_tls_grad = thread_eff_grad[tid].data();
        const double g_k = rBoltzmannGrad[i_element];
        const double w_k = p_weights[i_element];
        const double* p_k_mask = p_masks + i_element * number_of_sensors;
        for (const auto& [j_element, neg_dw_dp] : r_pairs) {
            const double factor = (g_k * p_weights[j_element] + rBoltzmannGrad[j_element] * w_k) * neg_dw_dp * inv_sqrt2;
            const double* p_j_mask = p_masks + j_element * number_of_sensors;
            #pragma omp simd
            for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
                p_tls_grad[i_sensor] -= factor * std::abs(p_k_mask[i_sensor] - p_j_mask[i_sensor]);
            }
        }
    });

    for (int i_thread = 0; i_thread < max_threads; ++i_thread) {
        for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
            rEffectiveGrad[i_sensor] += thread_eff_grad[i_thread][i_sensor];
        }
    }
}

void RealMaskCrowdDiscountedSensorLocalizationResponseUtils::ApplyCrowdingChainRule(const std::vector<double>& rEffectiveGrad)
{
    const IndexType number_of_sensors = mEffectiveWeights.size();
    // Physical-status chain rule: d(tilde_phi_i)/d(phi_j) = delta_{ij} / D_i - gamma * (tilde_phi_i / D_i) * K_{ij}.
    // With q_i = (dJ/d(tilde_phi_i)) * tilde_phi_i / D_i and K_{ij} = K_{ji}: dJ/d(phi_j) = (dJ/d(tilde_phi_j)) / D_j - gamma * sum_{i != j} K_{ji} * q_i.
    auto sensitivity_data = mpSensitivities->ViewData();
    if (mCrowdingFactor > 0.0) {
        std::vector<double> q_vec(number_of_sensors, 0.0);
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            q_vec[i_sensor] = rEffectiveGrad[i_sensor] * mEffectiveWeights[i_sensor] / mDenominators[i_sensor];
        });

        const auto& r_offsets = mpSpatialCrowdingKernel->GetCrowdingNeighborOffsets();
        const auto& r_indices = mpSpatialCrowdingKernel->GetCrowdingNeighborIndices();
        const auto& r_weights = mpSpatialCrowdingKernel->GetCrowdingNeighborWeights();
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            double kernel_q_sum = 0.0;
            const IndexType row_begin = r_offsets[i_sensor];
            const IndexType row_end = r_offsets[i_sensor + 1];
            for (IndexType i_entry = row_begin; i_entry < row_end; ++i_entry) {
                kernel_q_sum += r_weights[i_entry] * q_vec[r_indices[i_entry]];
            }
            sensitivity_data[i_sensor] = rEffectiveGrad[i_sensor] / mDenominators[i_sensor] - mCrowdingFactor * kernel_q_sum;
        });
    } else {
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            sensitivity_data[i_sensor] = rEffectiveGrad[i_sensor];
        });
    }
}

TensorAdaptor<double>::Pointer RealMaskCrowdDiscountedSensorLocalizationResponseUtils::CalculateGradient(const double Alpha) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mIsCalculated) << "Please call CalculateValue before CalculateGradient.\n";

    return mpSensitivities->Clone();

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer RealMaskCrowdDiscountedSensorLocalizationResponseUtils::GetClusterSizes() const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mIsCalculated) << "Please call CalculateValue before GetClusterSizes.\n";

    auto p_result = Kratos::make_shared<TensorAdaptor<double>>(
        mpSensorMaskStatus->pGetMaskContainer(),
        Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, mClusterSizeRatios.size())),
        false
    );
    auto result_data_view = p_result->ViewData();

    IndexPartition<IndexType>(mClusterSizeRatios.size()).for_each([&](const auto i_element) {
        result_data_view[i_element] = mClusterSizeRatios[i_element];
    });

    return p_result;

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer RealMaskCrowdDiscountedSensorLocalizationResponseUtils::GetEffectiveSensorWeights() const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mIsCalculated) << "Please call CalculateValue before GetEffectiveSensorWeights.\n";

    auto p_sensor_nodes = mpSensorMaskStatus->pGetSensorModelPart()->pNodes();
    auto p_result = Kratos::make_shared<TensorAdaptor<double>>(
        p_sensor_nodes,
        Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, mEffectiveWeights.size())),
        false
    );
    auto result_data_view = p_result->ViewData();

    IndexPartition<IndexType>(mEffectiveWeights.size()).for_each([&](const auto i_sensor) {
        result_data_view[i_sensor] = mEffectiveWeights[i_sensor];
    });

    return p_result;

    KRATOS_CATCH("");
}

} /* namespace Kratos.*/
