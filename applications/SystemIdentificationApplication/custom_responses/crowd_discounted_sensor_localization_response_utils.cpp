//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: SystemIdentificationApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <unordered_map>
#include <utility>

// External includes

// Project includes
#include "containers/nd_data.h"
#include "utilities/data_type_traits.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/control/smooth_clamper.h"
#include "custom_utilities/filtering/filter_function.h"
#include "system_identification_application_variables.h"

// Include base h
#include "crowd_discounted_sensor_localization_response_utils.h"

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

CrowdDiscountedSensorLocalizationResponseUtils::CrowdDiscountedSensorLocalizationResponseUtils(
    SensorMaskStatus::Pointer pSensorMaskStatus,
    const DistanceMatrix& rDistanceMatrix,
    const double BoltzmannBeta,
    const double RequiredNumberOfSensors,
    const double CrowdingRadius,
    const double CrowdingFactor,
    const std::string& rKernelFunctionType,
    const double Epsilon,
    const IndexType EchoLevel)
    : mpSensorMaskStatus(pSensorMaskStatus),
      mBoltzmannOperator(BoltzmannBeta),
      mRequiredNumberOfSensors(RequiredNumberOfSensors),
      mCrowdingRadius(CrowdingRadius),
      mCrowdingFactor(CrowdingFactor),
      mEpsilon(Epsilon),
      mEchoLevel(EchoLevel)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mpSensorMaskStatus) << "SensorMaskStatus pointer must not be null.\n";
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

    // Spatial crowding kernel K(d): K(d) = S(1 - d / R) (smooth_clamper) or f(R, d) (FilterFunction) for d < R, else 0; K_ii = 0, K_il = K_li.
    std::function<double(const double)> compute_kernel;
    if (rKernelFunctionType == "smooth_clamper") {
        SmoothClamper clamper(0.0, 1.0);
        const double radius = mCrowdingRadius;
        compute_kernel = [clamper, radius](const double Distance) {
            return (Distance < radius) ? clamper.ProjectForward(1.0 - Distance / radius) : 0.0;
        };
    } else {
        FilterFunction filter_function(rKernelFunctionType);
        const double radius = mCrowdingRadius;
        compute_kernel = [filter_function, radius](const double Distance) {
            return (Distance < radius) ? filter_function.ComputeWeight(radius, Distance) : 0.0;
        };
    }

    if (mpSensorMaskStatus->GetMasks().size1() == 0 || mpSensorMaskStatus->GetMasks().size2() == 0) {
        mpSensorMaskStatus->Update();
    }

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

    auto p_sensor_container = mpSensorMaskStatus->pGetSensorModelPart()->pNodes();
    mpSensitivities = Kratos::make_shared<TensorAdaptor<double>>(p_sensor_container, Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, p_sensor_container->size())), false);

    const auto& r_masks = mpSensorMaskStatus->GetMasks();
    const IndexType n_elements = r_masks.size1();
    const IndexType n_sensors = r_masks.size2();

    KRATOS_ERROR_IF(n_elements == 0 || n_sensors == 0)
        << "Masks must be non-empty [ n_elements = " << n_elements << ", n_sensors = " << n_sensors << " ].\n";
    KRATOS_ERROR_IF(rDistanceMatrix.GetNumberOfItems() != n_sensors)
        << "DistanceMatrix item count mismatch [ distance_matrix = " << rDistanceMatrix.GetNumberOfItems()
        << ", n_sensors = " << n_sensors << " ].\n";

    // Strictly validate and canonicalize binary masks before row deduplication.
    const double* p_masks = r_masks.data().begin();
    std::vector<std::uint8_t> binary_masks(n_elements * n_sensors);
    IndexPartition<IndexType>(n_elements).for_each([&](const auto i_element) {
        const double* p_src = p_masks + i_element * n_sensors;
        std::uint8_t* p_dst = binary_masks.data() + i_element * n_sensors;
        for (IndexType i_sensor = 0; i_sensor < n_sensors; ++i_sensor) {
            const double val = p_src[i_sensor];
            if (std::abs(val) <= 1e-15) {
                p_dst[i_sensor] = 0;
            } else if (std::abs(val - 1.0) <= 1e-15) {
                p_dst[i_sensor] = 1;
            } else {
                KRATOS_ERROR << "CrowdDiscountedSensorLocalizationResponseUtils only supports binary masks (0 or 1). "
                             << "Found value = " << val << " at element index " << i_element << ", sensor index " << i_sensor << ".\n";
            }
        }
    });

    // Deduplicate identical binary mask rows M_{k,:} = U_{u,:} in {0, 1}^{N_s} and sum ratios omega_hat_u = sum_{k: u(k)=u} omega_k.
    mElementToUniqueIndex.resize(n_elements);
    struct RowKey {
        const std::uint8_t* pRow;
        IndexType Size;
        bool operator==(const RowKey& rOther) const {
            return std::memcmp(pRow, rOther.pRow, Size) == 0;
        }
    };
    struct RowHash {
        std::size_t operator()(const RowKey& rKey) const {
            std::size_t h = 0;
            for (IndexType i_entry = 0; i_entry < rKey.Size; ++i_entry) {
                h ^= static_cast<std::size_t>(rKey.pRow[i_entry]) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            }
            return h;
        }
    };

    std::unordered_map<RowKey, IndexType, RowHash> unique_row_map;
    unique_row_map.reserve(n_elements);
    mUniqueIndices.reserve(n_elements);
    mUniqueDomainSizeRatio.reserve(n_elements);

    for (IndexType i_element = 0; i_element < n_elements; ++i_element) {
        RowKey key{binary_masks.data() + i_element * n_sensors, n_sensors};
        auto [it, inserted] = unique_row_map.emplace(key, mUniqueIndices.size());
        if (inserted) {
            mUniqueIndices.push_back(i_element);
            mUniqueDomainSizeRatio.push_back(mDomainSizeRatio[i_element]);
        } else {
            mUniqueDomainSizeRatio[it->second] += mDomainSizeRatio[i_element];
        }
        mElementToUniqueIndex[i_element] = it->second;
    }

    // Materialize unique masks as dense row-major Eigen matrix for GEMM evaluations.
    const IndexType n_unique = mUniqueIndices.size();
    mUniqueMasksEigen.resize(n_unique, n_sensors);
    for (IndexType i_unique = 0; i_unique < n_unique; ++i_unique) {
        const std::uint8_t* p_row = binary_masks.data() + mUniqueIndices[i_unique] * n_sensors;
        double* p_dst = mUniqueMasksEigen.row(i_unique).data();
        for (IndexType i_sensor = 0; i_sensor < n_sensors; ++i_sensor) {
            p_dst[i_sensor] = static_cast<double>(p_row[i_sensor]);
        }
    }

    // Build symmetric sparse CSR spatial proximity kernel when crowding discounting is active.
    if (mCrowdingFactor > 0.0) {
        std::vector<std::vector<std::pair<IndexType, double>>> rows(n_sensors);
        IndexPartition<IndexType>(n_sensors).for_each([&](const auto i_sensor) {
            auto& r_row = rows[i_sensor];
            for (IndexType j_sensor = 0; j_sensor < n_sensors; ++j_sensor) {
                if (j_sensor == i_sensor) {
                    continue;
                }
                const double d = rDistanceMatrix.GetDistance(i_sensor, j_sensor);
                if (d < mCrowdingRadius) {
                    const double w = compute_kernel(d);
                    if (w > 0.0) {
                        r_row.emplace_back(j_sensor, w);
                    }
                }
            }
        });

        mKernelRowPtr.resize(n_sensors + 1, 0);
        IndexType total_nnz = 0;
        for (IndexType i_sensor = 0; i_sensor < n_sensors; ++i_sensor) {
            mKernelRowPtr[i_sensor] = total_nnz;
            total_nnz += rows[i_sensor].size();
        }
        mKernelRowPtr[n_sensors] = total_nnz;

        mKernelColIdx.reserve(total_nnz);
        mKernelWeights.reserve(total_nnz);
        for (IndexType i_sensor = 0; i_sensor < n_sensors; ++i_sensor) {
            for (const auto& [col, weight] : rows[i_sensor]) {
                mKernelColIdx.push_back(col);
                mKernelWeights.push_back(weight);
            }
        }
    }

    mDenominators.assign(n_sensors, 1.0);
    mEffectiveWeights.assign(n_sensors, 0.0);

    KRATOS_CATCH("");
}

double CrowdDiscountedSensorLocalizationResponseUtils::CalculateValue(const double Alpha)
{
    KRATOS_TRY

    // Cutoff radius p_max = K * (1 + 40 * eps): for p > p_max, u < -40 so w ≈ 0.
    const double inv_required_sensors = 1.0 / mRequiredNumberOfSensors;
    const double search_radius = mRequiredNumberOfSensors * (1.0 + 40.0 * mEpsilon);

    KRATOS_INFO_IF("CrowdDiscountedSensorLocalizationResponseUtils", mEchoLevel > 0)
        << "Search radius = " << search_radius << ", alpha = " << Alpha
        << ", required_number_of_sensors = " << mRequiredNumberOfSensors
        << ", crowding_factor = " << mCrowdingFactor
        << ", crowding_radius = " << mCrowdingRadius
        << ", epsilon = " << mEpsilon << std::endl;

    const IndexType number_of_elements = mDomainSizeRatio.size();
    const IndexType n_unique = mUniqueIndices.size();
    const IndexType number_of_sensors = static_cast<IndexType>(mUniqueMasksEigen.cols());

    // Validate non-negative sensor statuses required by crowding denominators and weights.
    const Vector sensor_status = mpSensorMaskStatus->GetSensorStatus();
    for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
        KRATOS_ERROR_IF(sensor_status[i_sensor] < 0.0)
            << "Sensor status must be non-negative [ sensor index = " << i_sensor
            << ", sensor_status = " << sensor_status[i_sensor] << " ].\n";
    }

    // Crowd-discounted weights: D_i = 1 + gamma * sum_{l != i} K_{il} * phi_l, tilde_phi_i = phi_i / D_i (D_i = 1, tilde_phi_i = phi_i when gamma = 0).
    if (mCrowdingFactor > 0.0) {
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            double crowd_sum = 0.0;
            const IndexType row_begin = mKernelRowPtr[i_sensor];
            const IndexType row_end = mKernelRowPtr[i_sensor + 1];
            for (IndexType i_entry = row_begin; i_entry < row_end; ++i_entry) {
                crowd_sum += mKernelWeights[i_entry] * sensor_status[mKernelColIdx[i_entry]];
            }
            const double denom = 1.0 + mCrowdingFactor * crowd_sum;
            mDenominators[i_sensor] = denom;
            mEffectiveWeights[i_sensor] = sensor_status[i_sensor] / denom;
        });
    } else {
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            mDenominators[i_sensor] = 1.0;
            mEffectiveWeights[i_sensor] = sensor_status[i_sensor];
        });
    }

    // Weighted binary Hamming distance (U_{u,i}, U_{v,i} in {0, 1}): |U_{u,i} - U_{v,i}| = U_{u,i} + U_{v,i} - 2 * U_{u,i} * U_{v,i},
    // so p_uv = r_u + r_v - 2 * (U * diag(tilde_phi) * U^T)_{uv} where r_u = sum_i tilde_phi_i * U_{u,i}.
    Eigen::Map<const Eigen::VectorXd> w_eff_vec(mEffectiveWeights.data(), number_of_sensors);
    mWorkSensMatrix.resize(n_unique, number_of_sensors);
    mWorkSensMatrix.noalias() = mUniqueMasksEigen * w_eff_vec.asDiagonal();
    const Eigen::VectorXd r_vec = mWorkSensMatrix.rowwise().sum();

    mWorkMatrix.resize(n_unique, n_unique);
    mWorkMatrix.noalias() = -2.0 * (mWorkSensMatrix * mUniqueMasksEigen.transpose());

    std::vector<double> unique_cluster_sizes(n_unique, 0.0);
    const double* p_r = r_vec.data();
    const double* p_u_weights = mUniqueDomainSizeRatio.data();
    double* p_work = mWorkMatrix.data();

    // Cluster size ratios: C_hat_u = sum_v omega_hat_v * w(p_uv; alpha, eps) and store -dw/dp(p_uv) in-place in mWorkMatrix.
    IndexPartition<IndexType>(n_unique).for_each([&](const auto i_unique) {
        const double ru = p_r[i_unique];
        double* p_row = p_work + i_unique * n_unique;
        double cluster_size = 0.0;
        for (IndexType j_unique = 0; j_unique < n_unique; ++j_unique) {
            double d = p_row[j_unique] + ru + p_r[j_unique];
            if (d < 0.0) {
                d = 0.0;
            }
            if (d <= search_radius) {
                const auto [w_val, neg_dw_dp] = EvaluateClampedWeightAndNegDerivative(d, inv_required_sensors, Alpha, mEpsilon);
                p_row[j_unique] = neg_dw_dp;
                cluster_size += p_u_weights[j_unique] * w_val;
            } else {
                p_row[j_unique] = 0.0;
            }
        }
        unique_cluster_sizes[i_unique] = cluster_size;
    });

    // Scatter C_k = C_hat_{u(k)} = sum_j omega_j * w(p_kj; alpha, eps) and evaluate Boltzmann objective:
    // J = sum_k (C_k * exp(beta * C_k)) / sum_k exp(beta * C_k), g_k = dJ/dC_k = p_k * (1 + beta * (C_k - J)), p_k = exp(beta * C_k) / sum_j exp(beta * C_j).
    std::visit([&](const auto& pContainer) {
        const auto& r_container = *pContainer;
        using container_type = BareType<decltype(r_container)>;
        IndexPartition<IndexType>(number_of_elements).for_each([&](const auto i_element) {
            const double val = unique_cluster_sizes[mElementToUniqueIndex[i_element]];
            mClusterSizeRatios[i_element] = val;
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

    // Grouped unique gradient: g_hat_u = sum_{k: u(k)=u} dJ/dC_k.
    std::vector<double> grouped_grad(n_unique, 0.0);
    for (IndexType i_element = 0; i_element < number_of_elements; ++i_element) {
        grouped_grad[mElementToUniqueIndex[i_element]] += boltzmann_operator_gradient_view[i_element];
    }

    Eigen::VectorXd u_row(n_unique);
    // Form W_uv = g_hat_u * omega_hat_v * (-dw/dp(p_uv)) in-place and row sum u_row[u] = sum_v W_uv.
    IndexPartition<IndexType>(n_unique).for_each([&](const auto i_unique) {
        const double scale = grouped_grad[i_unique];
        double* p_row = p_work + i_unique * n_unique;
        double row_sum = 0.0;
        #pragma omp simd reduction(+:row_sum)
        for (IndexType j_unique = 0; j_unique < n_unique; ++j_unique) {
            const double w = p_row[j_unique] * scale * p_u_weights[j_unique];
            p_row[j_unique] = w;
            row_sum += w;
        }
        u_row[i_unique] = row_sum;
    });

    // Effective-weight gradient: uv[u] = sum_v (W_uv + W_vu),
    // dJ/d(tilde_phi_i) = -sum_{u,v} W_uv * (U_{u,i} + U_{v,i} - 2 * U_{u,i} * U_{v,i}) = -(uv^T U_{:,i} - 2 * U_{:,i}^T (W * U)_{:,i}).
    const Eigen::VectorXd uv = u_row + mWorkMatrix.colwise().sum().transpose();
    mWorkSensMatrix.noalias() = mWorkMatrix * mUniqueMasksEigen;

    std::vector<double> effective_grad(number_of_sensors, 0.0);
    IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
        effective_grad[i_sensor] = -(uv.dot(mUniqueMasksEigen.col(i_sensor)) - 2.0 * mUniqueMasksEigen.col(i_sensor).dot(mWorkSensMatrix.col(i_sensor)));
    });

    // Physical-status chain rule: d(tilde_phi_i)/d(phi_j) = delta_{ij} / D_i - gamma * (tilde_phi_i / D_i) * K_{ij}.
    // With q_i = (dJ/d(tilde_phi_i)) * tilde_phi_i / D_i and K_{ij} = K_{ji}: dJ/d(phi_j) = (dJ/d(tilde_phi_j)) / D_j - gamma * sum_{i != j} K_{ji} * q_i.
    auto sensitivity_data = mpSensitivities->ViewData();
    if (mCrowdingFactor > 0.0) {
        std::vector<double> q_vec(number_of_sensors, 0.0);
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            q_vec[i_sensor] = effective_grad[i_sensor] * mEffectiveWeights[i_sensor] / mDenominators[i_sensor];
        });

        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            double kernel_q_sum = 0.0;
            const IndexType row_begin = mKernelRowPtr[i_sensor];
            const IndexType row_end = mKernelRowPtr[i_sensor + 1];
            for (IndexType i_entry = row_begin; i_entry < row_end; ++i_entry) {
                kernel_q_sum += mKernelWeights[i_entry] * q_vec[mKernelColIdx[i_entry]];
            }
            sensitivity_data[i_sensor] = effective_grad[i_sensor] / mDenominators[i_sensor] - mCrowdingFactor * kernel_q_sum;
        });
    } else {
        IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto i_sensor) {
            sensitivity_data[i_sensor] = effective_grad[i_sensor];
        });
    }

    mIsCalculated = true;
    return value;

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer CrowdDiscountedSensorLocalizationResponseUtils::CalculateGradient(const double Alpha) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mIsCalculated) << "Please call CalculateValue before CalculateGradient.\n";

    return mpSensitivities->Clone();

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer CrowdDiscountedSensorLocalizationResponseUtils::GetClusterSizes() const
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

TensorAdaptor<double>::Pointer CrowdDiscountedSensorLocalizationResponseUtils::GetEffectiveSensorWeights() const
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
