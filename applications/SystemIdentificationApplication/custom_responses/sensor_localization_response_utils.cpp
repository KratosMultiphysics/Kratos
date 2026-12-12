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

// System includes
#include <algorithm>
#include <cmath>
#include <cstring>
#include <unordered_map>
#include <utility>

// External includes

// Project includes
#include "utilities/data_type_traits.h"
#include "utilities/openmp_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "containers/nd_data.h"

// Application includes
#include "custom_utilities/control/smooth_clamper.h"
#include "custom_utilities/control/sigmoidal_projection_utils.h"
#include "system_identification_application_variables.h"

// Include base h
#include "sensor_localization_response_utils.h"

namespace Kratos {

namespace {

inline std::pair<double, double> EvaluateClampedWeightAndNegDerivative(
    const double Distance,
    const double InvRequiredSensors,
    const double Alpha,
    const double Epsilon)
{
    // Normalize distance by required_number_of_sensors: x = p_kj / K.
    const double x = Distance * InvRequiredSensors;
    const double u = (1.0 - x) / Epsilon;

    // Softplus upper clamp: t = 1 - x_tilde = eps * ln(1 + exp(u)), dx_tilde/dx = sigma(u).
    // Split on sign(u) to avoid exp overflow.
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

    // Evaluate w(x_tilde; alpha) and -dw/dx_tilde with overflow/cancellation-safe branches.
    double w = 0.0;
    double neg_dw_dx_tilde = 0.0;
    if (std::abs(Alpha) <= 1e-10) {
        // Limit as alpha -> 0: w = 1 - x_tilde = t.
        w = t;
        neg_dw_dx_tilde = 1.0;
    } else if (Alpha > 0.0) {
        // Factor out exp(-alpha * x_tilde) so expm1(-alpha * t) has non-positive argument.
        const double denom = -std::expm1(-Alpha);
        const double exp_ax = std::exp(-Alpha * x_tilde);
        w = exp_ax * (-std::expm1(-Alpha * t)) / denom;
        neg_dw_dx_tilde = Alpha * exp_ax / denom;
    } else {
        // For alpha < 0 (beta = -alpha > 0), divide num/den by exp(beta) to keep args <= 0.
        const double beta = -Alpha;
        const double denom = -std::expm1(-beta);
        w = (-std::expm1(-beta * t)) / denom;
        neg_dw_dx_tilde = beta * std::exp(-beta * t) / denom;
    }

    // Chain rule: -dw/dp = (-dw/dx_tilde) * (dx_tilde/dx) * (1 / K).
    return {w, neg_dw_dx_tilde * dx_tilde_dx * InvRequiredSensors};
}

} // namespace

SensorLocalizationResponseUtils::SensorLocalizationResponseUtils(
    SensorMaskStatusKDTree::Pointer pSensorMaskKDTree,
    const double BoltzmannBeta,
    const double RequiredNumberOfSensors,
    const double Epsilon)
    : mpSensorMaskStatusKDTree(pSensorMaskKDTree),
      mBoltzmannOperator(BoltzmannBeta),
      mRequiredNumberOfSensors(RequiredNumberOfSensors),
      mEpsilon(Epsilon)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mRequiredNumberOfSensors <= 0.0)
        << "RequiredNumberOfSensors must be positive [ required_number_of_sensors = " << mRequiredNumberOfSensors << " ].\n";
    KRATOS_ERROR_IF(mEpsilon <= 0.0)
        << "Epsilon must be positive [ epsilon = " << mEpsilon << " ].\n";

    std::visit([&](const auto& pContainer) {
        const auto& r_container = *pContainer;

        using container_type = BareType<decltype(r_container)>;

        mDomainSizeRatio.resize(r_container.size());
        mClusterSizeRatios.resize(r_container.size());

        const double local_domain_size = IndexPartition<IndexType>(r_container.size()).for_each<SumReduction<double>>([&](const auto Index) {
            if constexpr(IsInList<container_type, ModelPart::ConditionsContainerType, ModelPart::ElementsContainerType>) {
                const double domain_size = (r_container.begin() + Index)->GetGeometry().DomainSize();
                mDomainSizeRatio[Index] = domain_size;
                return domain_size;
            } else {
                KRATOS_ERROR << "TODO: Fix for other container types except condition and element are required.";
                return 0.0;
            }
        });

        const double total_domain_size = pSensorMaskKDTree->GetSensorMaskStatus()->pGetSensorModelPart()->GetCommunicator().GetDataCommunicator().SumAll(local_domain_size);

        block_for_each(mDomainSizeRatio, [total_domain_size](auto& rValue) {
            rValue /= total_domain_size;
        });

    }, mpSensorMaskStatusKDTree->GetSensorMaskStatus()->pGetMaskContainer());

    auto p_sensor_container = mpSensorMaskStatusKDTree->GetSensorMaskStatus()->pGetSensorModelPart()->pNodes();
    mpSensitivities = Kratos::make_shared<TensorAdaptor<double>>(p_sensor_container, Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, p_sensor_container->size())), false);

    // Deduplicate identical mask rows and detect binary masks.
    const auto& r_masks = pSensorMaskKDTree->GetSensorMaskStatus()->GetMasks();
    const IndexType n_elements = r_masks.size1();
    const IndexType n_sensors = r_masks.size2();
    const double* p_masks = r_masks.data().begin();

    mElementToUniqueIndex.resize(n_elements);
    struct RowKey {
        const double* pRow;
        IndexType Size;
        bool operator==(const RowKey& rOther) const {
            return std::equal(pRow, pRow + Size, rOther.pRow);
        }
    };
    struct RowHash {
        std::size_t operator()(const RowKey& rKey) const {
            std::size_t h = 0;
            for (IndexType k = 0; k < rKey.Size; ++k) {
                const double val = (rKey.pRow[k] == 0.0) ? 0.0 : rKey.pRow[k];
                std::size_t bits = 0;
                std::memcpy(&bits, &val, sizeof(double));
                h ^= bits + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            }
            return h;
        }
    };

    std::unordered_map<RowKey, IndexType, RowHash> unique_row_map;
    unique_row_map.reserve(n_elements);
    mUniqueIndices.reserve(n_elements);
    mUniqueDomainSizeRatio.reserve(n_elements);

    for (IndexType i = 0; i < n_elements; ++i) {
        RowKey key{p_masks + i * n_sensors, n_sensors};
        auto [it, inserted] = unique_row_map.emplace(key, mUniqueIndices.size());
        if (inserted) {
            mUniqueIndices.push_back(i);
            mUniqueDomainSizeRatio.push_back(mDomainSizeRatio[i]);
        } else {
            mUniqueDomainSizeRatio[it->second] += mDomainSizeRatio[i];
        }
        mElementToUniqueIndex[i] = it->second;
    }

    mIsBinaryMask = (n_elements > 0 && n_sensors > 0);
    for (IndexType u = 0; u < mUniqueIndices.size() && mIsBinaryMask; ++u) {
        const double* p_row = p_masks + mUniqueIndices[u] * n_sensors;
        for (IndexType k = 0; k < n_sensors; ++k) {
            if (std::abs(p_row[k]) > 1e-15 && std::abs(p_row[k] - 1.0) > 1e-15) {
                mIsBinaryMask = false;
                break;
            }
        }
    }

    if (mIsBinaryMask) {
        const IndexType n_unique = mUniqueIndices.size();
        mUniqueMasksEigen.resize(n_unique, n_sensors);
        for (IndexType u = 0; u < n_unique; ++u) {
            const double* p_row = p_masks + mUniqueIndices[u] * n_sensors;
            double* p_dst = mUniqueMasksEigen.row(u).data();
            for (IndexType k = 0; k < n_sensors; ++k) {
                p_dst[k] = (std::abs(p_row[k] - 1.0) <= 1e-15) ? 1.0 : 0.0;
            }
        }
    }

    KRATOS_CATCH("");
}

double SensorLocalizationResponseUtils::CalculateValue(const double Alpha)
{
    KRATOS_TRY

    const double search_radius = mRequiredNumberOfSensors * (1.0 + 40.0 * mEpsilon);

    KRATOS_INFO("SensorLocalizationResponseUtils")
        << "The search radius is " << search_radius << " for alpha = " << Alpha
        << ", required_number_of_sensors = " << mRequiredNumberOfSensors
        << ", epsilon = " << mEpsilon << std::endl;

    if (mIsBinaryMask) {
        const Vector sensor_status = mpSensorMaskStatusKDTree->GetSensorMaskStatus()->GetSensorStatus();
        bool all_non_negative = true;
        for (IndexType k = 0; k < sensor_status.size(); ++k) {
            if (sensor_status[k] < 0.0) {
                all_non_negative = false;
                break;
            }
        }
        if (all_non_negative) {
            return CalculateValueBinary(Alpha, search_radius);
        }
    }

    return CalculateValueGeneral(Alpha, search_radius);

    KRATOS_CATCH("");
}

double SensorLocalizationResponseUtils::CalculateValueBinary(
    const double Alpha,
    const double SearchRadius)
{
    const double inv_required_sensors = 1.0 / mRequiredNumberOfSensors;
    const IndexType number_of_elements = mDomainSizeRatio.size();
    const IndexType n_unique = mUniqueIndices.size();
    const IndexType number_of_sensors = static_cast<IndexType>(mUniqueMasksEigen.cols());

    const Vector sensor_status = mpSensorMaskStatusKDTree->GetSensorMaskStatus()->GetSensorStatus();
    Eigen::Map<const Eigen::VectorXd> s_vec(sensor_status.data().begin(), number_of_sensors);

    mWorkSensMatrix.resize(n_unique, number_of_sensors);
    mWorkSensMatrix.noalias() = mUniqueMasksEigen * s_vec.asDiagonal();
    const Eigen::VectorXd r_vec = mWorkSensMatrix.rowwise().sum();

    mWorkMatrix.resize(n_unique, n_unique);
    mWorkMatrix.noalias() = -2.0 * (mWorkSensMatrix * mUniqueMasksEigen.transpose());

    std::vector<double> unique_cluster_sizes(n_unique, 0.0);
    const double* p_r = r_vec.data();
    const double* p_u_weights = mUniqueDomainSizeRatio.data();
    double* p_work = mWorkMatrix.data();

    IndexPartition<IndexType>(n_unique).for_each([&](const auto u) {
        const double ru = p_r[u];
        double* p_row = p_work + u * n_unique;
        double cluster_size = 0.0;
        for (IndexType v = 0; v < n_unique; ++v) {
            double d = p_row[v] + ru + p_r[v];
            if (d < 0.0) {
                d = 0.0;
            }
            if (d <= SearchRadius) {
                const auto [w_val, neg_dw_dp] = EvaluateClampedWeightAndNegDerivative(d, inv_required_sensors, Alpha, mEpsilon);
                p_row[v] = neg_dw_dp;
                cluster_size += p_u_weights[v] * w_val;
            } else {
                p_row[v] = 0.0;
            }
        }
        unique_cluster_sizes[u] = cluster_size;
    });

    const auto p_sensor_mask_status = mpSensorMaskStatusKDTree->GetSensorMaskStatus();
    std::visit([&](const auto& pContainer) {
        const auto& r_container = *pContainer;
        using container_type = BareType<decltype(r_container)>;
        IndexPartition<IndexType>(number_of_elements).for_each([&](const auto iElement) {
            const double val = unique_cluster_sizes[mElementToUniqueIndex[iElement]];
            mClusterSizeRatios[iElement] = val;
            if constexpr(IsInList<container_type, ModelPart::ConditionsContainerType, ModelPart::ElementsContainerType>) {
                (r_container.begin() + iElement)->SetValue(CLUSTER_SIZE_RATIO, val);
            }
        });
    }, p_sensor_mask_status->pGetMaskContainer());

    auto p_nd_data = Kratos::make_shared<NDData<double>>(&mClusterSizeRatios[0], DenseVector<unsigned int>(1, mClusterSizeRatios.size()), false);
    mBoltzmannOperator.Update(p_nd_data);
    const double value = mBoltzmannOperator.CalculateValue();

    auto p_boltzmann_operator_gradient = mBoltzmannOperator.CalculateGradient();
    auto boltzmann_operator_gradient_view = p_boltzmann_operator_gradient->ViewData();

    std::vector<double> grouped_grad(n_unique, 0.0);
    for (IndexType i = 0; i < number_of_elements; ++i) {
        grouped_grad[mElementToUniqueIndex[i]] += boltzmann_operator_gradient_view[i];
    }

    Eigen::VectorXd u_row(n_unique);
    IndexPartition<IndexType>(n_unique).for_each([&](const auto u) {
        const double scale = grouped_grad[u];
        double* p_row = p_work + u * n_unique;
        double row_sum = 0.0;
        #pragma omp simd reduction(+:row_sum)
        for (IndexType v = 0; v < n_unique; ++v) {
            const double w = p_row[v] * scale * p_u_weights[v];
            p_row[v] = w;
            row_sum += w;
        }
        u_row[u] = row_sum;
    });

    const Eigen::VectorXd uv = u_row + mWorkMatrix.colwise().sum().transpose();
    mWorkSensMatrix.noalias() = mWorkMatrix * mUniqueMasksEigen;

    auto sensitivity_data = mpSensitivities->ViewData();
    IndexPartition<IndexType>(number_of_sensors).for_each([&](const auto k) {
        sensitivity_data[k] = -(uv.dot(mUniqueMasksEigen.col(k)) - 2.0 * mUniqueMasksEigen.col(k).dot(mWorkSensMatrix.col(k)));
    });

    return value;
}

double SensorLocalizationResponseUtils::CalculateValueGeneral(
    const double Alpha,
    const double SearchRadius)
{
    using tls_type = std::vector<SensorMaskStatusKDTree::ResultType>;

    const double inv_required_sensors = 1.0 / mRequiredNumberOfSensors;
    const IndexType number_of_elements = mDomainSizeRatio.size();
    const IndexType n_unique = mUniqueIndices.size();

    const auto p_sensor_mask_status = mpSensorMaskStatusKDTree->GetSensorMaskStatus();
    const auto& r_sensor_mask_statuses = p_sensor_mask_status->GetMaskStatuses();
    const auto& r_mask_statuses_gradient = p_sensor_mask_status->GetMasks();
    const IndexType number_of_sensors = r_sensor_mask_statuses.size2();
    const double* p_statuses = r_sensor_mask_statuses.data().begin();
    const double* p_masks = r_mask_statuses_gradient.data().begin();

    std::vector<double> unique_cluster_sizes(n_unique, 0.0);
    std::vector<std::vector<std::pair<IndexType, double>>> neighbors(n_unique);

    IndexPartition<IndexType>(n_unique).for_each(tls_type{}, [&](const auto u, auto& rResult) {
        const IndexType i_elem = mUniqueIndices[u];
        mpSensorMaskStatusKDTree->RadiusSearch(p_statuses + i_elem * number_of_sensors, SearchRadius, rResult);

        double cluster_size = 0.0;
        auto& r_nbrs = neighbors[u];
        r_nbrs.reserve(rResult.size());
        for (const auto& r_neighbour_data : rResult) {
            const auto r_neighbour_index = r_neighbour_data.first;
            const auto r_neighbour_distance = r_neighbour_data.second;
            const auto [w_val, neg_dw_dp] = EvaluateClampedWeightAndNegDerivative(
                r_neighbour_distance, inv_required_sensors, Alpha, mEpsilon);
            const double domain_size_ratio = mDomainSizeRatio[r_neighbour_index];
            cluster_size += domain_size_ratio * w_val;
            r_nbrs.emplace_back(r_neighbour_index, domain_size_ratio * neg_dw_dp);
        }
        unique_cluster_sizes[u] = cluster_size;
    });

    std::visit([&](const auto& pContainer) {
        const auto& r_container = *pContainer;
        using container_type = BareType<decltype(r_container)>;
        IndexPartition<IndexType>(number_of_elements).for_each([&](const auto iElement) {
            const double val = unique_cluster_sizes[mElementToUniqueIndex[iElement]];
            mClusterSizeRatios[iElement] = val;
            if constexpr(IsInList<container_type, ModelPart::ConditionsContainerType, ModelPart::ElementsContainerType>) {
                (r_container.begin() + iElement)->SetValue(CLUSTER_SIZE_RATIO, val);
            }
        });
    }, p_sensor_mask_status->pGetMaskContainer());

    auto p_nd_data = Kratos::make_shared<NDData<double>>(&mClusterSizeRatios[0], DenseVector<unsigned int>(1, mClusterSizeRatios.size()), false);
    mBoltzmannOperator.Update(p_nd_data);
    const double value = mBoltzmannOperator.CalculateValue();

    auto sensitivity_data = mpSensitivities->ViewData();
    auto p_boltzmann_operator_gradient = mBoltzmannOperator.CalculateGradient();
    auto boltzmann_operator_gradient_view = p_boltzmann_operator_gradient->ViewData();

    std::vector<double> grouped_grad(n_unique, 0.0);
    for (IndexType i = 0; i < number_of_elements; ++i) {
        grouped_grad[mElementToUniqueIndex[i]] += boltzmann_operator_gradient_view[i];
    }

    const int max_threads = ParallelUtilities::GetNumThreads();
    std::vector<std::vector<double>> thread_sens(max_threads, std::vector<double>(number_of_sensors, 0.0));

    IndexPartition<IndexType>(n_unique).for_each([&](const auto u) {
        const int tid = OpenMPUtils::ThisThread();
        double* p_tls_sens = thread_sens[tid].data();
        const double g_u = grouped_grad[u];
        const double* p_i_mask = p_masks + mUniqueIndices[u] * number_of_sensors;
        for (const auto& [j_elem, weighted_coeff] : neighbors[u]) {
            const double factor = g_u * weighted_coeff;
            const double* p_j_mask = p_masks + j_elem * number_of_sensors;
            #pragma omp simd
            for (IndexType s = 0; s < number_of_sensors; ++s) {
                p_tls_sens[s] -= factor * std::abs(p_i_mask[s] - p_j_mask[s]);
            }
        }
    });

    std::fill(sensitivity_data.begin(), sensitivity_data.end(), 0.0);
    for (int t = 0; t < max_threads; ++t) {
        for (IndexType s = 0; s < number_of_sensors; ++s) {
            sensitivity_data[s] += thread_sens[t][s];
        }
    }

    return value;
}

TensorAdaptor<double>::Pointer SensorLocalizationResponseUtils::CalculateGradient(const double Alpha) const
{
    KRATOS_TRY

    return mpSensitivities->Clone();

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer SensorLocalizationResponseUtils::GetClusterSizes() const
{
    KRATOS_TRY

    auto p_result = Kratos::make_shared<TensorAdaptor<double>>(mpSensorMaskStatusKDTree->GetSensorMaskStatus()->pGetSensorModelPart()->pNodes(), Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, mpSensorMaskStatusKDTree->GetSensorMaskStatus()->GetSensorModelPart().NumberOfNodes())));
    auto result_data_view = p_result->ViewData();

    IndexPartition<IndexType>(mClusterSizeRatios.size()).for_each([&](const auto Index) {
        result_data_view[Index] = mClusterSizeRatios[Index];
    });

    return p_result;

    KRATOS_CATCH("");
}

} /* namespace Kratos.*/