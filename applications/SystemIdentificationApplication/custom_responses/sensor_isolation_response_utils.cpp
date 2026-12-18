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
#include <cmath>
#include <vector>

// Project includes
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/control/smooth_clamper.h"
#include "system_identification_application_variables.h"

// Include base h
#include "sensor_isolation_response_utils.h"

namespace Kratos
{

///@name Kratos Classes
///@{

double SensorIsolationResponseUtils::CalculateValue(
    ModelPart& rModelPart,
    const double Radius,
    const DistanceMatrix& rDistanceMatrix,
    const double PenaltyFactor)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(PenaltyFactor < 1.0) << "The penalty factor should be >= 1.0 [ PenaltyFactor = " << PenaltyFactor << " ]." << std::endl;

    const IndexType num_nodes = rModelPart.NumberOfNodes();
    std::vector<double> penalized_status(num_nodes);
    IndexPartition<IndexType>(num_nodes).for_each([&rModelPart, &penalized_status, PenaltyFactor](const auto Index) {
        const double status = (rModelPart.NodesBegin() + Index)->GetValue(SENSOR_STATUS);
        penalized_status[Index] = (PenaltyFactor == 1.0) ? status : std::pow(status, PenaltyFactor);
    });

    SmoothClamper clamper(0.0, 1.0);

    return IndexPartition<IndexType>(rDistanceMatrix.GetEntriesSize()).for_each<SumReduction<double>>([&rDistanceMatrix, &penalized_status, &clamper, Radius](const auto Index) {
        const auto& index_pair = rDistanceMatrix.GetIndexPair(Index);

        const auto i_index = std::get<0>(index_pair);
        const auto j_index = std::get<1>(index_pair);

        return penalized_status[i_index] * penalized_status[j_index] * clamper.ProjectForward(1 - rDistanceMatrix.GetDistance(Index) / Radius);
    });

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer SensorIsolationResponseUtils::CalculateGradient(
    ModelPart& rModelPart,
    const double Radius,
    const DistanceMatrix& rDistanceMatrix,
    const double PenaltyFactor)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(PenaltyFactor < 1.0) << "The penalty factor should be >= 1.0 [ PenaltyFactor = " << PenaltyFactor << " ]." << std::endl;

    const IndexType num_nodes = rModelPart.NumberOfNodes();
    std::vector<double> penalized_status(num_nodes);
    std::vector<double> status_derivative(num_nodes);
    IndexPartition<IndexType>(num_nodes).for_each([&rModelPart, &penalized_status, &status_derivative, PenaltyFactor](const auto Index) {
        const double status = (rModelPart.NodesBegin() + Index)->GetValue(SENSOR_STATUS);
        if (PenaltyFactor == 1.0) {
            penalized_status[Index] = status;
            status_derivative[Index] = 1.0;
        } else {
            penalized_status[Index] = std::pow(status, PenaltyFactor);
            status_derivative[Index] = PenaltyFactor * std::pow(status, PenaltyFactor - 1.0);
        }
    });

    auto p_result = Kratos::make_shared<TensorAdaptor<double>>(rModelPart.pNodes(), Kratos::make_shared<NDData<double>>(DenseVector<unsigned int>(1, num_nodes)));
    auto result_data_view = p_result->ViewData();

    SmoothClamper clamper(0.0, 1.0);

    IndexPartition<IndexType>(num_nodes).for_each([&result_data_view, &rDistanceMatrix, &penalized_status, &status_derivative, &clamper, Radius, num_nodes](const auto k) {
        double& r_value = result_data_view[k];
        if (status_derivative[k] == 0.0) {
            r_value = 0.0;
            return;
        }
        double sum = 0.0;
        for (IndexType i = 0; i < k; ++i) {
            sum += penalized_status[i] * clamper.ProjectForward(1 - rDistanceMatrix.GetDistance(i, k) / Radius);
        }
        for (IndexType i = k + 1; i < num_nodes; ++i) {
            sum += penalized_status[i] * clamper.ProjectForward(1 - rDistanceMatrix.GetDistance(i, k) / Radius);
        }
        r_value = status_derivative[k] * sum;
    });

    return p_result;

    KRATOS_CATCH("");
}

} // namespace Kratos