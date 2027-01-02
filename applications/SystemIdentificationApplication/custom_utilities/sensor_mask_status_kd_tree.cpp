//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: DigitalTwinApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes

// External includes

// Project includes

// Application includes

// Include base h
#include "sensor_mask_status_kd_tree.h"

namespace Kratos {
///@name Kratos Classes
///@{

SensorMaskStatusKDTree::SensorMaskStatusKDTree(
    SensorMaskStatus::Pointer pSensorMaskStatus,
    const IndexType LeafMaxSize,
    const IndexType EchoLevel,
    const bool UseKDTree)
    : mpSensorMaskStatus(pSensorMaskStatus),
      mLeafMaxSize(LeafMaxSize),
      mEchoLevel(EchoLevel),
      mUseKDTree(UseKDTree)
{
}

SensorMaskStatus::Pointer SensorMaskStatusKDTree::GetSensorMaskStatus() const
{
    return mpSensorMaskStatus;
}

void SensorMaskStatusKDTree::RadiusSearch(
    const Vector& rQueryPoint,
    const double Radius,
    std::vector<ResultType> &IndicesDistances) const
{
    RadiusSearch(rQueryPoint.data().begin(), Radius, IndicesDistances);
}

void SensorMaskStatusKDTree::RadiusSearch(
    const double* pQueryPoint,
    const double Radius,
    std::vector<ResultType> &IndicesDistances) const
{
    KRATOS_TRY

    if (mUseKDTree) {
        mpKDTreeIndex->radiusSearch(pQueryPoint, Radius, IndicesDistances, nanoflann::SearchParameters(0.0f, false));
    } else {
        // do the radius search manually.
        const Matrix& r_sensor_mask_status = mpSensorMaskStatus->GetMaskStatuses();
        const IndexType number_of_elements = r_sensor_mask_status.size1();
        const IndexType number_of_sensors = r_sensor_mask_status.size2();
        const double* p_data = r_sensor_mask_status.data().begin();

        IndicesDistances.clear();
        IndicesDistances.reserve(number_of_elements);

        for (unsigned int i_element = 0; i_element < number_of_elements; ++i_element) {
            const double* p_row = p_data + i_element * number_of_sensors;
            double l1_distance = 0.0;
            #pragma omp simd reduction(+:l1_distance)
            for (IndexType s = 0; s < number_of_sensors; ++s) {
                l1_distance += std::abs(pQueryPoint[s] - p_row[s]);
            }
            if (l1_distance <= Radius) {
                IndicesDistances.emplace_back(i_element, l1_distance);
            }
        }
    }

    KRATOS_CATCH("");
}

void SensorMaskStatusKDTree::Update()
{
    KRATOS_TRY

    if (mUseKDTree) {
        const Matrix& r_sensor_mask_status = mpSensorMaskStatus->GetMaskStatuses();

        mpKratosMatrixKDTreeAdapter = Kratos::make_unique<KratosMatrixKDTreeAdapter>(r_sensor_mask_status);

        mpKDTreeIndex = Kratos::make_unique<KDTreeIndexType>(
            r_sensor_mask_status.size2(), *mpKratosMatrixKDTreeAdapter,
            nanoflann::KDTreeSingleIndexAdaptorParams(mLeafMaxSize, nanoflann::KDTreeSingleIndexAdaptorFlags::None, 0));

        mpKDTreeIndex->buildIndex();

        KRATOS_INFO_IF("SensorMaskStatusKDTree", mEchoLevel > 0)
            << "Updated sensor mask status kd tree in "
            << mpSensorMaskStatus->GetSensorModelPart().FullName() << ".";
    }

    KRATOS_CATCH("");
}

} // namespace Kratos