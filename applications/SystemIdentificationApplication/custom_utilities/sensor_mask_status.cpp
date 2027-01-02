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
#include "utilities/data_type_traits.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "system_identification_application_variables.h"

// Include base h
#include "sensor_mask_status.h"

namespace Kratos {

SensorMaskStatus::SensorMaskStatus(
    ModelPart& rSensorModelPart,
    const std::vector<TensorAdaptor<double>::Pointer>& rMaskPointersList,
    const IndexType EchoLevel)
    : mpSensorModelPart(&rSensorModelPart),
      mMaskPointersList(rMaskPointersList),
      mEchoLevel(EchoLevel)
{
}

const Matrix& SensorMaskStatus::GetMaskStatuses() const
{
    KRATOS_TRY

    if (mIsMasksInitialized && !mIsMaskStatusesUpToDate) {
        const IndexType number_of_entities = mSensorMasks.size1();
        const IndexType number_of_sensors = mSensorMasks.size2();
        mSensorMaskStatuses.resize(number_of_entities, number_of_sensors, false);

        const Vector sensor_status = GetSensorStatus();
        const double* p_masks = mSensorMasks.data().begin();
        const double* p_status = sensor_status.data().begin();
        double* p_statuses = mSensorMaskStatuses.data().begin();

        IndexPartition<IndexType>(number_of_entities).for_each([&](const auto i_entity) {
            const double* p_src = p_masks + i_entity * number_of_sensors;
            double* p_dst = p_statuses + i_entity * number_of_sensors;
            #pragma omp simd
            for (IndexType i_sensor = 0; i_sensor < number_of_sensors; ++i_sensor) {
                p_dst[i_sensor] = p_src[i_sensor] * p_status[i_sensor];
            }
        });

        mIsMaskStatusesUpToDate = true;
    }

    return mSensorMaskStatuses;

    KRATOS_CATCH("");
}

const Matrix& SensorMaskStatus::GetMasks() const
{
    return mSensorMasks;
}

const ModelPart& SensorMaskStatus::GetSensorModelPart() const
{
    return *mpSensorModelPart;
}

ModelPart * SensorMaskStatus::pGetSensorModelPart() const
{
    return mpSensorModelPart;
}

TensorAdaptor<double>::ContainerPointerType SensorMaskStatus::pGetMaskContainer() const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mMaskPointersList.empty()) << "Please provide non-empty masks list.";

    return mMaskPointersList.front()->GetContainer();

    KRATOS_CATCH("");
}

Vector SensorMaskStatus::GetSensorStatus() const
{
    KRATOS_TRY

    Vector result(GetSensorModelPart().NumberOfNodes());
    IndexPartition<IndexType>(result.size()).for_each([&](const auto Index) {
        result[Index] = (GetSensorModelPart().NodesBegin() + Index)->GetValue(SENSOR_STATUS);
    });
    return result;

    KRATOS_CATCH("")
}

void SensorMaskStatus::Update()
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mMaskPointersList.empty()) << "Please provide non-empty masks list.";

    if (!mIsMasksInitialized) {
        const auto number_of_masks = mMaskPointersList.size();
        const auto number_of_entities = mMaskPointersList.front()->Size();

        KRATOS_ERROR_IF_NOT(number_of_masks == mpSensorModelPart->NumberOfNodes())
            << "Number of nodes and number of masks mismatch [ number of nodes = "
            << mpSensorModelPart->NumberOfNodes() << ", number of masks = "
            << number_of_masks << " ].";

        mSensorMasks.resize(number_of_entities, number_of_masks, false);

        IndexPartition<IndexType>(number_of_masks).for_each([this, number_of_entities](const auto i_mask) {
            const auto& r_mask = *(this->mMaskPointersList[i_mask]);

            KRATOS_ERROR_IF_NOT(r_mask.Shape().size() == 1)
                << "Masks should be scalar tensor adaptors [ mask = " << r_mask << " ].\n";

            KRATOS_ERROR_IF_NOT(r_mask.Size() == number_of_entities)
                << "Mask number of entities mismatch [ required number of entities = "
                << number_of_entities << ", mask = " << r_mask << " ].\n";

            std::visit([this, &r_mask](auto pReferenceContainer, auto pCurrentContainer){
                using ref_container_type = BareType<decltype(*pReferenceContainer)>;
                using cur_container_type = BareType<decltype(*pCurrentContainer)>;

                if constexpr(std::is_same_v<ref_container_type, cur_container_type>) {
                    KRATOS_ERROR_IF_NOT(&*pReferenceContainer == &*pCurrentContainer)
                        << "Container mismatch in tensor adaptors [ reference tensor adaptor = "
                        << *this->mMaskPointersList.front() << ", current tensor adaptor = " << r_mask << " ].\n";
                } else {
                    KRATOS_ERROR
                        << "Container mismatch in tensor adaptors [ reference tensor adaptor = "
                        << *this->mMaskPointersList.front() << ", current tensor adaptor = " << r_mask << " ].\n";
                }

            }, this->mMaskPointersList.front()->GetContainer(), r_mask.GetContainer());

            const auto mask_data = r_mask.ViewData();

            for (IndexType i_entity = 0; i_entity < number_of_entities; ++i_entity) {
                this->mSensorMasks(i_entity, i_mask) = mask_data[i_entity];
            }
        });

        mIsMasksInitialized = true;
    }

    // Mark weighted mask-status matrix stale so it is recomputed lazily only if requested.
    mIsMaskStatusesUpToDate = false;

    KRATOS_INFO_IF("SensorMaskStatus", mEchoLevel > 0)
        << "Updated sensor mask status in "
        << mpSensorModelPart->FullName() << ".";

    KRATOS_CATCH("");
}

} // namespace Kratos