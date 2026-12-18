//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes
#include <unordered_map>

// External includes

// Project includes
#include "utilities/atomic_utilities.h"
#include "utilities/data_type_traits.h"

// Include base h
#include "geometry_metrics_tensor_adaptor.h"

namespace Kratos {

namespace GeometryMetricsTensorAdaptorHelperUtils {

DenseVector<unsigned int> GetShape(
    const unsigned int NumberOfEntities,
    const GeometryMetricsTensorAdaptor::Metric CurrentMetric)
{
    switch (CurrentMetric) {
        case GeometryMetricsTensorAdaptor::Metric::DomainSize:
        case GeometryMetricsTensorAdaptor::Metric::Length:
            return DenseVector<unsigned int>(1, NumberOfEntities);
        case GeometryMetricsTensorAdaptor::Metric::Centroid:
            DenseVector<unsigned int> shape(2);
            shape[0] = NumberOfEntities;
            shape[1] = 3;
            return shape;
    }

    return DenseVector<unsigned int>(0);
}

template<class TEntityType>
const ModelPart::GeometryType& GetGeometry(const TEntityType& rEntity)
{
    if constexpr(std::is_same_v<TEntityType, ModelPart::GeometryType>) {
        return rEntity;
    } else {
        return rEntity.GetGeometry();
    }
}

template<class TContainerType>
void FillDomainSize(
    Kratos::span<double> DataSpan,
    const TContainerType& rContainer)
{
    IndexPartition<IndexType>(rContainer.size()).for_each([&rContainer, &DataSpan](const auto Index) {
        DataSpan[Index] = GetGeometry(*(rContainer.begin() + Index)).DomainSize();
    });
}

template<class TContainerType>
void FillLength(
    Kratos::span<double> DataSpan,
    const TContainerType& rContainer)
{
    IndexPartition<IndexType>(rContainer.size()).for_each([&rContainer, &DataSpan](const auto Index) {
        DataSpan[Index] = GetGeometry(*(rContainer.begin() + Index)).Length();
    });
}

template<class TContainerType>
void FillCenteroids(
    Kratos::span<double> DataSpan,
    const TContainerType& rContainer)
{
    IndexPartition<IndexType>(rContainer.size()).for_each([&rContainer, &DataSpan](const auto Index) {
        const auto& centeroid = GetGeometry(*(rContainer.begin() + Index)).Center();
        std::copy(&centeroid[0], &centeroid[0] + 3, DataSpan.begin() + Index * 3);
    });
}

template<class TContainerType>
void FillData(
    Kratos::span<double> DataSpan,
    const GeometryMetricsTensorAdaptor::Metric CurrentMetric,
    const TContainerType& rContainer)
{
    switch (CurrentMetric) {
        case GeometryMetricsTensorAdaptor::Metric::DomainSize:
            FillDomainSize(DataSpan, rContainer);
            break;
        case GeometryMetricsTensorAdaptor::Metric::Length:
            FillLength(DataSpan, rContainer);
            break;
        case GeometryMetricsTensorAdaptor::Metric::Centroid:
            FillCenteroids(DataSpan, rContainer);
            break;
    }
}

} // namespace GeometryMetricsTensorAdaptorHelperUtils

template<class TContainerPointerType>
GeometryMetricsTensorAdaptor::GeometryMetricsTensorAdaptor(
    TContainerPointerType pContainer,
    const Metric CurrentMetric)
    : mMetric(CurrentMetric)
{
    this->mpContainer = pContainer;
    this->mpStorage = Kratos::make_shared<Storage>(GeometryMetricsTensorAdaptorHelperUtils::GetShape(pContainer->size(), mMetric));
}

GeometryMetricsTensorAdaptor::GeometryMetricsTensorAdaptor(
    const TensorAdaptor& rOther,
    const Metric CurrentMetric,
    const bool Copy)
    : BaseType(rOther, Copy),
      mMetric(CurrentMetric)
{
    KRATOS_TRY

    if (!HoldsAlternative<ModelPart::GeometryContainerType::Pointer, ModelPart::ConditionsContainerType::Pointer,
                          ModelPart::ElementsContainerType::Pointer>::Evaluate(this->GetContainer())) {
        KRATOS_ERROR << "GeometryMetricsTensorAdaptor can only be used with tensor data "
                        "having geometry, condition or element containers.";
    }

    const auto& current_shape = this->Shape();

    KRATOS_ERROR_IF(current_shape.size() < 1) << "Tensor data's first dimension should represent number of entities [ tensor adaptor = " << *this << " ].\n";

    const auto& required_shape = GeometryMetricsTensorAdaptorHelperUtils::GetShape(current_shape[0], CurrentMetric);

    for (IndexType i = 0; i < required_shape.size(); ++i) {
        KRATOS_ERROR_IF_NOT(current_shape[i] == required_shape[i])
            << "Incompatible tensor data shape [ required tensor data shape = " << required_shape
            << ", current tensor data shape = " << current_shape << ", tensor adaptor = " << *this << " ].\n";
    }

    KRATOS_CATCH("");
}

TensorAdaptor<double>::Pointer GeometryMetricsTensorAdaptor::Clone() const
{
    return Kratos::make_shared<GeometryMetricsTensorAdaptor>(*this);
}

void GeometryMetricsTensorAdaptor::CollectData()
{
    KRATOS_TRY

    std::visit([this](auto pContainer) {
        using container_type = BareType<decltype(*pContainer)>;
        if constexpr(IsInList<container_type, ModelPart::GeometryContainerType, ModelPart::ConditionsContainerType, ModelPart::ElementsContainerType>) {
            GeometryMetricsTensorAdaptorHelperUtils::FillData(this->ViewData(), this->mMetric, *pContainer);
        }

    }, this->GetContainer());

    KRATOS_CATCH("");
}

void GeometryMetricsTensorAdaptor::StoreData()
{
    KRATOS_ERROR << "StoreData method is not implemented.";
}

std::string GeometryMetricsTensorAdaptor::Info() const
{
    std::stringstream info;

    info << "GeometryMetricsTensorAdaptor:";
    info << " Metric = ";
    switch (mMetric) {
        case Metric::DomainSize: info << "DomainSize"; break;
        case Metric::Centroid  : info << "Centroid"; break;
        case Metric::Length    : info << "Length"; break;
    }
    info << ", " << BaseType::Info();
    return info.str();
}

void GeometryMetricsTensorAdaptor::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
    rSerializer.save("Metric", static_cast<int>(mMetric));
}

void GeometryMetricsTensorAdaptor::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType);
    int metric;
    rSerializer.load("Metric", metric);
    mMetric = static_cast<Metric>(metric);
}

template KRATOS_API(KRATOS_CORE) GeometryMetricsTensorAdaptor::GeometryMetricsTensorAdaptor(ModelPart::GeometryContainerType::Pointer, GeometryMetricsTensorAdaptor::Metric);
template KRATOS_API(KRATOS_CORE) GeometryMetricsTensorAdaptor::GeometryMetricsTensorAdaptor(ModelPart::ConditionsContainerType::Pointer, GeometryMetricsTensorAdaptor::Metric);
template KRATOS_API(KRATOS_CORE) GeometryMetricsTensorAdaptor::GeometryMetricsTensorAdaptor(ModelPart::ElementsContainerType::Pointer, GeometryMetricsTensorAdaptor::Metric);

} // namespace Kratos