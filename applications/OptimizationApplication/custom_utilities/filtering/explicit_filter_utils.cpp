//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//
//  Main authors:    Baumgaertner Daniel
//                   Aditya Ghantasala
//                   Suneth Warnakulasuriya
//

// System includes
#include <sstream>
#include <type_traits>

// Project includes
#include "utilities/atomic_utilities.h"
#include "utilities/builtin_timer.h"
#include "utilities/model_part_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_utilities/optimization_utils.h"

// Include base h
#include "explicit_filter_utils.h"

namespace Kratos {

namespace ExplicitFilterUtilsHelperUtilities
{
template<class TContainerType>
void CalculateNodalDomainSizes(
    std::vector<double>& rNodalDomainSizes,
    const TContainerType& rContainer,
    const ModelPart::NodesContainerType& rNodes)
{
    rNodalDomainSizes.resize(rNodes.size());
    std::fill(rNodalDomainSizes.begin(), rNodalDomainSizes.end(), 0.0);

    IndexPartition<IndexType>(rContainer.size()).for_each([&rNodes, &rContainer, &rNodalDomainSizes](const IndexType Index) {
        const auto& r_geometry = (rContainer.begin() + Index)->GetGeometry();
        const double nodal_domain_size = r_geometry.DomainSize() / r_geometry.size();
        for (const auto& r_node : r_geometry) {
            const auto node_ptr = rNodes.find(r_node.Id());
            if (node_ptr != rNodes.end()) {
                const IndexType node_index = std::distance(rNodes.begin(), node_ptr);
                AtomicAdd<double>(rNodalDomainSizes[node_index], nodal_domain_size);
            } else {
                KRATOS_ERROR << "Node with id " << r_node.Id() << " not found.";
            }
        }
    });
}

struct NodeCloudsType
{
    template<class TEntityType>
    static inline double GetDomainSize(
        const TEntityType& rPoint,
        const std::vector<double>& rNodalDomainSizes,
        const ModelPart::NodesContainerType& rNodes)
    {
        if constexpr(!std::is_same_v<TEntityType, ModelPart::NodeType>) {
            KRATOS_ERROR << "Point / node clouds should only be used with nodes.";
        }
        return 1.0;
    }

    static inline double Compute(
        const double Value,
        const double DomainSize)
    {
        return Value;
    }
};

struct MeshIndependentType
{
    template<class TEntityType>
    static inline double GetDomainSize(
        const TEntityType& rEntity,
        const std::vector<double>& rNodalDomainSizes,
        const ModelPart::NodesContainerType& rNodes)
    {
        if constexpr(std::is_same_v<TEntityType, ModelPart::NodeType>) {
            auto node_itr = rNodes.find(rEntity.Id());
            KRATOS_ERROR_IF(node_itr == rNodes.end()) << "Node with " << rEntity.Id() << " not found in the model part nodes.";
            return rNodalDomainSizes[std::distance(rNodes.begin(), node_itr)];
        } else {
            return rEntity.GetGeometry().DomainSize();
        }
    }

    static inline double Compute(
        const double Value,
        const double DomainSize)
    {
        return Value;
    }
};

struct MeshDependentType
{
    template<class TEntityType>
    static inline double GetDomainSize(
        const TEntityType& rEntity,
        const std::vector<double>& rNodalDomainSizes,
        const ModelPart::NodesContainerType& rNodes)
    {
        if constexpr(std::is_same_v<TEntityType, ModelPart::NodeType>) {
            auto node_itr = rNodes.find(rEntity.Id());
            KRATOS_ERROR_IF(node_itr == rNodes.end()) << "Node with " << rEntity.Id() << " not found in the model part nodes.";
            return rNodalDomainSizes[std::distance(rNodes.begin(), node_itr)];
        } else {
            return rEntity.GetGeometry().DomainSize();
        }
    }

    static inline double Compute(
        const double Value,
        const double DomainSize)
    {
        return Value / DomainSize;
    }
};

template <class TMeshDependencyType, class TContainerType>
double ComputeWeights(
    const ExplicitNeighborSearch<TContainerType>& rNeighborSearch,
    const FilterFunction& rFilterFunction,
    const ExplicitDamping<TContainerType>& rDamping,
    const double Radius,
    const IndexType Index,
    const std::vector<double>& rNodalDomainSizes,
    const ModelPart::NodesContainerType& rNodes,
    typename ExplicitFilterUtils<TContainerType>::KDTreeThreadLocalStorage& rTLS)
{
    KRATOS_TRY

    // search for entities within radius
    rNeighborSearch.Search(Index, Radius, rTLS);

    const auto& r_neighbour_indices_and_distances = rTLS.mNeighbourIndicesAndSquaredDistances;
    const auto& r_neighbour_entity_pointers = rTLS.mNeighbourEntityPoints;
    auto& r_list_of_weights = rTLS.mListOfWeights;

    const IndexType number_of_neighbors = r_neighbour_indices_and_distances.size();
    r_list_of_weights.resize(number_of_neighbors);

    double sum_of_weights = 0.0;

    for (IndexType i = 0; i < number_of_neighbors; ++i) {
        const auto& r_neighbour_info = r_neighbour_indices_and_distances[i];
        const double domain_size = TMeshDependencyType::GetDomainSize(*r_neighbour_entity_pointers[i], rNodalDomainSizes, rNodes);
        const double filter_weight = rFilterFunction.ComputeWeight(Radius, std::sqrt(r_neighbour_info.second)) * domain_size;
        r_list_of_weights[i] = filter_weight;
        sum_of_weights += filter_weight;
    }

    rDamping.Apply(rTLS.mListOfDampedWeights, r_list_of_weights, Index, number_of_neighbors, r_neighbour_entity_pointers);

    return sum_of_weights;

    KRATOS_CATCH("");
}

}; // namespace ExplicitFilterUtilsHelperUtilities

template<class TContainerType>
ExplicitFilterUtils<TContainerType>::ExplicitFilterUtils(
    const ModelPart& rModelPart,
    const std::string& rKernelFunctionType,
    const IndexType MaxLeafSize,
    const IndexType EchoLevel,
    const bool NodeCloudMesh,
    const bool StoreFilteringMatrix,
    const std::string& rNeighborSearchStrategy)
    : mrModelPart(rModelPart),
      mLeafMaxSize(MaxLeafSize),
      mEchoLevel(EchoLevel),
      mNeighborSearchStrategy(rNeighborSearchStrategy),
      mNodeCloudMesh(NodeCloudMesh),
      mStoreFilteringMatrix(StoreFilteringMatrix)
{
    KRATOS_TRY

    mpKernelFunction = Kratos::make_unique<FilterFunction>(rKernelFunctionType);

    if (rNeighborSearchStrategy == "euclidean") {
        mpNeighborSearch = Kratos::make_unique<EuclideanNeighborSearch<TContainerType>>(mLeafMaxSize);
    } else if (rNeighborSearchStrategy == "topological") {
        KRATOS_ERROR_IF(NodeCloudMesh)
            << "Topological neighbor search cannot be used together with node_cloud_mesh = true. "
            << "Please use neighbor_search_strategy = \"euclidean\" for node clouds.\n";
        mpNeighborSearch = Kratos::make_unique<TopologicalNeighborSearch<TContainerType>>();
    } else {
        KRATOS_ERROR << "Unsupported neighbor search strategy = \"" << rNeighborSearchStrategy
                     << "\". Supported strategies are \"euclidean\" and \"topological\".\n";
    }

    KRATOS_CATCH("");
}

template<class TContainerType>
void ExplicitFilterUtils<TContainerType>::SetRadius(TensorAdaptor<double>::Pointer pTensorAdaptor)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(pTensorAdaptor->Shape().size() == 1)
        << "Only scalar values are allowed for the filter radius tensor adaptor."
        << "Provided tensor adaptor = " << *pTensorAdaptor << ".\n";

    if (std::holds_alternative<ModelPart::NodesContainerType::Pointer>(pTensorAdaptor->GetContainer())) {
        const auto& r_container = *(std::get<ModelPart::NodesContainerType::Pointer>(pTensorAdaptor->GetContainer()));
        KRATOS_ERROR_IF_NOT(&r_container == &mrModelPart.Nodes() || &r_container == &mrModelPart.GetCommunicator().LocalMesh().Nodes())
            << "Filter radius tensor adaptor container and filter model part mismatch."
            << "\n\tFilter = " << *this
            << "\n\tTensorAdaptor = " << *pTensorAdaptor;
    } else if (std::holds_alternative<ModelPart::ConditionsContainerType::Pointer>(pTensorAdaptor->GetContainer())) {
        const auto& r_container = *(std::get<ModelPart::ConditionsContainerType::Pointer>(pTensorAdaptor->GetContainer()));
        KRATOS_ERROR_IF_NOT(&r_container == &mrModelPart.Conditions())
            << "Filter radius tensor adaptor container and filter model part mismatch."
            << "\n\tFilter = " << *this
            << "\n\tTensorAdaptor = " << *pTensorAdaptor;
    } else if (std::holds_alternative<ModelPart::ElementsContainerType::Pointer>(pTensorAdaptor->GetContainer())) {
        const auto& r_container = *(std::get<ModelPart::ElementsContainerType::Pointer>(pTensorAdaptor->GetContainer()));
        KRATOS_ERROR_IF_NOT(&r_container == &mrModelPart.Elements())
            << "Filter radius tensor adaptor container and filter model part mismatch."
            << "\n\tFilter = " << *this
            << "\n\tTensorAdaptor = " << *pTensorAdaptor;
    } else {
        KRATOS_ERROR << "Unsupported container type is found in the tensor adaptor. Only supports nodal, condition or elemental tensor adaptors [ tensor adaptor = "
                     << *pTensorAdaptor << " ].\n";
    }

    mpFilterRadiusTensorAdaptor = pTensorAdaptor;

    KRATOS_CATCH("");
}

template<class TContainerType>
TensorAdaptor<double>::Pointer ExplicitFilterUtils<TContainerType>::GetRadius() const
{
    return mpFilterRadiusTensorAdaptor;
}

template<class TContainerType>
void ExplicitFilterUtils<TContainerType>::SetDamping(typename ExplicitDamping<TContainerType>::Pointer pExplicitDamping)
{
    mpDamping = pExplicitDamping;
}

template<class TContainerType>
void ExplicitFilterUtils<TContainerType>::ExplicitFilterUtils::Update()
{
    KRATOS_TRY

    BuiltinTimer timer;

    const auto& r_container = ModelPartUtils::GetContainer<TContainerType>(mrModelPart);

    mpNeighborSearch->Update(mrModelPart, r_container);

    if constexpr(std::is_same_v<TContainerType, ModelPart::NodesContainerType>) {
        if (!mNodeCloudMesh) {
            const auto& r_nodes = mrModelPart.Nodes();
            const auto& r_conditions = mrModelPart.Conditions();
            const IndexType number_of_conditions = r_conditions.size();

            const auto& r_elements = mrModelPart.Elements();
            const IndexType number_of_elements = r_elements.size();

            if (number_of_elements > 0) {
                ExplicitFilterUtilsHelperUtilities::CalculateNodalDomainSizes(mNodalDomainSizes, r_elements, r_nodes);
            } else if (number_of_conditions > 0) {
                ExplicitFilterUtilsHelperUtilities::CalculateNodalDomainSizes(mNodalDomainSizes, r_conditions, r_nodes);
            } else {
                KRATOS_ERROR << "Nodal mapping requires atleast either conditions or elements to be present in "
                            << mrModelPart.FullName() << ".\n";
            }
        }
    }

    if (mStoreFilteringMatrix) {
        if (mNodeCloudMesh) {
            ComputeForwardFilteringMatrix<ExplicitFilterUtilsHelperUtilities::NodeCloudsType>();
        } else {
            ComputeForwardFilteringMatrix<ExplicitFilterUtilsHelperUtilities::MeshIndependentType>();
        }

        // release the memory of the neighbor search structure.
        mpNeighborSearch->Release();
    }

    KRATOS_INFO_IF("ExplicitFilterUtils", mEchoLevel > 0) << "Updated filter in: " << timer.ElapsedSeconds() << " s" << std::endl;

    KRATOS_CATCH("");
}

template<class TContainerType>
void ExplicitFilterUtils<TContainerType>::CheckField(const TensorAdaptor<double>& rTensorAdaptor) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mpFilterRadiusTensorAdaptor.get() == nullptr)
        << "The filter radius tensor adaptor not set. "
        << "Please set it using SetRadius method.\n\t Filter = "
        << *this;

    if (std::holds_alternative<ModelPart::NodesContainerType::Pointer>(rTensorAdaptor.GetContainer())) {
        const auto& r_container = *(std::get<ModelPart::NodesContainerType::Pointer>(rTensorAdaptor.GetContainer()));
        KRATOS_ERROR_IF_NOT(&r_container == &mrModelPart.Nodes() || &r_container == &mrModelPart.GetCommunicator().LocalMesh().Nodes())
            << "Filter radius tensor adaptor container and filter model part mismatch."
            << "\n\tFilter = " << *this
            << "\n\tTensorAdaptor = " << rTensorAdaptor;
    } else if (std::holds_alternative<ModelPart::ConditionsContainerType::Pointer>(rTensorAdaptor.GetContainer())) {
        const auto& r_container = *(std::get<ModelPart::ConditionsContainerType::Pointer>(rTensorAdaptor.GetContainer()));
        KRATOS_ERROR_IF_NOT(&r_container == &mrModelPart.Conditions())
            << "Filter radius tensor adaptor container and filter model part mismatch."
            << "\n\tFilter = " << *this
            << "\n\tTensorAdaptor = " << rTensorAdaptor;
    } else if (std::holds_alternative<ModelPart::ElementsContainerType::Pointer>(rTensorAdaptor.GetContainer())) {
        const auto& r_container = *(std::get<ModelPart::ElementsContainerType::Pointer>(rTensorAdaptor.GetContainer()));
        KRATOS_ERROR_IF_NOT(&r_container == &mrModelPart.Elements())
            << "Filter radius tensor adaptor container and filter model part mismatch."
            << "\n\tFilter = " << *this
            << "\n\tTensorAdaptor = " << rTensorAdaptor;
    } else {
        KRATOS_ERROR << "Unsupported container type is found in the tensor adaptor. Only supports nodal, condition or elemental tensor adaptors [ tensor adaptor = "
                     << rTensorAdaptor << " ].\n";
    }

    KRATOS_ERROR_IF(mpDamping.get() == nullptr)
        << "Damping method is not set. "
        << "Please set it using SetDamping method.\n\t Filter = "
        << *this;

    KRATOS_CATCH("");
}

template<class TContainerType>
template<class TMeshDependencyType>
void ExplicitFilterUtils<TContainerType>::ComputeForwardFilteringMatrix()
{
    KRATOS_TRY

    const auto& r_container = ModelPartUtils::GetContainer<TContainerType>(mrModelPart);
    const IndexType n_entities = r_container.size();
    const IndexType stride = mpDamping->GetStride();
    const auto& r_filter_radius_data_view = mpFilterRadiusTensorAdaptor->ViewData();

    mFilteringMatrix.stride = stride;
    mFilteringMatrix.row_ptr.assign(n_entities + 1, 0);

    // Pass 1 (parallel): count neighbours per entity to build row_ptr offsets.
    IndexPartition<IndexType>(n_entities).for_each(KDTreeThreadLocalStorage(), [&](const IndexType Index, auto& rTLS){
        mpNeighborSearch->Search(Index, r_filter_radius_data_view[Index], rTLS);
        mFilteringMatrix.row_ptr[Index + 1] = static_cast<IndexType>(rTLS.mNeighbourIndicesAndSquaredDistances.size());
    });

    // Serial: exclusive prefix sum -> row_ptr[i] = start index of entity i in col_idx / values.
    for (IndexType i = 0; i < n_entities; ++i) {
        mFilteringMatrix.row_ptr[i + 1] += mFilteringMatrix.row_ptr[i];
    }

    const IndexType total_nnz = mFilteringMatrix.row_ptr[n_entities];
    mFilteringMatrix.col_idx.resize(total_nnz);
    mFilteringMatrix.values.resize(total_nnz * stride);

    // Pass 2 (parallel): compute weights and fill col_idx and values.
    IndexPartition<IndexType>(n_entities).for_each(KDTreeThreadLocalStorage(), [&](const IndexType Index, auto& rTLS){
        const double sum_of_weights = ExplicitFilterUtilsHelperUtilities::ComputeWeights<TMeshDependencyType, TContainerType>(
                *mpNeighborSearch, *mpKernelFunction, *mpDamping, r_filter_radius_data_view[Index],
                Index, this->mNodalDomainSizes, this->mrModelPart.Nodes(), rTLS);

        const IndexType row_begin = mFilteringMatrix.row_ptr[Index];
        const IndexType num_neighbours = mFilteringMatrix.row_ptr[Index + 1] - row_begin;

        for (IndexType k = 0; k < num_neighbours; ++k) {
            mFilteringMatrix.col_idx[row_begin + k] = rTLS.mNeighbourIndicesAndSquaredDistances[k].first;
            for (IndexType j = 0; j < stride; ++j) {
                mFilteringMatrix.values[(row_begin + k) * stride + j] = rTLS.mListOfDampedWeights[j][k] / sum_of_weights;
            }
        }
    });

    KRATOS_INFO_IF("ExplicitFilterUtils", mEchoLevel > 1) << "Computed filtering matrix." << std::endl;

    KRATOS_CATCH("");
}

template<class TContainerType>
template<class TMeshDependencyType, bool TUseFilterMatrix>
TensorAdaptor<double>::Pointer ExplicitFilterUtils<TContainerType>::GenericForwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const
{
    KRATOS_TRY

    BuiltinTimer timer;

    CheckField(rTensorAdaptor);

    const auto& r_origin_data_view = rTensorAdaptor.ViewData();
    const auto& r_container = *(std::get<typename TContainerType::Pointer>(rTensorAdaptor.GetContainer()));
    const IndexType stride = rTensorAdaptor.Size() / r_container.size();
    const auto& r_filter_radius_data_view = mpFilterRadiusTensorAdaptor->ViewData();

    KRATOS_ERROR_IF_NOT(stride == mpDamping->GetStride())
        << "Damping stride and tensor adaptor stride mismatch. [ damping stride = "
        << mpDamping->GetStride() << ", tensor adaptor stride = " << stride << " ].\n";

    auto p_result_tensor_adaptor = Kratos::make_shared<TensorAdaptor<double>>(rTensorAdaptor);
    auto result_data_view = p_result_tensor_adaptor->ViewData();

    IndexPartition<IndexType>(r_container.size()).for_each(KDTreeThreadLocalStorage(), [&](const IndexType Index, auto& rTLS){
        if constexpr(!TUseFilterMatrix) {
            const double sum_of_weights = ExplicitFilterUtilsHelperUtilities::ComputeWeights<TMeshDependencyType, TContainerType>(
                    *mpNeighborSearch, *mpKernelFunction, *mpDamping, r_filter_radius_data_view[Index],
                    Index, this->mNodalDomainSizes, this->mrModelPart.Nodes(), rTLS);
            for (IndexType j = 0; j < stride; ++j) {
                const auto& r_damped_weights = rTLS.mListOfDampedWeights[j];
                double& current_index_value = result_data_view[Index * stride + j];
                current_index_value = 0.0;
                for(IndexType neighbour_index = 0 ; neighbour_index < rTLS.mNeighbourIndicesAndSquaredDistances.size(); ++neighbour_index) {
                    const IndexType neighbour_id = rTLS.mNeighbourIndicesAndSquaredDistances[neighbour_index].first;
                    const double weight = r_damped_weights[neighbour_index] / sum_of_weights;
                    const double origin_value = r_origin_data_view[neighbour_id * stride + j];
                    current_index_value +=  weight * origin_value;
                }
            }
        } else {
            const IndexType row_begin = mFilteringMatrix.row_ptr[Index];
            const IndexType num_neighbours = mFilteringMatrix.row_ptr[Index + 1] - row_begin;
            for (IndexType j = 0; j < stride; ++j) {
                double& current_index_value = result_data_view[Index * stride + j];
                current_index_value = 0.0;
                for (IndexType k = 0; k < num_neighbours; ++k) {
                    const IndexType neighbour_id = mFilteringMatrix.col_idx[row_begin + k];
                    const double weight = mFilteringMatrix.values[(row_begin + k) * stride + j];
                    current_index_value += weight * r_origin_data_view[neighbour_id * stride + j];
                }
            }
        }
    });

    KRATOS_INFO_IF("ExplicitFilterUtils", mEchoLevel > 1) << "Computed forward filter field within " << timer.ElapsedSeconds() << "s." << std::endl;

    return p_result_tensor_adaptor;

    KRATOS_CATCH("");
}

template<class TContainerType>
template<class TMeshDependencyType, bool TUseFilterMatrix>
TensorAdaptor<double>::Pointer ExplicitFilterUtils<TContainerType>::GenericBackwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const
{
    KRATOS_TRY

    BuiltinTimer timer;

    CheckField(rTensorAdaptor);

    const auto& r_origin_data_view = rTensorAdaptor.ViewData();
    const auto& r_container = *(std::get<typename TContainerType::Pointer>(rTensorAdaptor.GetContainer()));
    const IndexType stride = r_origin_data_view.size() / r_container.size();
    const auto& r_filter_radius_data_view = mpFilterRadiusTensorAdaptor->ViewData();

    KRATOS_ERROR_IF_NOT(stride == mpDamping->GetStride())
        << "Damping stride and tensor adaptor stride mismatch. [ damping stride = "
        << mpDamping->GetStride() << ", tensor adaptor stride = " << stride << " ].\n";

    auto p_result_tensor_adaptor = Kratos::make_shared<TensorAdaptor<double>>(rTensorAdaptor);
    auto result_data_view = p_result_tensor_adaptor->ViewData();

    std::fill(result_data_view.begin(), result_data_view.end(), 0.0);

    IndexPartition<IndexType>(r_container.size()).for_each(KDTreeThreadLocalStorage(), [&](const IndexType Index, auto& rTLS){
        const double domain_size = TMeshDependencyType::GetDomainSize(*(r_container.begin() + Index), mNodalDomainSizes, mrModelPart.Nodes());
        const IndexType current_data_begin = Index * stride;

        if constexpr(!TUseFilterMatrix) {
            const double sum_of_weights = ExplicitFilterUtilsHelperUtilities::ComputeWeights<TMeshDependencyType, TContainerType>(
                    *mpNeighborSearch, *mpKernelFunction, *mpDamping, r_filter_radius_data_view[Index],
                    Index, this->mNodalDomainSizes, this->mrModelPart.Nodes(), rTLS);

            for (IndexType j = 0; j < stride; ++j) {
                const auto& r_damped_weights = rTLS.mListOfDampedWeights[j];
                const double origin_value = TMeshDependencyType::Compute(r_origin_data_view[current_data_begin + j], domain_size);

                for(IndexType neighbour_index = 0; neighbour_index < rTLS.mNeighbourIndicesAndSquaredDistances.size(); ++neighbour_index) {
                    const double weight = r_damped_weights[neighbour_index] / sum_of_weights;

                    const IndexType neighbour_id = rTLS.mNeighbourIndicesAndSquaredDistances[neighbour_index].first;
                    const IndexType neighbour_data_begin_index = neighbour_id * stride;

                    AtomicAdd<double>(result_data_view[neighbour_data_begin_index + j], origin_value * weight);
                }
            }
        } else {
            const IndexType row_begin = mFilteringMatrix.row_ptr[Index];
            const IndexType num_neighbours = mFilteringMatrix.row_ptr[Index + 1] - row_begin;
            for (IndexType j = 0; j < stride; ++j) {
                const double origin_value = TMeshDependencyType::Compute(r_origin_data_view[current_data_begin + j], domain_size);
                for (IndexType k = 0; k < num_neighbours; ++k) {
                    const IndexType neighbour_id = mFilteringMatrix.col_idx[row_begin + k];
                    const double weight = mFilteringMatrix.values[(row_begin + k) * stride + j];
                    AtomicAdd<double>(result_data_view[neighbour_id * stride + j], origin_value * weight);
                }
            }
        }
    });

    KRATOS_INFO_IF("ExplicitFilterUtils", mEchoLevel > 1) << "Computed backward filter field within " << timer.ElapsedSeconds() << " s." << std::endl;

    return p_result_tensor_adaptor;

    KRATOS_CATCH("");
}

template<class TContainerType>
template<class TMeshDependencyType>
void ExplicitFilterUtils<TContainerType>::GenericGetIntegrationWeights(TensorAdaptor<double>& rTensorAdaptor) const
{
    CheckField(rTensorAdaptor);

    const auto& r_container = *(std::get<typename TContainerType::Pointer>(rTensorAdaptor.GetContainer()));
    const IndexType stride = rTensorAdaptor.Size() / r_container.size();
    auto r_data_view = rTensorAdaptor.ViewData();

    IndexPartition<IndexType>(r_container.size()).for_each([&](const IndexType Index){
        const auto integration_weight = TMeshDependencyType::GetDomainSize(*(r_container.begin() + Index), this->mNodalDomainSizes, this->mrModelPart.Nodes());
        const IndexType current_data_begin = Index * stride;
        for (IndexType j = 0; j < stride; ++j) {
            r_data_view[current_data_begin + j] = integration_weight;
        }
    });
}

template<class TContainerType>
TensorAdaptor<double>::Pointer ExplicitFilterUtils<TContainerType>::ForwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const
{
    if (mStoreFilteringMatrix) {
        if (mNodeCloudMesh) {
            return GenericForwardFilterField<ExplicitFilterUtilsHelperUtilities::NodeCloudsType, true>(rTensorAdaptor);
        } else {
            return GenericForwardFilterField<ExplicitFilterUtilsHelperUtilities::MeshIndependentType, true>(rTensorAdaptor);
        }
    } else {
        if (mNodeCloudMesh) {
            return GenericForwardFilterField<ExplicitFilterUtilsHelperUtilities::NodeCloudsType>(rTensorAdaptor);
        } else {
            return GenericForwardFilterField<ExplicitFilterUtilsHelperUtilities::MeshIndependentType>(rTensorAdaptor);
        }
    }
}

template<class TContainerType>
TensorAdaptor<double>::Pointer ExplicitFilterUtils<TContainerType>::BackwardFilterField(const TensorAdaptor<double>& rTensorAdaptor) const
{
    if (mStoreFilteringMatrix) {
        if (mNodeCloudMesh) {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::NodeCloudsType, true>(rTensorAdaptor);
        } else {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::MeshIndependentType, true>(rTensorAdaptor);
        }
    } else {
        if (mNodeCloudMesh) {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::NodeCloudsType>(rTensorAdaptor);
        } else {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::MeshIndependentType>(rTensorAdaptor);
        }
    }
}

template<class TContainerType>
TensorAdaptor<double>::Pointer ExplicitFilterUtils<TContainerType>::BackwardFilterIntegratedField(const TensorAdaptor<double>& rTensorAdaptor) const
{
    if (mStoreFilteringMatrix) {
        if (mNodeCloudMesh) {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::NodeCloudsType, true>(rTensorAdaptor);
        } else {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::MeshDependentType, true>(rTensorAdaptor);
        }
    } else {
        if (mNodeCloudMesh) {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::NodeCloudsType>(rTensorAdaptor);
        } else {
            return GenericBackwardFilterField<ExplicitFilterUtilsHelperUtilities::MeshDependentType>(rTensorAdaptor);
        }
    }
}

template<class TContainerType>
void ExplicitFilterUtils<TContainerType>::GetIntegrationWeights(TensorAdaptor<double>& rTensorAdaptor) const
{
    if (mNodeCloudMesh) {
        GenericGetIntegrationWeights<ExplicitFilterUtilsHelperUtilities::NodeCloudsType>(rTensorAdaptor);
    } else {
        GenericGetIntegrationWeights<ExplicitFilterUtilsHelperUtilities::MeshIndependentType>(rTensorAdaptor);
    }
}

template<class TContainerType>
std::string ExplicitFilterUtils<TContainerType>::Info() const
{
    std::stringstream msg;

    msg << "ExplicitFilterUtils: ";

    if constexpr(std::is_same_v<TContainerType, ModelPart::NodesContainerType>) {
        msg << "Nodal";
    } else if constexpr(std::is_same_v<TContainerType, ModelPart::ConditionsContainerType>) {
        msg << "Condition";
    } else {
        msg << "Element";
    }

    msg << "Container in " <<  mrModelPart.FullName()
        << " with neighbor search strategy = \"" << mNeighborSearchStrategy << "\"";
    return msg.str();
}

template<class TContainerType>
void ExplicitFilterUtils<TContainerType>::CalculateMatrix(Matrix& rOutput) const
{
    KRATOS_TRY

    const auto& r_container = ModelPartUtils::GetContainer<TContainerType>(mrModelPart);

    const auto number_of_entities = r_container.size();

    const auto r_filter_radius_data_view = mpFilterRadiusTensorAdaptor->ViewData();

    if (rOutput.size1 () != number_of_entities || rOutput.size2() != number_of_entities) {
        rOutput.resize(number_of_entities, number_of_entities, false);
    }

    noalias(rOutput) = ZeroMatrix(number_of_entities, number_of_entities);

    IndexPartition<IndexType>(number_of_entities).for_each(KDTreeThreadLocalStorage(), [&](const auto Index, auto& rTLS) {
        const double sum_of_weights = ExplicitFilterUtilsHelperUtilities::ComputeWeights<ExplicitFilterUtilsHelperUtilities::MeshIndependentType, TContainerType>(
                *mpNeighborSearch, *mpKernelFunction, *mpDamping, r_filter_radius_data_view[Index],
                Index, this->mNodalDomainSizes, this->mrModelPart.Nodes(), rTLS);

        double* data_begin = (rOutput.data().begin() + Index * number_of_entities);

        for (IndexType neighbour_index = 0; neighbour_index < rTLS.mNeighbourIndicesAndSquaredDistances.size(); ++neighbour_index) {
            const IndexType neighbour_id = rTLS.mNeighbourIndicesAndSquaredDistances[neighbour_index].first;
            *(data_begin + neighbour_id) = rTLS.mListOfWeights[neighbour_index] / sum_of_weights;
        }
    });

    KRATOS_CATCH("");
}

// template instantiations
template class ExplicitFilterUtils<ModelPart::NodesContainerType>;
template class ExplicitFilterUtils<ModelPart::ConditionsContainerType>;
template class ExplicitFilterUtils<ModelPart::ElementsContainerType>;

} // namespace Kratos