//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes
#include <cmath>
#include <functional>
#include <limits>
#include <type_traits>
#include <unordered_map>

// Project includes
#include "includes/model_part.h"

// Application includes
#include "custom_utilities/optimization_utils.h"

// Include base h
#include "explicit_neighbor_search.h"

namespace Kratos
{

namespace ExplicitNeighborSearchHelperUtilities
{

inline double ComputeSquaredDistance(
    const array_1d<double, 3>& rPoint1,
    const array_1d<double, 3>& rPoint2)
{
    const double dx = rPoint1[0] - rPoint2[0];
    const double dy = rPoint1[1] - rPoint2[1];
    const double dz = rPoint1[2] - rPoint2[2];
    return dx * dx + dy * dy + dz * dz;
}

inline void HashCombine(
    std::size_t& rSeed,
    const IndexType Value)
{
    rSeed ^= std::hash<IndexType>{}(Value) + static_cast<std::size_t>(0x9e3779b97f4a7c15ULL) + (rSeed << 6) + (rSeed >> 2);
}

template<class TVisitStampVectorType>
inline void EnsureStampSize(
    TVisitStampVectorType& rStamps,
    const IndexType Size)
{
    if (rStamps.size() < Size) {
        rStamps.resize(Size, 0);
    }
}

template<class TThreadLocalStorageType>
inline IndexType AdvanceVisitStamp(TThreadLocalStorageType& rTLS)
{
    if (rTLS.mVisitStamp == std::numeric_limits<IndexType>::max()) {
        std::fill(rTLS.mVisitedNodeStamps.begin(), rTLS.mVisitedNodeStamps.end(), 0);
        std::fill(rTLS.mVisitedEntityStamps.begin(), rTLS.mVisitedEntityStamps.end(), 0);
        rTLS.mVisitStamp = 0;
    }
    return ++rTLS.mVisitStamp;
}

template<class TTopologyContainerType, class TNodeIndexMapType>
void BuildTopologyAdjacency(
    const TTopologyContainerType& rTopologyEntities,
    const TNodeIndexMapType& rNodeIndexMap,
    const IndexType NumberOfNodes,
    std::vector<IndexType>& rNodeEntityRowPtr,
    std::vector<IndexType>& rNodeEntityIndices,
    std::vector<IndexType>& rEntityNodeRowPtr,
    std::vector<IndexType>& rEntityNodeIndices)
{
    KRATOS_TRY

    const IndexType number_of_entities = rTopologyEntities.size();

    rEntityNodeRowPtr.assign(number_of_entities + 1, 0);
    std::vector<IndexType> node_incidence_counts(NumberOfNodes, 0);

    IndexType total_incidences = 0;
    auto entity_itr = rTopologyEntities.begin();
    for (IndexType i_entity = 0; i_entity < number_of_entities; ++i_entity, ++entity_itr) {
        const auto& r_geometry = entity_itr->GetGeometry();
        IndexType entity_incidence_count = 0;
        for (const auto& r_node : r_geometry) {
            const auto node_itr = rNodeIndexMap.find(r_node.Id());
            if (node_itr == rNodeIndexMap.end()) {
                KRATOS_ERROR << "Node with id " << r_node.Id()
                             << " of a topology entity was not found in the filtering node container.\n";
            }
            ++node_incidence_counts[node_itr->second];
            ++entity_incidence_count;
        }
        rEntityNodeRowPtr[i_entity + 1] = entity_incidence_count;
        total_incidences += entity_incidence_count;
    }

    for (IndexType i_entity = 0; i_entity < number_of_entities; ++i_entity) {
        rEntityNodeRowPtr[i_entity + 1] += rEntityNodeRowPtr[i_entity];
    }

    rNodeEntityRowPtr.assign(NumberOfNodes + 1, 0);
    for (IndexType i_node = 0; i_node < NumberOfNodes; ++i_node) {
        rNodeEntityRowPtr[i_node + 1] = rNodeEntityRowPtr[i_node] + node_incidence_counts[i_node];
    }

    rEntityNodeIndices.resize(total_incidences);
    rNodeEntityIndices.resize(total_incidences);

    std::vector<IndexType> entity_node_cursor(rEntityNodeRowPtr.begin(), rEntityNodeRowPtr.end() - 1);
    std::vector<IndexType> node_entity_cursor(rNodeEntityRowPtr.begin(), rNodeEntityRowPtr.end() - 1);

    entity_itr = rTopologyEntities.begin();
    for (IndexType i_entity = 0; i_entity < number_of_entities; ++i_entity, ++entity_itr) {
        const auto& r_geometry = entity_itr->GetGeometry();
        for (const auto& r_node : r_geometry) {
            const IndexType node_index = rNodeIndexMap.at(r_node.Id());
            rEntityNodeIndices[entity_node_cursor[i_entity]++] = node_index;
            rNodeEntityIndices[node_entity_cursor[node_index]++] = i_entity;
        }
    }

    KRATOS_CATCH("");
}

} // namespace ExplicitNeighborSearchHelperUtilities

template<class TContainerType>
EuclideanNeighborSearch<TContainerType>::EuclideanNeighborSearch(const IndexType MaxLeafSize)
    : mLeafMaxSize(MaxLeafSize)
{
}

template<class TContainerType>
void EuclideanNeighborSearch<TContainerType>::Update(
    const ModelPart& rModelPart,
    const TContainerType& rContainer)
{
    KRATOS_TRY

    mpContainer = &rContainer;
    mpAdapter = Kratos::make_unique<PositionAdapter>(mpContainer);

    #if defined(_WIN32) || defined(_WIN64)
        // The MSVC compiler does not support std::unique_lock<std::mutex> lock(mutex);
        // in the case the mutex is passed by reference. [See https://stackoverflow.com/questions/78598141/first-stdmutexlock-crashes-in-application-built-with-latest-visual-studio ]
        const unsigned int number_of_threads = 1;
        KRATOS_WARNING("EuclideanNeighborSearch") << "The nanoflann will construct the KD tree in serial mode in Windows.";
    #else
        const unsigned int number_of_threads = 0;
    #endif

    mpKDTreeIndex = Kratos::make_unique<KDTreeIndexType>(
        3, *mpAdapter,
        nanoflann::KDTreeSingleIndexAdaptorParams(mLeafMaxSize, nanoflann::KDTreeSingleIndexAdaptorFlags::None, number_of_threads));

    KRATOS_CATCH("");
}

template<class TContainerType>
void EuclideanNeighborSearch<TContainerType>::Search(
    const IndexType Index,
    const double Radius,
    ThreadLocalStorageType& rTLS) const
{
    KRATOS_TRY

    auto& r_results = rTLS.mNeighbourIndicesAndSquaredDistances;
    r_results.clear();

    mpKDTreeIndex->radiusSearch(
        &OptimizationUtils::GetEntityPosition(*(mpContainer->begin() + Index))[0],
        Radius * Radius,
        r_results,
        nanoflann::SearchParameters());

    mpAdapter->GetResultingEntityPointersVector(rTLS.mNeighbourEntityPoints, r_results);

    KRATOS_CATCH("");
}

template<class TContainerType>
void EuclideanNeighborSearch<TContainerType>::Release()
{
    mpKDTreeIndex.reset();
    mpAdapter.reset();
    mpContainer = nullptr;
}

template<class TContainerType>
std::size_t TopologicalNeighborSearch<TContainerType>::ComputeTopologyHash(
    const ModelPart& rModelPart,
    const TContainerType& rContainer) const
{
    using namespace ExplicitNeighborSearchHelperUtilities;

    std::size_t seed = 0;

    if constexpr (std::is_same_v<TContainerType, ModelPart::NodesContainerType>) {
        HashCombine(seed, rContainer.size());
        for (const auto& r_node : rContainer) {
            HashCombine(seed, r_node.Id());
        }

        const auto& r_elements = rModelPart.Elements();
        const auto& r_conditions = rModelPart.Conditions();
        if (r_elements.size() > 0) {
            HashCombine(seed, r_elements.size());
            for (const auto& r_element : r_elements) {
                HashCombine(seed, r_element.Id());
                for (const auto& r_node : r_element.GetGeometry()) {
                    HashCombine(seed, r_node.Id());
                }
            }
        } else {
            HashCombine(seed, r_conditions.size());
            for (const auto& r_condition : r_conditions) {
                HashCombine(seed, r_condition.Id());
                for (const auto& r_node : r_condition.GetGeometry()) {
                    HashCombine(seed, r_node.Id());
                }
            }
        }
    } else {
        HashCombine(seed, rContainer.size());
        for (const auto& r_entity : rContainer) {
            HashCombine(seed, r_entity.Id());
            for (const auto& r_node : r_entity.GetGeometry()) {
                HashCombine(seed, r_node.Id());
            }
        }
    }

    return seed;
}

template<class TContainerType>
void TopologicalNeighborSearch<TContainerType>::Update(
    const ModelPart& rModelPart,
    const TContainerType& rContainer)
{
    KRATOS_TRY

    const bool container_changed = (mpContainer != &rContainer) || (mpModelPart != &rModelPart);
    mpContainer = &rContainer;
    mpModelPart = &rModelPart;

    const IndexType number_of_entities = rContainer.size();
    mPositions.resize(number_of_entities);
    auto entity_itr = rContainer.begin();
    for (IndexType i_entity = 0; i_entity < number_of_entities; ++i_entity, ++entity_itr) {
        mPositions[i_entity] = OptimizationUtils::GetEntityPosition(*entity_itr);
    }

    const std::size_t topology_hash = this->ComputeTopologyHash(rModelPart, rContainer);
    if (!container_changed && mIsTopologyBuilt && topology_hash == mTopologyHash) {
        return;
    }

    if constexpr (std::is_same_v<TContainerType, ModelPart::NodesContainerType>) {
        const auto& r_nodes = rContainer;
        std::unordered_map<IndexType, IndexType> node_index_map;
        node_index_map.reserve(r_nodes.size() * 2 + 1);
        IndexType node_index = 0;
        for (const auto& r_node : r_nodes) {
            node_index_map[r_node.Id()] = node_index++;
        }

        if (rModelPart.Elements().size() > 0) {
            ExplicitNeighborSearchHelperUtilities::BuildTopologyAdjacency(
                rModelPart.Elements(), node_index_map, r_nodes.size(),
                mNodeEntityRowPtr, mNodeEntityIndices,
                mEntityNodeRowPtr, mEntityNodeIndices);
        } else if (rModelPart.Conditions().size() > 0) {
            ExplicitNeighborSearchHelperUtilities::BuildTopologyAdjacency(
                rModelPart.Conditions(), node_index_map, r_nodes.size(),
                mNodeEntityRowPtr, mNodeEntityIndices,
                mEntityNodeRowPtr, mEntityNodeIndices);
        } else {
            KRATOS_ERROR << "Topological neighbor search requires at least one element or condition in "
                         << rModelPart.FullName() << ".\n";
        }
    } else {
        const auto& r_model_part_nodes = rModelPart.Nodes();
        std::unordered_map<IndexType, IndexType> node_index_map;
        node_index_map.reserve(r_model_part_nodes.size() * 2 + 1);
        IndexType node_index = 0;
        for (const auto& r_node : r_model_part_nodes) {
            node_index_map[r_node.Id()] = node_index++;
        }

        ExplicitNeighborSearchHelperUtilities::BuildTopologyAdjacency(
            rContainer, node_index_map, r_model_part_nodes.size(),
            mNodeEntityRowPtr, mNodeEntityIndices,
            mEntityNodeRowPtr, mEntityNodeIndices);
    }

    mTopologyHash = topology_hash;
    mIsTopologyBuilt = true;

    KRATOS_CATCH("");
}

template<class TContainerType>
void TopologicalNeighborSearch<TContainerType>::Search(
    const IndexType Index,
    const double Radius,
    ThreadLocalStorageType& rTLS) const
{
    KRATOS_TRY

    using namespace ExplicitNeighborSearchHelperUtilities;

    KRATOS_ERROR_IF(mpContainer == nullptr || !mIsTopologyBuilt)
        << "Topological neighbor search has not been initialized. Update must be called first.\n";

    auto& r_results = rTLS.mNeighbourIndicesAndSquaredDistances;
    auto& r_pointers = rTLS.mNeighbourEntityPoints;
    auto& r_queue = rTLS.mNodeQueue;

    r_results.clear();
    r_pointers.clear();
    r_queue.clear();

    const double radius_squared = Radius * Radius;
    const auto& r_query_position = mPositions[Index];

    if constexpr (std::is_same_v<TContainerType, ModelPart::NodesContainerType>) {
        const IndexType number_of_nodes = mpContainer->size();
        const IndexType number_of_topology_entities = mEntityNodeRowPtr.size() - 1;

        EnsureStampSize(rTLS.mVisitedNodeStamps, number_of_nodes);
        EnsureStampSize(rTLS.mVisitedEntityStamps, number_of_topology_entities);
        const IndexType visit_stamp = AdvanceVisitStamp(rTLS);
        auto& r_node_stamps = rTLS.mVisitedNodeStamps;
        auto& r_entity_stamps = rTLS.mVisitedEntityStamps;

        r_node_stamps[Index] = visit_stamp;
        r_results.emplace_back(Index, 0.0);
        r_pointers.push_back(*(mpContainer->ptr_begin() + Index));
        r_queue.push_back(Index);

        for (std::size_t i_queue = 0; i_queue < r_queue.size(); ++i_queue) {
            const IndexType current_node_index = r_queue[i_queue];

            for (IndexType i_row = mNodeEntityRowPtr[current_node_index]; i_row < mNodeEntityRowPtr[current_node_index + 1]; ++i_row) {
                const IndexType topology_entity_index = mNodeEntityIndices[i_row];
                if (r_entity_stamps[topology_entity_index] == visit_stamp) {
                    continue;
                }
                r_entity_stamps[topology_entity_index] = visit_stamp;

                for (IndexType i_entity_node = mEntityNodeRowPtr[topology_entity_index]; i_entity_node < mEntityNodeRowPtr[topology_entity_index + 1]; ++i_entity_node) {
                    const IndexType neighbour_index = mEntityNodeIndices[i_entity_node];
                    if (r_node_stamps[neighbour_index] == visit_stamp) {
                        continue;
                    }
                    r_node_stamps[neighbour_index] = visit_stamp;

                    const double squared_distance = ComputeSquaredDistance(r_query_position, mPositions[neighbour_index]);
                    if (squared_distance <= radius_squared) {
                        r_results.emplace_back(neighbour_index, squared_distance);
                        r_pointers.push_back(*(mpContainer->ptr_begin() + neighbour_index));
                        r_queue.push_back(neighbour_index);
                    }
                }
            }
        }
    } else {
        const IndexType number_of_entities = mpContainer->size();

        EnsureStampSize(rTLS.mVisitedEntityStamps, number_of_entities);
        const IndexType visit_stamp = AdvanceVisitStamp(rTLS);
        auto& r_entity_stamps = rTLS.mVisitedEntityStamps;

        r_entity_stamps[Index] = visit_stamp;
        r_results.emplace_back(Index, 0.0);
        r_pointers.push_back(*(mpContainer->ptr_begin() + Index));
        r_queue.push_back(Index);

        for (std::size_t i_queue = 0; i_queue < r_queue.size(); ++i_queue) {
            const IndexType current_entity_index = r_queue[i_queue];

            for (IndexType i_entity_node = mEntityNodeRowPtr[current_entity_index]; i_entity_node < mEntityNodeRowPtr[current_entity_index + 1]; ++i_entity_node) {
                const IndexType topology_node_index = mEntityNodeIndices[i_entity_node];

                for (IndexType i_row = mNodeEntityRowPtr[topology_node_index]; i_row < mNodeEntityRowPtr[topology_node_index + 1]; ++i_row) {
                    const IndexType neighbour_index = mNodeEntityIndices[i_row];
                    if (r_entity_stamps[neighbour_index] == visit_stamp) {
                        continue;
                    }
                    r_entity_stamps[neighbour_index] = visit_stamp;

                    const double squared_distance = ComputeSquaredDistance(r_query_position, mPositions[neighbour_index]);
                    if (squared_distance <= radius_squared) {
                        r_results.emplace_back(neighbour_index, squared_distance);
                        r_pointers.push_back(*(mpContainer->ptr_begin() + neighbour_index));
                        r_queue.push_back(neighbour_index);
                    }
                }
            }
        }
    }

    KRATOS_CATCH("");
}

template<class TContainerType>
void TopologicalNeighborSearch<TContainerType>::Release()
{
    mPositions.clear();
    mNodeEntityRowPtr.clear();
    mNodeEntityIndices.clear();
    mEntityNodeRowPtr.clear();
    mEntityNodeIndices.clear();
    mTopologyHash = 0;
    mIsTopologyBuilt = false;
    mpContainer = nullptr;
    mpModelPart = nullptr;
}

// template instantiations
template class ExplicitNeighborSearch<ModelPart::NodesContainerType>;
template class ExplicitNeighborSearch<ModelPart::ConditionsContainerType>;
template class ExplicitNeighborSearch<ModelPart::ElementsContainerType>;

template class EuclideanNeighborSearch<ModelPart::NodesContainerType>;
template class EuclideanNeighborSearch<ModelPart::ConditionsContainerType>;
template class EuclideanNeighborSearch<ModelPart::ElementsContainerType>;

template class TopologicalNeighborSearch<ModelPart::NodesContainerType>;
template class TopologicalNeighborSearch<ModelPart::ConditionsContainerType>;
template class TopologicalNeighborSearch<ModelPart::ElementsContainerType>;

} // namespace Kratos
