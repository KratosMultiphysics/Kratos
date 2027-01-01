//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: OptimizationApplication/license.txt
//
//  Main authors:    Ihar Antonau
//

// System includes
#include <algorithm>
#include <atomic>
#include <cmath>
#include <sstream>
#include <vector>

// External includes

// Project includes
#include "containers/nd_data.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Include base h
#include "adaptive_filter_radius_utils.h"

namespace Kratos {

namespace AdaptiveFilterRadiusUtilsHelpers {

using IndexType = std::size_t;

using GeometryType = Geometry<Node>;

constexpr IndexType MaxReportedIds = 10;

void AtomicMax(
    double& rTarget,
    const double Value)
{
    // lock-free compare-and-swap maximum; the result does not depend on the order of the updates
    std::atomic_ref<double> target(rTarget);
    double current = target.load(std::memory_order_relaxed);
    while (current < Value && !target.compare_exchange_weak(current, Value, std::memory_order_relaxed)) {}
}

double EdgeLength(const GeometryType& rEdge)
{
    return norm_2(rEdge[1].Coordinates() - rEdge[0].Coordinates());
}

template<class TContainerType, class TPredicate>
std::string FirstIds(
    const TContainerType& rContainer,
    TPredicate&& rPredicate)
{
    std::stringstream ids;
    IndexType count = 0;
    for (IndexType i = 0; i < rContainer.size() && count < MaxReportedIds; ++i) {
        if (rPredicate(i)) {
            ids << (count++ > 0 ? ", " : "") << (rContainer.begin() + i)->Id();
        }
    }
    return ids.str();
}

/**
 * @brief Longest edge of each entity of @p rEntities and, optionally, the nodal maximum incident edge length.
 * @param ComputeNodalSizes If false, @p rNodeIds and @p rNodalSizes are left empty.
 * @param rNodeIds        Output: sorted unique ids of the entities' nodes.
 * @param rNodalSizes     Output: nodal size per entry of @p rNodeIds, -1 for nodes not on any edge.
 * @param rEntityMaxEdges Output: longest edge per entity.
 */
template<class TContainerType>
void CalculateEdgeSizes(
    const TContainerType& rEntities,
    const ModelPart& rModelPart,
    const bool ComputeNodalSizes,
    std::vector<IndexType>& rNodeIds,
    std::vector<double>& rNodalSizes,
    std::vector<double>& rEntityMaxEdges)
{
    KRATOS_TRY

    const IndexType number_of_entities = rEntities.size();
    KRATOS_ERROR_IF(number_of_entities == 0)
        << "The adaptive filter radius needs conditions or elements with edges in \"" << rModelPart.FullName() << "\".\n";

    const auto has_no_edges = [&rEntities](const IndexType Index) {
        const auto& r_geometry = (rEntities.begin() + Index)->GetGeometry();
        return r_geometry.PointsNumber() < 2 || r_geometry.GetGeometryFamily() == GeometryData::KratosGeometryFamily::Kratos_Point;
    };
    const auto number_without_edges = IndexPartition<IndexType>(number_of_entities).for_each<SumReduction<IndexType>>([&has_no_edges](const IndexType Index) -> IndexType {
        return has_no_edges(Index) ? 1 : 0;
    });
    KRATOS_ERROR_IF(number_without_edges > 0)
        << "The adaptive filter radius needs entities with edges (lines, surfaces, volumes), found " << number_without_edges
        << " entities without edges (e.g. point conditions) in \"" << rModelPart.FullName() << "\" [ entity ids = "
        << FirstIds(rEntities, has_no_edges) << " ].\n";

    // sorted unique node ids give each node a fixed slot for the parallel (atomic) nodal maximum
    rNodeIds.clear();
    if (ComputeNodalSizes) {
        std::vector<IndexType> offsets(number_of_entities + 1, 0);
        for (IndexType i = 0; i < number_of_entities; ++i) {
            offsets[i + 1] = offsets[i] + (rEntities.begin() + i)->GetGeometry().PointsNumber();
        }
        rNodeIds.resize(offsets.back());
        IndexPartition<IndexType>(number_of_entities).for_each([&rEntities, &offsets, &rNodeIds](const IndexType Index) {
            const auto& r_geometry = (rEntities.begin() + Index)->GetGeometry();
            for (IndexType i = 0; i < r_geometry.PointsNumber(); ++i) {
                rNodeIds[offsets[Index] + i] = r_geometry[i].Id();
            }
        });
        std::sort(rNodeIds.begin(), rNodeIds.end());
        rNodeIds.erase(std::unique(rNodeIds.begin(), rNodeIds.end()), rNodeIds.end());
    }

    rNodalSizes.assign(rNodeIds.size(), -1.0);
    rEntityMaxEdges.assign(number_of_entities, 0.0);
    const auto number_non_finite = IndexPartition<IndexType>(number_of_entities).for_each<SumReduction<IndexType>>([&](const IndexType Index) -> IndexType {
        const auto edges = (rEntities.begin() + Index)->GetGeometry().GenerateEdges();
        double max_edge = 0.0;
        bool is_finite = true;
        for (const auto& r_edge : edges) {
            const double length = EdgeLength(r_edge);
            is_finite = is_finite && std::isfinite(length);
            max_edge = std::max(max_edge, length);
            if (ComputeNodalSizes) {
                for (const auto& r_node : r_edge) {
                    const auto position = std::lower_bound(rNodeIds.begin(), rNodeIds.end(), r_node.Id()) - rNodeIds.begin();
                    AtomicMax(rNodalSizes[position], length);
                }
            }
        }
        rEntityMaxEdges[Index] = max_edge;
        return is_finite ? 0 : 1;
    });
    KRATOS_ERROR_IF(number_non_finite > 0)
        << "Non-finite edge lengths found in " << number_non_finite << " entities of \"" << rModelPart.FullName()
        << "\" for the adaptive filter radius (non-finite coordinates?).\n";

    KRATOS_CATCH("");
}

template<class TContainerType>
TensorAdaptor<double>::Pointer CreateTensorAdaptor(
    typename TContainerType::Pointer pContainer,
    const std::vector<double>& rSizes,
    const ModelPart& rModelPart)
{
    KRATOS_TRY

    const auto is_not_positive = [&rSizes](const IndexType Index) { return !(rSizes[Index] > 0.0); };
    const auto number_not_positive = IndexPartition<IndexType>(rSizes.size()).for_each<SumReduction<IndexType>>([&is_not_positive](const IndexType Index) -> IndexType {
        return is_not_positive(Index) ? 1 : 0;
    });
    KRATOS_ERROR_IF(number_not_positive > 0)
        << "Non-positive entity sizes found in " << number_not_positive << " entities of \"" << rModelPart.FullName()
        << "\" for the adaptive filter radius (degenerate entities?) [ entity ids = " << FirstIds(*pContainer, is_not_positive) << " ].\n";

    DenseVector<unsigned int> shape(1, rSizes.size());
    auto p_nd_data = Kratos::make_shared<NDData<double>>(shape);
    auto data = p_nd_data->ViewData();
    std::copy(rSizes.begin(), rSizes.end(), data.begin());
    return Kratos::make_shared<TensorAdaptor<double>>(pContainer, p_nd_data, false);

    KRATOS_CATCH("");
}

template<class TContainerType>
TensorAdaptor<double>::Pointer CalculateNodeSizes(
    ModelPart& rModelPart,
    const TContainerType& rEntities)
{
    KRATOS_TRY

    std::vector<IndexType> node_ids;
    std::vector<double> nodal_sizes, entity_max_edges;
    CalculateEdgeSizes(rEntities, rModelPart, true, node_ids, nodal_sizes, entity_max_edges);

    const auto& r_nodes = rModelPart.Nodes();
    std::vector<double> sizes(r_nodes.size());
    IndexPartition<IndexType>(r_nodes.size()).for_each([&](const IndexType Index) {
        const IndexType node_id = (r_nodes.begin() + Index)->Id();
        const auto itr = std::lower_bound(node_ids.begin(), node_ids.end(), node_id);
        sizes[Index] = (itr != node_ids.end() && *itr == node_id) ? nodal_sizes[itr - node_ids.begin()] : -1.0;
    });

    // -1: the node lies on no geometry edge (isolated, or a quadratic face / centre node)
    const auto has_no_edge = [&sizes](const IndexType Index) { return sizes[Index] < 0.0; };
    const auto number_without_edges = IndexPartition<IndexType>(sizes.size()).for_each<SumReduction<IndexType>>([&has_no_edge](const IndexType Index) -> IndexType {
        return has_no_edge(Index) ? 1 : 0;
    });
    KRATOS_ERROR_IF(number_without_edges > 0)
        << "Nodes without incident edges found in \"" << rModelPart.FullName() << "\" for the adaptive filter radius [ "
        << number_without_edges << " nodes, node ids = " << FirstIds(r_nodes, has_no_edge) << " ]. These nodes lie on no "
        << "geometry edge (nodes not connected to any entity, or face / centre nodes of quadratic geometries such as "
        << "Quadrilateral3D9 / Hexahedra3D27), which is not supported for nodal containers.\n";

    return CreateTensorAdaptor<ModelPart::NodesContainerType>(rModelPart.pNodes(), sizes, rModelPart);

    KRATOS_CATCH("");
}

template<class TContainerType>
TensorAdaptor<double>::Pointer CalculateContainerSizes(
    ModelPart& rModelPart,
    typename TContainerType::Pointer pEntities,
    const std::string& rSizeMeasure)
{
    KRATOS_TRY

    const bool is_entity_max_edge = rSizeMeasure == "entity_max_edge";
    std::vector<IndexType> node_ids;
    std::vector<double> nodal_sizes, entity_max_edges;
    CalculateEdgeSizes(*pEntities, rModelPart, !is_entity_max_edge, node_ids, nodal_sizes, entity_max_edges);
    if (is_entity_max_edge) {
        return CreateTensorAdaptor<TContainerType>(pEntities, entity_max_edges, rModelPart);
    }

    std::vector<double> sizes(pEntities->size());
    IndexPartition<IndexType>(pEntities->size()).for_each([&](const IndexType Index) {
        double size = -1.0;
        for (const auto& r_node : (pEntities->begin() + Index)->GetGeometry()) {
            const auto position = std::lower_bound(node_ids.begin(), node_ids.end(), r_node.Id()) - node_ids.begin();
            size = std::max(size, nodal_sizes[position]);
        }
        sizes[Index] = size;
    });
    return CreateTensorAdaptor<TContainerType>(pEntities, sizes, rModelPart);

    KRATOS_CATCH("");
}

} // namespace AdaptiveFilterRadiusUtilsHelpers

TensorAdaptor<double>::Pointer AdaptiveFilterRadiusUtils::CalculateEntitySizes(
    ModelPart& rModelPart,
    const Globals::DataLocation& rDataLocation,
    const std::string& rSizeMeasure)
{
    KRATOS_TRY

    using namespace AdaptiveFilterRadiusUtilsHelpers;

    KRATOS_ERROR_IF(rModelPart.IsDistributed())
        << "The adaptive filter radius is serial only [ model part = \"" << rModelPart.FullName() << "\" ].\n";
    KRATOS_ERROR_IF(rSizeMeasure != "nodal_max_edge" && rSizeMeasure != "entity_max_edge")
        << "Unsupported size measure \"" << rSizeMeasure << "\". Followings are supported:\n\tnodal_max_edge\n\tentity_max_edge\n";

    switch (rDataLocation) {
        case Globals::DataLocation::NodeHistorical:
        case Globals::DataLocation::NodeNonHistorical:
            KRATOS_ERROR_IF(rSizeMeasure != "nodal_max_edge")
                << "The size measure \"" << rSizeMeasure << "\" is not supported for nodal containers, use \"nodal_max_edge\".\n";
            if (rModelPart.NumberOfElements() > 0) {
                return CalculateNodeSizes(rModelPart, rModelPart.Elements());
            } else {
                return CalculateNodeSizes(rModelPart, rModelPart.Conditions());
            }
        case Globals::DataLocation::Condition:
            return CalculateContainerSizes<ModelPart::ConditionsContainerType>(rModelPart, rModelPart.pConditions(), rSizeMeasure);
        case Globals::DataLocation::Element:
            return CalculateContainerSizes<ModelPart::ElementsContainerType>(rModelPart, rModelPart.pElements(), rSizeMeasure);
        default:
            KRATOS_ERROR << "Unsupported data location for the adaptive filter radius. Followings are supported:"
                         << "\n\tNodeHistorical\n\tNodeNonHistorical\n\tCondition\n\tElement\n";
    }
    return nullptr;

    KRATOS_CATCH("");
}

} // namespace Kratos
