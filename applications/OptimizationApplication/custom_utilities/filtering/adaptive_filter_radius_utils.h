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

#pragma once

// System includes
#include <string>

// External includes

// Project includes
#include "includes/define.h"
#include "includes/global_variables.h"
#include "includes/model_part.h"
#include "tensor_adaptors/tensor_adaptor.h"

// Application includes

namespace Kratos {

///@name Kratos Classes
///@{

/**
 * @brief Mesh-size utilities of the adaptive filter radius (Python filter_utils.AdaptiveFilterRadius).
 * @details The element size h of [AVM] eq. 7 (I. Antonau et al., "Latest developments in node-based shape optimization
 *          using Vertex Morphing parameterization", Struct Multidisc Optim 65:198 (2022)): per node the maximum length
 *          of its incident edges.
 */
class KRATOS_API(OPTIMIZATION_APPLICATION) AdaptiveFilterRadiusUtils
{
public:
    ///@name Static operations
    ///@{

    /**
     * @brief Computes the element size of every entity of the filtered container, in container order.
     * @details Edges are the ones of Geometry::GenerateEdges() (any order); the length of an edge is the distance between
     *          its end points (points 0 and 1, i.e. the chord of a curved higher-order edge). The nodal size of a node is
     *          the maximum length of the edges containing it (end or interior point). Edges are taken from:
     *            - nodal containers: the elements of @p rModelPart, or its conditions if it has no elements; the size of
     *              a node is its nodal size, only "nodal_max_edge" is allowed;
     *            - conditions / elements: the container itself; "nodal_max_edge" gives the maximum nodal size over the
     *              entity's nodes, "entity_max_edge" its own longest edge.
     *          Nodes of a nodal container must lie on an edge, so quadratic face / centre nodes (Quadrilateral3D9,
     *          Hexahedra3D27) are not supported there. Shared-memory parallel; serial (non-distributed) model parts only.
     * @throws Kratos::Exception if @p rModelPart is distributed, has no entities to take the edges from, contains
     *         geometries without edges (points), non-finite edge lengths, nodes of a nodal container on no edge or
     *         non-positive sizes, or for an unsupported @p rDataLocation or @p rSizeMeasure.
     * @param rModelPart     Model part with the filtered container.
     * @param rDataLocation  NodeHistorical / NodeNonHistorical (nodes), Condition or Element.
     * @param rSizeMeasure   "nodal_max_edge" or "entity_max_edge" (not for nodes).
     * @return A tensor adaptor (shape [number of entities]) holding the sizes, with the filtered container.
     */
    static TensorAdaptor<double>::Pointer CalculateEntitySizes(
        ModelPart& rModelPart,
        const Globals::DataLocation& rDataLocation,
        const std::string& rSizeMeasure);

    ///@}
};

///@}

} // namespace Kratos
