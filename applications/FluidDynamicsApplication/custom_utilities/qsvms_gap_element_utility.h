//     |  /           |
//     ' /   __| _` | __|  _ \   __|
//     . \  |   (   | |   (   |\__ `
//    _|\_\_|  \__,_|\__|\___/ ____/
//                    Multi-Physics
//
//   Fluid Dynamics Application
//
//   License:         BSD License
//                    Kratos default license: kratos/license.txt
//
//   Main author:     Nicolò Antonelli
//

#pragma once

#include "includes/element.h"
#include "includes/model_part.h"

namespace Kratos
{
/** @brief Create a QSVMS gap integration element using the parent Q1 nodes.
 * @details The quadrature geometry must already contain the parent nodes and
 * its custom integration rule. Element data needed by QSVMS is retained.
 * The caller owns insertion and initialization in the destination ModelPart.
 */
class KRATOS_API(FLUID_DYNAMICS_APPLICATION) QSVMSGapElementUtility
{
public:
    using TriangleType = std::array<std::array<double, 2>, 3>;
    using EndpointsType = std::array<std::array<double, 2>, 2>;
    using TriangleRecordType = std::tuple<ModelPart::IndexType, TriangleType>;
    using ConnectorRecordType = std::tuple<ModelPart::IndexType, ModelPart::IndexType, EndpointsType>;
    static Element::Pointer Create(
        Element::IndexType NewId,
        Element& rParent,
        Geometry<Node>::Pointer pQuadratureGeometry);

    /// Create a gap element over a positively oriented physical triangle.
    static Element::Pointer CreateTriangle(
        Element::IndexType NewId,
        Element& rParent,
        const std::array<std::array<double, 2>, 3>& rVertices);

    /// Create an oriented connector between two parent fields.
    static Condition::Pointer CreateConnector(
        ModelPart& rDestination,
        Condition::IndexType NewId,
        Element& rFirst,
        Element& rSecond,
        Properties::Pointer pProperties,
        const std::array<std::array<double, 2>, 2>& rEndpoints);

    /// Materialize a batch of physical triangles with their water parents.
    static std::vector<Element::Pointer> CreateTriangleBatch(
        ModelPart& rPhase, ModelPart& rDestination, ModelPart::IndexType FirstId,
        const std::vector<TriangleRecordType>& rTriangles);

    /// Materialize a batch of oriented parent-pair connectors.
    static std::vector<Condition::Pointer> CreateConnectorBatch(
        ModelPart& rPhase, ModelPart& rDestination, ModelPart::IndexType FirstId,
        Properties::Pointer pProperties, const std::vector<ConnectorRecordType>& rConnectors);

    /// Create physical two-phase conditions with water and air parent IDs.
    static std::vector<Condition::Pointer> CreateTwoPhaseInterfaceBatch(
        ModelPart& rWater, ModelPart& rAir, ModelPart& rDestination, ModelPart::IndexType FirstId,
        Properties::Pointer pProperties, const std::vector<ConnectorRecordType>& rSegments);
};
} // namespace Kratos
