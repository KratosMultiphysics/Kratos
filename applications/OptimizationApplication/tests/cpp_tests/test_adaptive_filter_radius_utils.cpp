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
#include <array>
#include <cmath>
#include <limits>
#include <vector>

// Project includes
#include "containers/model.h"
#include "tests/cpp_tests/optimization_fast_suite.h"

// Application includes
#include "custom_utilities/filtering/adaptive_filter_radius_utils.h"

namespace Kratos::Testing
{

namespace
{

std::vector<double> Sizes(
    ModelPart& rModelPart,
    const Globals::DataLocation Location,
    const std::string& rMeasure)
{
    const auto p_sizes = AdaptiveFilterRadiusUtils::CalculateEntitySizes(rModelPart, Location, rMeasure);
    const auto data = p_sizes->ViewData();
    return std::vector<double>(data.begin(), data.end());
}

/**
 * Quad4 (2 x 1) + Tri3 (edges 1, 1, sqrt(2)) + Line2 (length 3) conditions, created in reverse id order.
 * Nodal sizes: nodes 1-3: 2, node 4: 3, node 5: sqrt(2), node 6: 3.
 */
ModelPart& CreateMixedConditions(Model& rModel)
{
    auto& r_model_part = rModel.CreateModelPart("mixed");
    auto p_properties = r_model_part.CreateNewProperties(1);
    const std::vector<std::array<double, 2>> positions{{0.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {0.0, 1.0}, {3.0, 0.0}, {0.0, 4.0}};
    for (IndexType node_id = 6; node_id > 0; --node_id) {
        r_model_part.CreateNewNode(node_id, positions[node_id - 1][0], positions[node_id - 1][1], 0.0);
    }
    r_model_part.CreateNewCondition("LineCondition3D2N", 3, std::vector<IndexType>{4, 6}, p_properties);
    r_model_part.CreateNewCondition("SurfaceCondition3D3N", 2, std::vector<IndexType>{2, 5, 3}, p_properties);
    r_model_part.CreateNewCondition("SurfaceCondition3D4N", 1, std::vector<IndexType>{1, 2, 3, 4}, p_properties);
    return r_model_part;
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(AdaptiveFilterRadiusUtilsMixedConditions, KratosOptimizationFastSuite)
{
    Model model;
    auto& r_model_part = CreateMixedConditions(model);
    const double s2 = std::sqrt(2.0);

    // no elements: the nodal sizes come from the conditions; results in container (id) order
    for (const auto location : {Globals::DataLocation::NodeHistorical, Globals::DataLocation::NodeNonHistorical}) {
        KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, location, "nodal_max_edge"), (std::vector<double>{2.0, 2.0, 2.0, 3.0, s2, 3.0}), 1e-14);
    }
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Condition, "nodal_max_edge"), (std::vector<double>{3.0, 2.0, 3.0}), 1e-14);
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Condition, "entity_max_edge"), (std::vector<double>{2.0, s2, 3.0}), 1e-14);

    // the tensor adaptor holds the model part's container
    const auto p_sizes = AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_model_part, Globals::DataLocation::Condition, "nodal_max_edge");
    KRATOS_EXPECT_TRUE(std::get<ModelPart::ConditionsContainerType::Pointer>(p_sizes->GetContainer()) == r_model_part.pConditions());
    const auto p_nodal_sizes = AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_model_part, Globals::DataLocation::NodeHistorical, "nodal_max_edge");
    KRATOS_EXPECT_TRUE(std::get<ModelPart::NodesContainerType::Pointer>(p_nodal_sizes->GetContainer()) == r_model_part.pNodes());

    // Line2D2 out of the z = 0 plane: the edge length is the 3D distance (Line2D2::Length() ignores z)
    r_model_part.CreateNewNode(7, 3.0, 0.0, 4.0);
    r_model_part.CreateNewCondition("LineCondition2D2N", 4, std::vector<IndexType>{1, 7}, r_model_part.pGetProperties(1));
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Condition, "entity_max_edge"), (std::vector<double>{2.0, s2, 3.0, 5.0}), 1e-14);
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Condition, "nodal_max_edge"), (std::vector<double>{5.0, 2.0, 3.0, 5.0}), 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(AdaptiveFilterRadiusUtilsElements, KratosOptimizationFastSuite)
{
    // Tet4 element (edges 1, 2, 3, sqrt(5), sqrt(10), sqrt(13)) + a point condition, ignored for nodes (elements first)
    Model model;
    auto& r_model_part = model.CreateModelPart("tet");
    auto p_properties = r_model_part.CreateNewProperties(1);
    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 0.0, 2.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 0.0, 3.0);
    r_model_part.CreateNewElement("Element3D4N", 1, std::vector<IndexType>{1, 2, 3, 4}, p_properties);
    r_model_part.CreateNewCondition("PointCondition3D1N", 1, std::vector<IndexType>{1}, p_properties);

    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::NodeNonHistorical, "nodal_max_edge"), (std::vector<double>{3.0, std::sqrt(10.0), std::sqrt(13.0), std::sqrt(13.0)}), 1e-14);
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Element, "nodal_max_edge"), (std::vector<double>{std::sqrt(13.0)}), 1e-14);
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Element, "entity_max_edge"), (std::vector<double>{std::sqrt(13.0)}), 1e-14);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_model_part, Globals::DataLocation::Condition, "nodal_max_edge"),
        "entities without edges (e.g. point conditions) in \"tet\" [ entity ids = 1 ]");
}

KRATOS_TEST_CASE_IN_SUITE(AdaptiveFilterRadiusUtilsQuadraticChord, KratosOptimizationFastSuite)
{
    // Triangle2D6 with the mid node of edge 1-2 moved off the chord: edge lengths are chords 2, sqrt(8), 2;
    // mid nodes take the length of their edge
    Model model;
    auto& r_model_part = model.CreateModelPart("tri6");
    auto p_properties = r_model_part.CreateNewProperties(1);
    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 0.0, 2.0, 0.0);
    r_model_part.CreateNewNode(4, 1.0, 0.5, 0.0);
    r_model_part.CreateNewNode(5, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(6, 0.0, 1.0, 0.0);
    r_model_part.CreateNewElement("Element2D6N", 1, std::vector<IndexType>{1, 2, 3, 4, 5, 6}, p_properties);

    const double s8 = std::sqrt(8.0);
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::NodeHistorical, "nodal_max_edge"), (std::vector<double>{2.0, s8, s8, 2.0, s8, 2.0}), 1e-14);
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_model_part, Globals::DataLocation::Element, "entity_max_edge"), (std::vector<double>{s8}), 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(AdaptiveFilterRadiusUtilsErrors, KratosOptimizationFastSuite)
{
    Model model;
    auto& r_mixed = CreateMixedConditions(model);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_mixed, Globals::DataLocation::NodeHistorical, "entity_max_edge"),
        "not supported for nodal containers");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_mixed, Globals::DataLocation::Condition, "unknown"),
        "Unsupported size measure \"unknown\"");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_mixed, Globals::DataLocation::ModelPart, "nodal_max_edge"),
        "Unsupported data location");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_mixed, Globals::DataLocation::Element, "nodal_max_edge"),
        "needs conditions or elements with edges in \"mixed\"");

    auto& r_empty = model.CreateModelPart("empty");
    r_empty.CreateNewNode(1, 0.0, 0.0, 0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_empty, Globals::DataLocation::NodeHistorical, "nodal_max_edge"),
        "needs conditions or elements with edges in \"empty\"");

    // nodes 7 and 9 are not on any edge
    auto& r_isolated = model.CreateModelPart("isolated");
    auto p_properties = r_isolated.CreateNewProperties(1);
    r_isolated.CreateNewNode(7, 0.0, 0.0, 0.0);
    r_isolated.CreateNewNode(8, 1.0, 0.0, 0.0);
    r_isolated.CreateNewNode(9, 2.0, 0.0, 0.0);
    r_isolated.CreateNewNode(10, 3.0, 0.0, 0.0);
    r_isolated.CreateNewCondition("LineCondition3D2N", 1, std::vector<IndexType>{8, 10}, p_properties);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_isolated, Globals::DataLocation::NodeNonHistorical, "nodal_max_edge"),
        "Nodes without incident edges found in \"isolated\" for the adaptive filter radius [ 2 nodes, node ids = 7, 9 ]");

    // Quadrilateral2D9: the centre node 9 lies on no edge
    auto& r_quad9 = model.CreateModelPart("quad9");
    auto p_quad9_properties = r_quad9.CreateNewProperties(1);
    const std::vector<std::array<double, 2>> quad9_positions{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}, {1.0, 0.0}, {2.0, 1.0}, {1.0, 2.0}, {0.0, 1.0}, {1.0, 1.0}};
    for (IndexType i = 0; i < 9; ++i) {
        r_quad9.CreateNewNode(i + 1, quad9_positions[i][0], quad9_positions[i][1], 0.0);
    }
    r_quad9.CreateNewElement("Element2D9N", 1, std::vector<IndexType>{1, 2, 3, 4, 5, 6, 7, 8, 9}, p_quad9_properties);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_quad9, Globals::DataLocation::NodeHistorical, "nodal_max_edge"),
        "[ 1 nodes, node ids = 9 ]. These nodes lie on no geometry edge");
    KRATOS_EXPECT_VECTOR_NEAR(Sizes(r_quad9, Globals::DataLocation::Element, "nodal_max_edge"), (std::vector<double>{2.0}), 1e-14);

    // zero-length edge
    r_isolated.CreateNewNode(11, 3.0, 0.0, 0.0);
    r_isolated.CreateNewCondition("LineCondition3D2N", 2, std::vector<IndexType>{10, 11}, p_properties);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_isolated, Globals::DataLocation::Condition, "entity_max_edge"),
        "Non-positive entity sizes found in 1 entities of \"isolated\" for the adaptive filter radius (degenerate entities?) [ entity ids = 2 ]");

    // non-finite coordinates
    r_isolated.GetNode(11).X() = std::numeric_limits<double>::quiet_NaN();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        AdaptiveFilterRadiusUtils::CalculateEntitySizes(r_isolated, Globals::DataLocation::Condition, "nodal_max_edge"),
        "Non-finite edge lengths found in 1 entities of \"isolated\"");
}

} // namespace Kratos::Testing
