//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | | |   (   |\__ `
//   _|\_\_| \__,_|_|  \___| ____/
//                  Multi-Physics
//
//  License:         BSD License
//  Kratos default license: kratos/license.txt
//

// System includes
#include <algorithm>
#include <set>

// Project includes
#include "containers/model.h"
#include "mpi/testing/mpi_testing.h"
#include "mpi/utilities/parallel_fill_communicator.h"
#include "processes/skin_detection_process.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(SkinDetectionProcessMPIInterfaceHashCollision, KratosMPICoreFastSuite)
{
    const DataCommunicator& r_data_communicator = Testing::GetDefaultDataCommunicator();
    const int rank = r_data_communicator.Rank();
    if (r_data_communicator.Size() < 2) {
        return;
    }

    // These distinct edges collide with the hash used by the Linux CI build.
    const std::vector<IndexType> first_edge{34053, 34054};
    const std::vector<IndexType> second_edge{38659, 38660};

    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(PARTITION_INDEX);
    const auto p_properties = r_model_part.CreateNewProperties(0);

    if (rank < 2) {
        for (const auto id : {34053, 34054, 38659, 38660}) {
            auto p_node = r_model_part.CreateNewNode(id, static_cast<double>(id), 0.0, 0.0);
            p_node->FastGetSolutionStepValue(PARTITION_INDEX) = 0;
        }
        const IndexType private_node_id = 100000000 + rank;
        auto p_private_node = r_model_part.CreateNewNode(private_node_id, 0.0, 1.0, 0.0);
        p_private_node->FastGetSolutionStepValue(PARTITION_INDEX) = rank;
        const auto& r_edge = rank == 0 ? first_edge : second_edge;
        r_model_part.CreateNewElement(
            "Element2D3N", 1, {r_edge[0], r_edge[1], private_node_id}, p_properties);
    }

    ParallelFillCommunicator(r_model_part, r_data_communicator).Execute();
    SkinDetectionProcess<2>(r_model_part).Execute();

    KRATOS_EXPECT_EQ(r_model_part.NumberOfConditions(), rank < 2 ? 3 : 0);
    KRATOS_EXPECT_EQ(r_data_communicator.SumAll(r_model_part.NumberOfConditions()), 6);
}

KRATOS_TEST_CASE_IN_SUITE(SkinDetectionProcessLargeMPIInterfaceExchange, KratosMPICoreFastSuite)
{
    constexpr std::size_t number_of_faces_per_neighbour = 16385;
    constexpr IndexType private_node_id_offset = 100000000;

    const DataCommunicator& r_data_communicator = Testing::GetDefaultDataCommunicator();
    const int rank = r_data_communicator.Rank();
    const int world_size = r_data_communicator.Size();
    if (world_size < 3) {
        return;
    }

    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(PARTITION_INDEX);
    const auto p_properties = r_model_part.CreateNewProperties(0);

    std::set<std::pair<IndexType, IndexType>> interface_edges;
    IndexType element_id = 1;
    const int first_neighbour = rank == 0 ? 1 : rank;
    const int last_neighbour = rank == 0 ? 2 : rank;

    if (rank <= 2) {
        for (int neighbour = first_neighbour; neighbour <= last_neighbour; ++neighbour) {
            for (std::size_t i = 0; i < number_of_faces_per_neighbour; ++i) {
                const IndexType edge_node_1 = 1 + 2 * (neighbour * number_of_faces_per_neighbour + i);
                const IndexType edge_node_2 = edge_node_1 + 1;
                const IndexType private_node = private_node_id_offset
                    + rank * 2 * number_of_faces_per_neighbour
                    + (neighbour - first_neighbour) * number_of_faces_per_neighbour
                    + i;

                const double x = 2.0 * i;
                const double y = 10.0 * neighbour;
                auto p_node_1 = r_model_part.CreateNewNode(edge_node_1, x, y, 0.0);
                auto p_node_2 = r_model_part.CreateNewNode(edge_node_2, x + 1.0, y, 0.0);
                auto p_private_node = r_model_part.CreateNewNode(private_node, x + 0.5, y + 1.0, 0.0);
                p_node_1->FastGetSolutionStepValue(PARTITION_INDEX) = 0;
                p_node_2->FastGetSolutionStepValue(PARTITION_INDEX) = 0;
                p_private_node->FastGetSolutionStepValue(PARTITION_INDEX) = rank;

                r_model_part.CreateNewElement(
                    "Element2D3N",
                    element_id++,
                    {edge_node_1, edge_node_2, private_node},
                    p_properties);
                interface_edges.emplace(edge_node_1, edge_node_2);
            }
        }
    }

    ParallelFillCommunicator(r_model_part, r_data_communicator).Execute();

    const auto& r_neighbour_indices = r_model_part.GetCommunicator().NeighbourIndices();
    const auto number_of_neighbours = std::count_if(
        r_neighbour_indices.begin(),
        r_neighbour_indices.end(),
        [](const int neighbour_rank) { return neighbour_rank >= 0; });
    KRATOS_EXPECT_EQ(number_of_neighbours, rank == 0 ? 2 : (rank <= 2 ? 1 : 0));

    SkinDetectionProcess<2>(r_model_part).Execute();

    for (const auto& r_condition : r_model_part.Conditions()) {
        const auto& r_geometry = r_condition.GetGeometry();
        const std::pair<IndexType, IndexType> edge = std::minmax(r_geometry[0].Id(), r_geometry[1].Id());
        KRATOS_EXPECT_EQ(interface_edges.find(edge) == interface_edges.end(), true);
    }

    const std::size_t expected_local_conditions =
        rank == 0 ? 4 * number_of_faces_per_neighbour
        : rank <= 2 ? 2 * number_of_faces_per_neighbour
        : 0;
    KRATOS_EXPECT_EQ(r_model_part.NumberOfConditions(), expected_local_conditions);
    KRATOS_EXPECT_EQ(
        r_data_communicator.SumAll(r_model_part.NumberOfConditions()),
        8 * number_of_faces_per_neighbour);
}

} // namespace Kratos::Testing
