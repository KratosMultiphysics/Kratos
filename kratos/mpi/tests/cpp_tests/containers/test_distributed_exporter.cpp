//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Riccardo Rossi
//

// System includes
#include <iostream>

// External includes

// Project includes
#include "mpi/testing/mpi_testing.h"
#include "containers/distributed_system_vector.h"
#include "containers/distributed_vector_exporter.h"

namespace Kratos::Testing {

KRATOS_TEST_CASE_IN_SUITE(DistributedVectorExporter, KratosMPICoreFastSuite)
{
    using IndexType = std::size_t;
    auto& r_comm = Testing::GetDefaultDataCommunicator();

    IndexType local_size = 4;
    DistributedNumbering<IndexType> numbering(r_comm,local_size);

    IndexType total_size =numbering.Size();
    DistributedSystemVector<double,IndexType> x(numbering);
    x.SetValue(0.0);

    //test exporting
    std::vector<IndexType> indices_to_export;
    std::vector<double> data_to_export;
    if(r_comm.Rank() == 0) {
        indices_to_export.push_back(0);
        data_to_export.push_back(5.0);

        indices_to_export.push_back(total_size/2);
        data_to_export.push_back(9.0);

        indices_to_export.push_back(total_size-1);
        data_to_export.push_back(15.0);
    }

    DistributedVectorExporter<IndexType> exporter(r_comm,indices_to_export,x.GetNumbering());
    exporter.Apply(x,data_to_export);

    if(x.GetNumbering().IsLocal(0)) {
        KRATOS_EXPECT_NEAR(x[x.GetNumbering().LocalId(0)], 5.0, 1e-14);
    }

    if(x.GetNumbering().IsLocal(total_size/2)) {
        KRATOS_EXPECT_NEAR(x[x.GetNumbering().LocalId(total_size/2)], 9.0, 1e-14);
    }

    if(x.GetNumbering().IsLocal(total_size-1)) {
        KRATOS_EXPECT_NEAR(x[x.GetNumbering().LocalId(total_size-1)], 15.0, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedVectorExporterNonCanonicalSource, KratosMPICoreFastSuite)
{
    using IndexType = std::size_t;
    auto& r_comm = Testing::GetDefaultDataCommunicator();

    const IndexType local_size = 4;
    DistributedNumbering<IndexType> numbering(r_comm, local_size);
    const IndexType total_size = numbering.Size();
    const IndexType my_rank = static_cast<IndexType>(r_comm.Rank());

    // Deliberately unsorted source order: the ascending global ids rotated by one position, so
    // that (with at least two ranks) the per-rank send blocks neither start with rank 0's block
    // nor follow the canonical rank order. The list also contains entries owned by the calling
    // rank itself, which the exporter applies locally without communication; with two ranks
    // this is what makes the source non-canonical, since a single destination rank always
    // yields one contiguous block.
    std::vector<IndexType> indices(total_size);
    for (IndexType g = 0; g < total_size; ++g) {
        indices[g] = (g + 1) % total_size;
    }

    // Serial reference: position p of this rank accumulates, from every rank q (including this
    // one, whose self-owned entries are applied locally without communication), the value
    // q*1000 + g of every global id g owned by this rank. All ranks use the same source list,
    // so rank q associates the value q*1000 + g with the source position of g in that list.
    const IndexType num_ranks = static_cast<IndexType>(r_comm.Size());
    std::vector<double> expected(local_size, 0.0);
    for (IndexType q = 0; q < num_ranks; ++q) {
        for (std::size_t i = 0; i < indices.size(); ++i) {
            const IndexType g = indices[i];
            if (numbering.OwnerRank(g) != my_rank) {
                continue;
            }
            expected[numbering.RemoteLocalId(g, my_rank)] += static_cast<double>(q) * 1000.0 + static_cast<double>(g);
        }
    }

    // 1 - fallback path: the source is not in canonical per-rank block order, so Apply()
    // reorders the source values locally into contiguous send blocks before communicating.
    std::vector<double> data(total_size);
    for (std::size_t i = 0; i < indices.size(); ++i) {
        data[i] = static_cast<double>(my_rank) * 1000.0 + static_cast<double>(indices[i]);
    }
    DistributedSystemVector<double,IndexType> x(numbering);
    x.SetValue(0.0);
    DistributedVectorExporter<IndexType> exporter(r_comm, indices, numbering);
    if (r_comm.Size() > 1) {
        KRATOS_EXPECT_FALSE(exporter.IsSourceCanonical());
    }
    exporter.Apply(x, data);
    for (IndexType p = 0; p < local_size; ++p) {
        KRATOS_EXPECT_NEAR(x[p], expected[p], 1e-14);
    }

    // 2 - the same exchange with a sorted (canonical) source list gives identical results
    std::vector<IndexType> sorted_indices(total_size);
    std::vector<double> sorted_data(total_size);
    for (IndexType g = 0; g < total_size; ++g) {
        sorted_indices[g] = g;
        sorted_data[g] = static_cast<double>(my_rank) * 1000.0 + static_cast<double>(g);
    }
    DistributedSystemVector<double,IndexType> x2(numbering);
    x2.SetValue(0.0);
    DistributedVectorExporter<IndexType> exporter_canonical(r_comm, sorted_indices, numbering);
    if (r_comm.Size() > 1) {
        KRATOS_EXPECT_TRUE(exporter_canonical.IsSourceCanonical());
    }
    exporter_canonical.Apply(x2, sorted_data);
    for (IndexType p = 0; p < local_size; ++p) {
        KRATOS_EXPECT_NEAR(x[p], x2[p], 1e-14);
    }

    // 3 - SourceOffset variant: the source array is laid out as [local entries | send blocks],
    // as for DistributedSystemVector::value_data(); the marker prefix must never be sent.
    std::vector<double> source_with_offset(local_size + total_size);
    for (IndexType p = 0; p < local_size; ++p) {
        source_with_offset[p] = 100000.0 + static_cast<double>(p); // marker: must not be sent
    }
    for (std::size_t i = 0; i < indices.size(); ++i) {
        source_with_offset[local_size + i] = data[i];
    }
    DistributedSystemVector<double,IndexType> y(numbering);
    y.SetValue(0.0);
    DistributedVectorExporter<IndexType> exporter_with_offset(r_comm, indices, numbering, local_size);
    exporter_with_offset.Apply(y, source_with_offset);
    for (IndexType p = 0; p < local_size; ++p) {
        KRATOS_EXPECT_NEAR(y[p], expected[p], 1e-14);
    }
}

} // namespace Kratos::Testing
