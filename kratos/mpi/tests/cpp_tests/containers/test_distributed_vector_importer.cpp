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

// System includes
#include <numeric>

// External includes

// Project includes
#include "containers/distributed_system_vector.h"
#include "containers/distributed_numbering.h"
#include "containers/distributed_vector_importer.h"
#include "mpi/includes/mpi_data_communicator.h"
#include "mpi/testing/mpi_testing.h"

namespace Kratos::Testing {

static DistributedNumbering<std::size_t> MakeTestNumbering(const DataCommunicator& rComm)
{
    //every rank owns 4 entries, so the global size depends on the number of ranks but no partition is empty
    return DistributedNumbering<std::size_t>(rComm, static_cast<std::size_t>(4));
}

static void FillGlobalPattern(DistributedSystemVector<double, std::size_t>& rX)
{
    //entry i holds the value global_id + 1, so that imported values can be checked against their global ids
    for(std::size_t i = 0; i < rX.LocalSize(); ++i)
        rX[i] = static_cast<double>(rX.GetNumbering().GlobalId(i) + 1);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedVectorImporterImportLocalRemoteAndDuplicates, KratosMPICoreFastSuite)
{
    using IndexType = std::size_t;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    auto numbering = MakeTestNumbering(r_comm);
    const IndexType total_size = numbering.Size();
    DistributedSystemVector<double, IndexType> x(numbering);
    FillGlobalPattern(x);

    //mix of indices owned by this rank and by other ranks, with one repeated entry
    const std::vector<IndexType> to_import{0, numbering.GlobalId(0), total_size/2, total_size/2, total_size-1};

    DistributedVectorImporter<double, IndexType> importer(r_comm, to_import, numbering);
    KRATOS_EXPECT_EQ(&importer.GetComm(), &r_comm);

    auto imported = importer.ImportData(x);

    KRATOS_EXPECT_EQ(imported.size(), to_import.size());
    for(IndexType k = 0; k < to_import.size(); ++k)
        KRATOS_EXPECT_NEAR(imported[k], static_cast<double>(to_import[k] + 1), 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedVectorImporterCopyConstructorImportData, KratosMPICoreFastSuite)
{
    //The copy constructor of the importer must carry over the complete communication plan
    //(the imported data size and the per-color send lists), otherwise ImportData on the
    //copy allocates a garbage-size buffer and misses the entries to receive.
    using IndexType = std::size_t;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    auto numbering = MakeTestNumbering(r_comm);
    const IndexType total_size = numbering.Size();
    DistributedSystemVector<double, IndexType> x(numbering);
    FillGlobalPattern(x);

    const std::vector<IndexType> to_import{0, total_size/2, total_size/2, total_size-1};

    DistributedVectorImporter<double, IndexType> importer(r_comm, to_import, numbering);
    auto imported_direct = importer.ImportData(x);

    DistributedVectorImporter<double, IndexType> importer_copy(importer);
    auto imported_copy = importer_copy.ImportData(x);

    KRATOS_EXPECT_EQ(imported_copy.size(), imported_direct.size());
    for(IndexType k = 0; k < to_import.size(); ++k) {
        KRATOS_EXPECT_NEAR(imported_copy[k], imported_direct[k], 1e-14);
        KRATOS_EXPECT_NEAR(imported_copy[k], static_cast<double>(to_import[k] + 1), 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedVectorImporterEmptyAndFullImport, KratosMPICoreFastSuite)
{
    using IndexType = std::size_t;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    auto numbering = MakeTestNumbering(r_comm);
    const IndexType total_size = numbering.Size();
    DistributedSystemVector<double, IndexType> x(numbering);
    FillGlobalPattern(x);

    //importing nothing must produce an empty result
    const std::vector<IndexType> empty_ids;
    DistributedVectorImporter<double, IndexType> empty_importer(r_comm, empty_ids, numbering);
    auto empty_data = empty_importer.ImportData(x);
    KRATOS_EXPECT_EQ(empty_data.size(), static_cast<std::size_t>(0));

    //importing every global id must reproduce the whole vector in global id order
    std::vector<IndexType> all_ids(total_size);
    std::iota(all_ids.begin(), all_ids.end(), 0);
    DistributedVectorImporter<double, IndexType> full_importer(r_comm, all_ids, numbering);
    auto full_data = full_importer.ImportData(x);

    KRATOS_EXPECT_EQ(full_data.size(), all_ids.size());
    for(IndexType k = 0; k < total_size; ++k)
        KRATOS_EXPECT_NEAR(full_data[k], static_cast<double>(k + 1), 1e-14);
}

} // namespace Kratos::Testing
