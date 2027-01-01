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
#include <sstream>

// External includes

// Project includes
#include "containers/distributed_system_vector.h"
#include "containers/distributed_vector_importer.h"
#include "mpi/includes/mpi_data_communicator.h"
#include "mpi/testing/mpi_testing.h"
#include "mpi/tests/test_utilities/distributed_sparse_containers_test_utilities.h"
#include "mpi/utilities/amgcl_distributed_csr_conversion_utilities.h"
#include "mpi/utilities/amgcl_distributed_csr_spmm_utilities.h"
#include "utilities/openmp_utils.h"
#include "utilities/builtin_timer.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorAssembly, KratosMPICoreFastSuite)
{
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<DistributedSparseContainersTestUtilities::IndexType>(40, world_size, my_rank);
    auto reference_b_map = DistributedSparseContainersTestUtilities::GetReferenceVectorAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<DistributedSparseContainersTestUtilities::IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<DistributedSparseContainersTestUtilities::IndexType> dist_sparse_graph(dofs_bounds[1] - dofs_bounds[0], r_comm);
    IndexPartition<DistributedSparseContainersTestUtilities::IndexType>(connectivities.size()).for_each([&](DistributedSparseContainersTestUtilities::IndexType i) {
        dist_sparse_graph.AddEntries(connectivities[i]);
    });
    dist_sparse_graph.Finalize();

    //FEM assembly
    DistributedSystemVector<> b(dist_sparse_graph);
    b.SetValue(0.0);
    b.BeginAssemble();
    for(const auto& c : connectivities) {
        Vector vdata = ScalarVector(c.size(), 1.0);
        b.Assemble(vdata,c);
    }
    b.FinalizeAssemble();

    DistributedSparseContainersTestUtilities::IndexType local_size = b.LocalSize();
    for(unsigned int i = 0; i < local_size; ++i) {
        auto global_i = b.GetNumbering().GlobalId(i);
        auto it = reference_b_map.find(global_i);
        const auto& ref_value = it->second;
        KRATOS_EXPECT_NEAR(b(i),  ref_value, 1e-14 );
    }

    //test importing
    std::vector<DistributedSparseContainersTestUtilities::IndexType> to_import{39, 0,37,2};
    DistributedVectorImporter<double, DistributedSparseContainersTestUtilities::IndexType> importer(b.GetComm(), to_import, b.GetNumbering()); //this operation is expensive since it requires mounting the communication plan
    auto x = importer.ImportData(b);
    KRATOS_EXPECT_NEAR(x[0],  3, 1e-14 );
    KRATOS_EXPECT_NEAR(x[1],  1, 1e-14 );
    KRATOS_EXPECT_NEAR(x[2],  4, 1e-14 );
    KRATOS_EXPECT_NEAR(x[3],  2, 1e-14 );
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorOperations, KratosMPICoreFastSuite)
{
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    DistributedSparseContainersTestUtilities::IndexType local_size = 4;
    DistributedNumbering<DistributedSparseContainersTestUtilities::IndexType> numbering(r_comm, local_size);
    DistributedSystemVector<double,DistributedSparseContainersTestUtilities::IndexType> a(numbering);
    KRATOS_EXPECT_EQ(a.LocalSize(), local_size);
    a.SetValue(5.0);
    for(unsigned int i=0; i<a.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(a[i], 5.0,1e-14);
    }

    DistributedSystemVector<double,DistributedSparseContainersTestUtilities::IndexType> b(numbering);
    b.SetValue(3.0);
    KRATOS_EXPECT_EQ(b.LocalSize(), local_size);
    for(unsigned int i=0; i<b.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(b[i], 3.0,1e-14);
    }

    DistributedSystemVector<double,DistributedSparseContainersTestUtilities::IndexType> c(a);
    KRATOS_EXPECT_EQ(c.LocalSize(), local_size);
    KRATOS_EXPECT_EQ(c.Size(), local_size*r_comm.Size());
    for(unsigned int i=0; i<c.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(c[i], 5.0,1e-14);
    }

    c += b;
    for(unsigned int i=0; i<c.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(c[i], 8.0,1e-14);
    }

    c -= b;
    for(unsigned int i=0; i<c.LocalSize(); ++i)
        KRATOS_EXPECT_NEAR(c[i], 5.0,1e-14);

    c.Add(3.0,a);
    for(unsigned int i=0; i<c.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(c[i], 20.0,1e-14);
    }

    c*=2.0;
    for(unsigned int i=0; i<c.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(c[i], 40.0,1e-14);
    }

    c/=4.0;
    for(unsigned int i=0; i<c.LocalSize(); ++i) {
        KRATOS_EXPECT_NEAR(c[i], 10.0,1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorNormAndDot, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    DistributedNumbering<IndexType> numbering(r_comm, static_cast<IndexType>(4));
    const IndexType total_size = numbering.Size();

    DistributedSystemVector<double, IndexType> a(numbering);
    DistributedSystemVector<double, IndexType> ones(numbering);
    for(IndexType i=0; i<a.LocalSize(); ++i) {
        a[i] = static_cast<double>(numbering.GlobalId(i) + 1);
        ones[i] = 1.0;
    }

    double expected_norm_squared = 0.0;
    double expected_dot = 0.0;
    for(IndexType g=0; g<total_size; ++g) {
        const double v = static_cast<double>(g + 1);
        expected_norm_squared += v*v;
        expected_dot += v;
    }

    KRATOS_EXPECT_NEAR(a.Norm(), std::sqrt(expected_norm_squared), 1e-12);

    //Dot gathers the result on rank 0 by default; all other ranks receive -1
    const double dot_on_rank0 = a.Dot(ones);
    if(r_comm.Rank() == 0) {
        KRATOS_EXPECT_NEAR(dot_on_rank0, expected_dot, 1e-12);
    } else {
        KRATOS_EXPECT_NEAR(dot_on_rank0, -1.0, 1e-15);
    }

    //the reduction can also be gathered on another rank
    if(r_comm.Size() > 1) {
        const double dot_on_rank1 = a.Dot(ones, 1);
        if(r_comm.Rank() == 1) {
            KRATOS_EXPECT_NEAR(dot_on_rank1, expected_dot, 1e-12);
        } else {
            KRATOS_EXPECT_NEAR(dot_on_rank1, -1.0, 1e-15);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorCopyAssignment, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    DistributedNumbering<IndexType> numbering(r_comm, static_cast<IndexType>(4));

    DistributedSystemVector<double, IndexType> a(numbering);
    for(IndexType i=0; i<a.LocalSize(); ++i)
        a[i] = static_cast<double>(numbering.GlobalId(i) + 1);

    DistributedSystemVector<double, IndexType> b(numbering);
    b.SetValue(-100.0);

    b = a; //copy assignment

    KRATOS_EXPECT_EQ(b.Size(), a.Size());
    KRATOS_EXPECT_EQ(b.LocalSize(), a.LocalSize());
    for(IndexType i=0; i<b.LocalSize(); ++i)
        KRATOS_EXPECT_NEAR(b[i], static_cast<double>(numbering.GlobalId(i) + 1), 1e-14);

    //the copy must be independent from the original
    a.SetValue(7.0);
    for(IndexType i=0; i<b.LocalSize(); ++i)
        KRATOS_EXPECT_NEAR(b[i], static_cast<double>(numbering.GlobalId(i) + 1), 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorCopyAfterBeginAssemble, KratosMPICoreFastSuite)
{
    //Copying a vector after BeginAssemble() must also copy the mounted exporter, so that
    //the copy can complete the assembly cycle exactly like the original.
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto reference_b_map = DistributedSparseContainersTestUtilities::GetReferenceVectorAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> dist_sparse_graph(dofs_bounds[1] - dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        dist_sparse_graph.AddEntries(connectivities[i]);
    });
    dist_sparse_graph.Finalize();

    DistributedSystemVector<double, IndexType> b1(dist_sparse_graph);
    b1.SetValue(0.0);
    b1.BeginAssemble();

    //The copy is made while the exporter of b1 is mounted
    DistributedSystemVector<double, IndexType> b2(b1);

    for(const auto& c : connectivities) {
        Vector vdata = ScalarVector(c.size(), 1.0);
        b1.Assemble(vdata,c);
        b2.Assemble(vdata,c);
    }
    b1.FinalizeAssemble();
    b2.FinalizeAssemble();

    for(IndexType i=0; i<b1.LocalSize(); ++i) {
        auto global_i = b1.GetNumbering().GlobalId(i);
        const auto& ref_value = reference_b_map.find(global_i)->second;
        KRATOS_EXPECT_NEAR(b1(i), ref_value, 1e-14);
        KRATOS_EXPECT_NEAR(b2(i), ref_value, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorAddEntriesManualAssemble, KratosMPICoreFastSuite)
{
    //A vector built from a DistributedNumbering cannot assemble remote entries unless they
    //are registered beforehand through AddEntry / AddEntries. Here every rank contributes
    //to the first global id owned by every non-empty rank and we check that the owners
    //receive exactly one contribution per rank.
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    const IndexType N = 40;
    //note: this partitions the global size uniformly (remainder to the last rank), exactly like OpenMPUtils::DivideInPartitions
    DistributedNumbering<IndexType> numbering(r_comm, N, r_comm.Size());
    const auto& r_bounds = numbering.GetCpuBounds();
    DistributedSystemVector<double, IndexType> v(numbering);
    v.SetValue(0.0);

    //the target ids are the first global id of every non-empty rank (identical list on all ranks)
    std::vector<IndexType> target_ids;
    for(IndexType r=0; r+1<r_bounds.size(); ++r)
        if(r_bounds[r+1] > r_bounds[r])
            target_ids.push_back(r_bounds[r]);
    KRATOS_ERROR_IF(target_ids.empty()) << "No rank owns any entry" << std::endl;

    //register half of the targets through AddEntry and half through AddEntries
    for(IndexType k=0; k<target_ids.size(); ++k) {
        if(k % 2 == 0) {
            v.AddEntry(target_ids[k]);
        } else {
            std::vector<IndexType> one_entry{target_ids[k]};
            v.AddEntries(one_entry.begin(), one_entry.end());
        }
    }

    v.BeginAssemble();
    Vector contributions = ScalarVector(target_ids.size(), 2.5);
    v.Assemble(contributions, target_ids);
    v.FinalizeAssemble();

    //every rank contributed 2.5 to every target, so each target holds 2.5 * world_size,
    //while all the other locally owned entries must remain zero
    const IndexType rank = static_cast<IndexType>(r_comm.Rank());
    if(r_bounds[rank+1] > r_bounds[rank]) {
        const IndexType first_local = numbering.LocalId(r_bounds[rank]);
        KRATOS_EXPECT_NEAR(v(first_local), 2.5*static_cast<double>(r_comm.Size()), 1e-9);
        for(IndexType i=first_local+1; i<v.LocalSize(); ++i)
            KRATOS_EXPECT_NEAR(v[i], 0.0, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorInfoAndPrint, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    DistributedNumbering<IndexType> numbering(r_comm, static_cast<IndexType>(4));
    DistributedSystemVector<double, IndexType> v(numbering);
    v.SetValue(3.0);

    KRATOS_EXPECT_NE(v.Info().find("DistributedSystemVector"), std::string::npos);

    std::ostringstream stream;
    stream << v; //calls PrintInfo followed by PrintData
    KRATOS_EXPECT_NE(stream.str().find("Local Size ="), std::string::npos);
    KRATOS_EXPECT_NE(stream.str().find("Total Size ="), std::string::npos);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorClear, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    DistributedNumbering<IndexType> numbering(r_comm, static_cast<IndexType>(4));

    DistributedSystemVector<double, IndexType> v(numbering);
    v.SetValue(3.0);
    KRATOS_EXPECT_GT(v.Size(), static_cast<IndexType>(0));

    //mount the exporter mid-cycle, so that Clear() must also drop it
    v.BeginAssemble();

    v.Clear();

    //all the size queries must report zero, consistently with the emptied local data
    KRATOS_EXPECT_EQ(v.Size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(v.LocalSize(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(v.GetNumbering().Size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(v.GetNumbering().LocalSize(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(v.GetLocalData().size(), static_cast<IndexType>(0));

    //the reduction operations are well defined (and zero) on an empty vector
    KRATOS_EXPECT_NEAR(v.Norm(), 0.0, 1e-14);
    const double dot_after_clear = v.Dot(v);
    if(r_comm.Rank() == 0) {
        KRATOS_EXPECT_NEAR(dot_after_clear, 0.0, 1e-14);
    } else {
        KRATOS_EXPECT_NEAR(dot_after_clear, -1.0, 1e-15); //standard non-gatherer sentinel
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedSystemVectorExporterCache, KratosMPICoreFastSuite)
{
    //Repeated assembly cycles with an unchanged sparsity pattern must reuse the cached
    //DistributedVectorExporter (no redundant collective setup), while any change of the
    //non-local structure must force a rebuild.
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    const IndexType N = 40;
    DistributedNumbering<IndexType> numbering(r_comm, N, r_comm.Size());
    const auto& r_bounds = numbering.GetCpuBounds();
    DistributedSystemVector<double, IndexType> v(numbering);
    v.SetValue(0.0);

    //the first BeginAssemble mounts the exporter
    v.BeginAssemble();
    const auto* p_exporter_first = &v.GetExporter();

    //with an unchanged sparsity the very same exporter object must be reused
    for(int cycle=0; cycle<2; ++cycle) {
        v.FinalizeAssemble();
        v.BeginAssemble();
        KRATOS_EXPECT_EQ(&v.GetExporter(), p_exporter_first);
    }
    v.FinalizeAssemble();

    //registering a new non-local id changes the sparsity, forcing a rebuild
    if(r_comm.Size() > 1) {
        const IndexType rank = static_cast<IndexType>(r_comm.Rank());
        IndexType remote_id = 0;
        bool found = false;
        if(rank + 1 < static_cast<IndexType>(r_comm.Size())) {
            remote_id = r_bounds[rank + 1]; //first DOF of the next rank
            found = true;
        } else if(rank > 0 && r_bounds[rank] > r_bounds[rank - 1]) {
            remote_id = r_bounds[rank] - 1; //last DOF of the previous rank
            found = true;
        }
        KRATOS_ERROR_IF(!found) << "No other rank owns any entry" << std::endl;

        v.AddEntry(remote_id);
        v.BeginAssemble();
        KRATOS_EXPECT_NE(&v.GetExporter(), p_exporter_first);
        v.FinalizeAssemble();
    }
}

} // namespace Kratos::Testing
