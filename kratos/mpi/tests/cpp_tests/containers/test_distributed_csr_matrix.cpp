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
#include <set>
#include <utility>

// External includes

// Project includes
#include "containers/sparse_contiguous_row_graph.h"
#include "containers/distributed_sparse_graph.h"
#include "containers/distributed_csr_matrix.h"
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

static DistributedCsrMatrix<double, DistributedSparseContainersTestUtilities::IndexType>
AssembleDistributedMatrix(
    const DataCommunicator& rComm,
    const std::vector<DistributedSparseContainersTestUtilities::IndexType>& rDofsBounds,
    const DistributedSparseContainersTestUtilities::ElementConnectivityType& rConnectivities)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;

    DistributedSparseGraph<IndexType> A_graph(rDofsBounds[1]-rDofsBounds[0], rComm);
    IndexPartition<IndexType>(rConnectivities.size()).for_each([&](IndexType i) {
        A_graph.AddEntries(rConnectivities[i]);
    });
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : rConnectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    return A;
}

static CsrMatrix<double, DistributedSparseContainersTestUtilities::IndexType>
AssembleSerialMatrix(
    DistributedSparseContainersTestUtilities::IndexType N,
    const DistributedSparseContainersTestUtilities::ElementConnectivityType& rConnectivities)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;

    SparseContiguousRowGraph<IndexType> A_graph(N);
    for(const auto& c : rConnectivities)
        A_graph.AddEntries(c);
    A_graph.Finalize();

    CsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : rConnectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    return A;
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixConstruction, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto reference_A_map = DistributedSparseContainersTestUtilities::GetReferenceMatrixAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        A_graph.AddEntries(connectivities[i]);
    });
    A_graph.Finalize();

    //FEM assembly
    DistributedCsrMatrix<double,IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : connectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    for(const auto& item : reference_A_map) {
        auto global_i = item.first.first;
        auto global_j = item.first.second;
        const double reference_value = item.second;
        const double value = A.GetLocalDataByGlobalId(global_i, global_j);
        KRATOS_EXPECT_NEAR(reference_value, value, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixCopyReconstructsAccessPointers, KratosMPICoreFastSuite)
{
    //A copy of a DistributedCsrMatrix duplicates the contiguous master storage together with
    //the rank-indexed communication metadata (send slices, recv slices, recv scatter indices).
    //The metadata is only consumed by FinalizeAssemble(), so we check that a copied matrix
    //communicates exactly like the original one in a subsequent assembly cycle.
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto reference_A_map = DistributedSparseContainersTestUtilities::GetReferenceMatrixAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        A_graph.AddEntries(connectivities[i]);
    });
    A_graph.Finalize();

    //First assembly on the original matrix
    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : connectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    //Sanity check the original against the serial reference
    for(const auto& item : reference_A_map) {
        auto global_i = item.first.first;
        auto global_j = item.first.second;
        KRATOS_EXPECT_NEAR(A.GetLocalDataByGlobalId(global_i, global_j), item.second, 1e-14);
    }

    //Copy ctor duplicates the master storage and the communication metadata
    DistributedCsrMatrix<double, IndexType> B(A);

    //Right after copying, B must hold the same values as A
    for(const auto& item : reference_A_map) {
        auto global_i = item.first.first;
        auto global_j = item.first.second;
        KRATOS_EXPECT_NEAR(B.GetLocalDataByGlobalId(global_i, global_j), item.second, 1e-14);
    }

    //Second identical assembly pass on both matrices. On B this exercises the communication
    //metadata copied by the copy ctor: if it is wrong, B silently loses the neighbor contributions.
    A.BeginAssemble();
    B.BeginAssemble();
    for(const auto& c : connectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
        B.Assemble(data,c);
    }
    A.FinalizeAssemble();
    B.FinalizeAssemble();

    //After two identical passes every entry must be exactly twice the reference (A guards the
    //expectation itself, B must match it too)
    for(const auto& item : reference_A_map) {
        auto global_i = item.first.first;
        auto global_j = item.first.second;
        KRATOS_EXPECT_NEAR(A.GetLocalDataByGlobalId(global_i, global_j), 2.0*item.second, 1e-14);
        KRATOS_EXPECT_NEAR(B.GetLocalDataByGlobalId(global_i, global_j), 2.0*item.second, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixSpMV, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto reference_A_map = DistributedSparseContainersTestUtilities::GetReferenceMatrixAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        A_graph.AddEntries(connectivities[i]);
    });
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : connectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    //Test SPMV
    //here we test SPMV by a vector of 1s
    DistributedSystemVector<> y(A_graph);
    DistributedSystemVector<> b(A_graph);
    y.SetValue(0.0);
    b.SetValue(1.0);

    A.SpMV(b,y); //y+=A*b

    std::vector<double> reference_spmv_res{4,12,8,12,12,12,20,24,16,16,8,16,12,4,24,12,20,12,24,12,0,4,16,4,16,16,24,4,20,8,8,12,4,16,4,20,8,16,4,12};
    for(unsigned int i=0; i<y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i],  reference_spmv_res[global_i], 1e-14 );
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixToAMGCLMatrix, KratosCoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto reference_A_map = DistributedSparseContainersTestUtilities::GetReferenceMatrixAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        A_graph.AddEntries(connectivities[i]);
    });
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : connectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    DistributedSystemVector<> y(A_graph);
    DistributedSystemVector<> b(A_graph);

    //testing AMGCL interface
    bool move_to_backend = true;
    auto offdiag_global_index2 = A.GetOffDiagonalIndex2DataInGlobalNumbering();
    auto pAmgcl = AmgclDistributedCSRConversionUtilities::ConvertToAmgcl<double,IndexType>(A, offdiag_global_index2, move_to_backend);

    y.SetValue(0.0);
    b.SetValue(1.0);
    pAmgcl->mul(1.0,b,1.0,y);

    std::vector<double> reference_spmv_res{4,12,8,12,12,12,20,24,16,16,8,16,12,4,24,12,20,12,24,12,0,4,16,4,16,16,24,4,20,8,8,12,4,16,4,20,8,16,4,12};
    for(unsigned int i=0; i<y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i], reference_spmv_res[global_i], 1e-14 );
    }

    //check round trip krtos_csr->amgcl->kratos_csr
    move_to_backend = false; //note that the "move_to_backend needs to be set to false to be able to do the round trip"
    offdiag_global_index2 = A.GetOffDiagonalIndex2DataInGlobalNumbering();
    pAmgcl = AmgclDistributedCSRConversionUtilities::ConvertToAmgcl<double,IndexType>(A, offdiag_global_index2, move_to_backend);

    //convert back to CSR matrix
    DistributedCsrMatrix<double, IndexType>::Pointer p_A_reconverted =
        AmgclDistributedCSRConversionUtilities::ConvertToCsrMatrix<double,IndexType>(*pAmgcl, r_comm);

    y.SetValue(0.0);
    b.SetValue(1.0);
    p_A_reconverted->SpMV(b,y); //y+=A*b

    for(unsigned int i = 0; i < y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i],  reference_spmv_res[global_i], 1e-14 );
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixRectangularMatrix, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    IndexType col_divider = 3; //ratio of size between columns and row indices

    //*************************************************************************
    //compute reference solution - serial mode
    std::vector<IndexType> all_el_bounds{0,31};
    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(all_el_bounds);
    SparseContiguousRowGraph<IndexType> A_graph_serial(40);

    IndexPartition<IndexType>(all_connectivities.size()).for_each([&](IndexType i) {
        std::vector<IndexType> row_ids = all_connectivities[i];
        std::vector<IndexType> col_ids{row_ids[0]/col_divider, row_ids[1]/col_divider};
        A_graph_serial.AddEntries(row_ids, col_ids);
    });
    A_graph_serial.Finalize();

    CsrMatrix<double, IndexType> A_serial(A_graph_serial);

    A_serial.BeginAssemble();
    for(const auto& c : all_connectivities) {
        std::vector<IndexType> row_ids = c;
        std::vector<IndexType> col_ids{row_ids[0]/col_divider, row_ids[1]/col_divider};
        Matrix data = ScalarMatrix(row_ids.size(), col_ids.size(), 1.0);
        A_serial.Assemble(data,row_ids, col_ids);
    }
    A_serial.FinalizeAssemble();

    auto reference_A_map = A_serial.ToMap();

    //here we test SPMV by a vector of 1s
    SystemVector<> yserial(A_serial.size1()); //destination vector
    yserial.SetValue(0.0);

    SystemVector<> xserial(A_serial.size2()); //origin vector
    xserial.SetValue(1.0);

    A_serial.SpMV(xserial,yserial);

    //*************************************************************************
    int world_size =r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        std::vector<IndexType> row_ids = connectivities[i];
        std::vector<IndexType> col_ids{row_ids[0]/col_divider, row_ids[1]/col_divider};
        A_graph.AddEntries(row_ids, col_ids);
    });
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);

    A.BeginAssemble();
    for(const auto& c : connectivities) {
        std::vector<IndexType> row_ids = c;
        std::vector<IndexType> col_ids{row_ids[0]/col_divider, row_ids[1]/col_divider};
        Matrix data = ScalarMatrix(row_ids.size(), col_ids.size(), 1.0);
        A.Assemble(data,row_ids, col_ids);
    }
    A.FinalizeAssemble();

    auto A_map = A.ToMap();
    //check that all "local" values in reference_A_map also appear in A_map
    for (const auto& item : reference_A_map) {
        IndexType i = item.first.first;
        if(A.GetRowNumbering().IsLocal(i)) {
            IndexType j = item.first.second;
            double reference_v = item.second;
            if(A_map.find(item.first) == A_map.end())
                KRATOS_ERROR << "entry " << i << " " << j << "not found in A_map" <<std::endl;

            double v = A_map.find(item.first)->second;
            KRATOS_EXPECT_NEAR(v,reference_v,1e-14);
        }
    }

    //here we test SPMV by a vector of 1s
    DistributedSystemVector<> y(A_graph); //destination vector
    y.SetValue(0.0);

    DistributedSystemVector<> x(A.GetColNumbering()); //origin vector
    x.SetValue(1.0);
    A.SpMV(x,y);

    for(IndexType i_local = 0; i_local < y.LocalSize(); ++i_local) {
        IndexType i_global = y.GetNumbering().GlobalId(i_local);
        KRATOS_EXPECT_NEAR(y[i_local], yserial(i_global), 1e-14);
    }

    //check TransposeSpMV
    x.SetValue(0.0);
    y.SetValue(1.0);
    //note: TransposeSpMV always returns the exporter it used (constructed on the fly here), owned by the caller
    auto p_transpose_exporter = A.TransposeSpMV(y, x);

    std::vector<double> reference_transpose_spmv_res{20,8,16,20,8,32,28,4,52,16,8,24,12};
    for(unsigned int i=0; i<x.LocalSize(); ++i) {
        IndexType global_i = x.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(x[i],  reference_transpose_spmv_res[global_i], 1e-14 );
    }

}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrix1DLaplacianAMGCLConstruction, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    IndexType max_size = 3;
    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(max_size, world_size, my_rank);

    Matrix local_matrix(2,2); //we will assemble a 1D laplacian
    local_matrix(0,0) = 1.0;
    local_matrix(0,1) = -1.0;
    local_matrix(1,0) = -1.0;
    local_matrix(1,1) = 1.0;
    DenseVector<IndexType> connectivities(2);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    for (IndexType i = dofs_bounds[0]; i < dofs_bounds[1]; ++i) {
        if (i+1<max_size) {
            connectivities[0] = i;
            connectivities[1] = i+1;
            A_graph.AddEntries(connectivities);
        }
    }
    A_graph.Finalize();

    //Test SPMV
    DistributedCsrMatrix<double, IndexType> A(A_graph);

    A.BeginAssemble();
    for (IndexType i = dofs_bounds[0]; i < dofs_bounds[1]; ++i) {
        if (i+1<max_size) {
            connectivities[0] = i;
            connectivities[1] = i+1;
            A.Assemble(local_matrix,connectivities);
        }
    }
    A.FinalizeAssemble();

    bool move_to_backend = false;
    auto offdiag_global_index2 = A.GetOffDiagonalIndex2DataInGlobalNumbering();
    auto pA_amgcl = AmgclDistributedCSRConversionUtilities::ConvertToAmgcl<double,IndexType>(A, offdiag_global_index2, move_to_backend);
    auto A_reconverted = AmgclDistributedCSRConversionUtilities::ConvertToCsrMatrix<double, IndexType>(*pA_amgcl, A.GetComm());
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixSmallRectangularMatrixMultiply, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size =r_comm.Size();
    int my_rank = r_comm.Rank();

    // matrix A
    //[[1,0,0,7,2],
    // [0,3,0,0,0],
    // [0,0,0,7,7]]
    DistributedSparseContainersTestUtilities::MatrixMapType A_map {
        {{0,0},1.0}, {{0,3},7.0}, {{0,4},2.0},
        {{1,1},3.0},
        {{2,3},7.0}, {{2,4},7.0}
    };

    IndexType A_size1 = 3;
    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(A_size1, world_size, my_rank);
    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    for(const auto& item : A_map) {
        IndexType i = item.first.first;
        IndexType j = item.first.second;
        if( A_graph.GetRowNumbering().IsLocal(i)) {
            A_graph.AddEntry(i, j);
        }
    }
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& item : A_map) {
        IndexType i = item.first.first;
        IndexType j = item.first.second;
        double value = item.second;
        if (A.GetRowNumbering().IsLocal(i)) {
            A.AssembleEntry(value, i, j);
        }
    }
    A.FinalizeAssemble();

    // matrix B
    // [[1,0,0],
    // [0,2,3],
    // [0,3,0],
    // [0,0,0],
    // [5,0,6]]
    DistributedSparseContainersTestUtilities::MatrixMapType B_map {
        {{0,0},1.0},
        {{1,1},2.0}, {{1,2},3.0},
        {{2,1},3.0},
        //empty row
        {{4,0},5.0}, {{4,2},6.0},
    };

    IndexType B_size1 = 5;
    dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(B_size1, world_size, my_rank);

    DistributedSparseGraph<IndexType> B_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    for (const auto& item : B_map) {
        IndexType i = item.first.first;
        IndexType j = item.first.second;
        if( B_graph.GetRowNumbering().IsLocal(i)) {
            B_graph.AddEntry(i, j);
        }
    }
    B_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> B(B_graph);
    B.BeginAssemble();
    for(const auto& item : B_map) {
        IndexType i = item.first.first;
        IndexType j = item.first.second;
        double value = item.second;
        if(B.GetRowNumbering().IsLocal(i)) {
            B.AssembleEntry(value, i, j);
        }
    }
    B.FinalizeAssemble();

    // //Cref = A@B
    //[[11,  0, 12],
    // [ 0,  6,  9],
    // [35,  0, 42]]
    DistributedSparseContainersTestUtilities::MatrixMapType Cref {
        {{0,0},11.0}, {{0,2},12.0},
        {{1,1},6.0}, {{1,2},9.0},
        {{2,0},35.0}, {{2,2},42.0}
    };

    auto pC = DistributedAmgclCSRSpMMUtilities::SparseMultiply<double,IndexType>(A,B); //C=A*B
    auto& C = *pC;

    for(const auto& item : Cref) {
        IndexType i = item.first.first;
        if( C.GetRowNumbering().IsLocal(i)) {
            IndexType j = item.first.second;
            double ref_value = item.second;
            KRATOS_EXPECT_EQ(ref_value, C.GetLocalDataByGlobalId(i, j));
        }
    }

    //Completeness check: the product must not carry spurious entries beyond the reference pattern
    // (the loop above only checks that reference entries are present and correct)
    const IndexType local_nnz = C.GetDiagonalBlock().nnz() + C.GetOffDiagonalBlock().nnz();
    KRATOS_EXPECT_EQ(r_comm.SumAll(local_nnz), Cref.size());

    //independent global guard: ||C||_F must match the reference
    const double ref_norm = std::sqrt(11.0*11.0 + 12.0*12.0 + 6.0*6.0 + 9.0*9.0 + 35.0*35.0 + 42.0*42.0);
    KRATOS_EXPECT_NEAR(C.NormFrobenius(), ref_norm, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixDiagonalValues, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto reference_A_map = DistributedSparseContainersTestUtilities::GetReferenceMatrixAsMap(dofs_bounds);

    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1]-dofs_bounds[0], r_comm);
    IndexPartition<IndexType>(connectivities.size()).for_each([&](IndexType i) {
        A_graph.AddEntries(connectivities[i]);
    });
    A_graph.Finalize();

    //FEM assembly
    DistributedCsrMatrix<double,IndexType> A(A_graph);
    A.BeginAssemble();
    for(const auto& c : connectivities) {
        Matrix data = ScalarMatrix(c.size(), c.size(), 1.0);
        A.Assemble(data,c);
    }
    A.FinalizeAssemble();

    KRATOS_CHECK_NEAR(A.MaxDiagonal(), 6.0, 1.0e-12);
    KRATOS_CHECK_NEAR(A.MinDiagonal(), 1.0, 1.0e-12);
    KRATOS_CHECK_NEAR(A.NormDiagonal(), 22.135943621179, 1.0e-12);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixSpMVAlphaBeta, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    const double alpha = 2.0;
    const double beta = 3.0;

    DistributedSystemVector<> x(A.GetRowNumbering());
    DistributedSystemVector<> y(A.GetRowNumbering());
    for(IndexType i = 0; i < x.LocalSize(); ++i) {
        IndexType global_i = x.GetNumbering().GlobalId(i);
        x[i] = 1.0 + 0.01 * static_cast<double>(global_i);
        y[i] = 0.25 - 0.02 * static_cast<double>(global_i);
    }
    A.SpMV(alpha, x, beta, y);

    SystemVector<> x_serial(40);
    SystemVector<> y_serial(40);
    for(IndexType i = 0; i < 40; ++i) {
        x_serial(i) = 1.0 + 0.01 * static_cast<double>(i);
        y_serial(i) = 0.25 - 0.02 * static_cast<double>(i);
    }
    A_serial.SpMV(alpha, x_serial, beta, y_serial);

    for(IndexType i = 0; i < y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i], y_serial(global_i), 1e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixTransposeSpMVAlphaBeta, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    const double alpha = 2.0;
    const double beta = 3.0;

    DistributedSystemVector<> x(A.GetRowNumbering());
    DistributedSystemVector<> y(A.GetRowNumbering());
    DistributedSystemVector<> y2(A.GetRowNumbering());
    for(IndexType i = 0; i < x.LocalSize(); ++i) {
        IndexType global_i = x.GetNumbering().GlobalId(i);
        double xv = 1.0 + 0.01 * static_cast<double>(global_i);
        double yv = 0.25 - 0.02 * static_cast<double>(global_i);
        x[i] = xv;
        y[i] = yv;
        y2[i] = yv;
    }

    auto p_exporter = A.TransposeSpMV(alpha, x, beta, y);

    DistributedVectorExporter<IndexType>* p_exporter_raw = p_exporter.get();
    auto p_exporter2 = A.TransposeSpMV(alpha, x, beta, y2, std::move(p_exporter));
    KRATOS_EXPECT_EQ(p_exporter_raw, p_exporter2.get()); //the same exporter was reused and returned back
    KRATOS_EXPECT_EQ(nullptr, p_exporter.get());         //moved out of on the call above

    SystemVector<> x_serial(40);
    SystemVector<> y_serial(40);
    for(IndexType i = 0; i < 40; ++i) {
        x_serial(i) = 1.0 + 0.01 * static_cast<double>(i);
        y_serial(i) = 0.25 - 0.02 * static_cast<double>(i);
    }
    A_serial.TransposeSpMV(alpha, x_serial, beta, y_serial);

    for(IndexType i = 0; i < y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i], y_serial(global_i), 1e-12);
    }
    for(IndexType i = 0; i < y2.LocalSize(); ++i) {
        IndexType global_i = y2.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y2[i], y_serial(global_i), 1e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixToSerialCSR, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    auto p_serial = A.ToSerialCSR(0);
    if(r_comm.Rank() == 0) {
        KRATOS_ERROR_IF(p_serial == nullptr) << "ToSerialCSR did not return a matrix on the target rank" << std::endl;
        KRATOS_EXPECT_EQ(p_serial->size1(), IndexType(40));
        KRATOS_EXPECT_EQ(p_serial->size2(), IndexType(40));

        auto serial_map = p_serial->ToMap();
        auto reference_map = A_serial.ToMap();
        KRATOS_EXPECT_EQ(serial_map.size(), reference_map.size());
        for(const auto& item : reference_map) {
            auto it = serial_map.find(item.first);
            KRATOS_ERROR_IF(it == serial_map.end()) << "entry " << item.first.first << " " << item.first.second << " not found in ToSerialCSR result" << std::endl;
            KRATOS_EXPECT_NEAR(it->second, item.second, 1e-14);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixMetadataAndSetValue, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    KRATOS_EXPECT_EQ(A.local_size1(), dofs_bounds[1] - dofs_bounds[0]);
    KRATOS_EXPECT_EQ(A.size2(), IndexType(40));
    KRATOS_EXPECT_EQ(A.local_nnz(), A.GetDiagonalBlock().nnz());
    KRATOS_EXPECT_EQ(A.GetOffDiagonalLocalIds().size(), A.GetOffDiagonalGlobalIds().size());
    KRATOS_EXPECT_EQ(A.GetOffDiagonalBlock().size2(), A.GetOffDiagonalGlobalIds().size());

    std::set<IndexType> off_diagonal_global_ids;
    for(IndexType local_j = 0; local_j < A.GetOffDiagonalGlobalIds().size(); ++local_j) {
        IndexType global_j = A.GetOffDiaGlobalId(local_j);
        KRATOS_EXPECT_EQ(A.GetOffDiagonalBlockLocalId(global_j), local_j);
        off_diagonal_global_ids.insert(global_j);
    }
    KRATOS_EXPECT_EQ(off_diagonal_global_ids.size(), A.GetOffDiagonalGlobalIds().size());

    A.SetValue(2.5);
    auto A_map = A.ToMap();
    for(const auto& item : A_map) {
        KRATOS_EXPECT_NEAR(item.second, 2.5, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixNormFrobenius, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    KRATOS_EXPECT_NEAR(A.NormFrobenius(), A_serial.NormFrobenius(), 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixApplyHomogeneousDirichlet, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    IndexType N = 40;
    SystemVector<> free_serial(N);
    SystemVector<> rhs_serial(N);
    for(IndexType i = 0; i < N; ++i) {
        free_serial[i] = (i % 5 == 0) ? 0.0 : 1.0;
        rhs_serial[i] = 0.5 + 0.1 * static_cast<double>(i);
    }
    A_serial.ApplyHomogeneousDirichlet(free_serial, 1.0, rhs_serial);

    DistributedSystemVector<> free_dist(A.GetRowNumbering());
    DistributedSystemVector<> rhs_dist(A.GetRowNumbering());
    for(IndexType i = 0; i < free_dist.LocalSize(); ++i) {
        IndexType global_i = free_dist.GetNumbering().GlobalId(i);
        free_dist[i] = free_serial[global_i];
        rhs_dist[i] = rhs_serial[global_i];
    }
    A.ApplyHomogeneousDirichlet(free_dist, 1.0, rhs_dist);

    for(IndexType i = 0; i < rhs_dist.LocalSize(); ++i) {
        IndexType global_i = rhs_dist.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(rhs_dist[i], rhs_serial[global_i], 1e-12);
    }

    auto A_map = A.ToMap();
    auto reference_map = A_serial.ToMap();
    for(const auto& item : reference_map) {
        IndexType i = item.first.first;
        if(A.GetRowNumbering().IsLocal(i)) {
            auto it = A_map.find(item.first);
            KRATOS_ERROR_IF(it == A_map.end()) << "entry " << i << " " << item.first.second << " not found in A after ApplyHomogeneousDirichlet" << std::endl;
            KRATOS_EXPECT_NEAR(it->second, item.second, 1e-12);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixEmptyGraph, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1] - dofs_bounds[0], r_comm);
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);

    KRATOS_EXPECT_EQ(A.local_size1(), dofs_bounds[1] - dofs_bounds[0]);
    KRATOS_EXPECT_EQ(A.local_nnz(), IndexType(0));
    KRATOS_EXPECT_EQ(A.GetOffDiagonalBlock().nnz(), IndexType(0));
    KRATOS_EXPECT_EQ(A.GetOffDiagonalGlobalIds().size(), IndexType(0));
    KRATOS_EXPECT_EQ(A.GetOffDiagonalLocalIds().size(), IndexType(0));
    KRATOS_EXPECT_EQ(A.ToMap().size(), IndexType(0));
    KRATOS_EXPECT_NEAR(A.NormFrobenius(), 0.0, 1e-14);
    KRATOS_EXPECT_NEAR(A.NormDiagonal(), 0.0, 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixCopyConstruction, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1] - dofs_bounds[0], r_comm);
    for(IndexType i = dofs_bounds[0]; i < dofs_bounds[1]; ++i) {
        A_graph.AddEntry(i, i);
        if(i + 1 < dofs_bounds[1]) {
            A_graph.AddEntry(i, i + 1);
            A_graph.AddEntry(i + 1, i);
        }
    }
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();
    for(IndexType i = dofs_bounds[0]; i < dofs_bounds[1]; ++i) {
        A.AssembleEntry(1.0, i, i);
        if(i + 1 < dofs_bounds[1]) {
            A.AssembleEntry(1.0, i, i + 1);
            A.AssembleEntry(1.0, i + 1, i);
        }
    }
    A.FinalizeAssemble();

    DistributedCsrMatrix<double, IndexType> B(A);
    auto A_map = A.ToMap();
    auto B_map = B.ToMap();
    KRATOS_EXPECT_EQ(A_map.size(), B_map.size());
    for(const auto& item : A_map) {
        auto it = B_map.find(item.first);
        KRATOS_ERROR_IF(it == B_map.end()) << "entry " << item.first.first << " " << item.first.second << " not found in copied matrix" << std::endl;
        KRATOS_EXPECT_NEAR(it->second, item.second, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixMoveConstruction, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    const auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    DistributedCsrMatrix<double, IndexType> moved(std::move(A));

    DistributedSystemVector<> x(moved.GetRowNumbering());
    DistributedSystemVector<> y(moved.GetRowNumbering());
    x.SetValue(1.0);
    y.SetValue(0.0);
    moved.SpMV(x, y);

    SystemVector<> x_serial(40);
    SystemVector<> y_serial(40);
    x_serial.SetValue(1.0);
    y_serial.SetValue(0.0);
    A_serial.SpMV(x_serial, y_serial);

    for(IndexType i = 0; i < y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i], y_serial(global_i), 1e-14);
    }

    DistributedCsrMatrix<double, IndexType> moved_assigned;
    moved_assigned = std::move(moved);

    DistributedSystemVector<> x2(moved_assigned.GetRowNumbering());
    DistributedSystemVector<> y2(moved_assigned.GetRowNumbering());
    x2.SetValue(1.0);
    y2.SetValue(0.0);
    moved_assigned.SpMV(x2, y2);

    for(IndexType i = 0; i < y2.LocalSize(); ++i) {
        IndexType global_i = y2.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y2[i], y_serial(global_i), 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixNonlocalAssembleEntry, KratosMPICoreFastSuite)
{
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);

    KRATOS_ERROR_IF(world_size < 2) << "DistributedCSRMatrixNonlocalAssembleEntry expects at least 2 ranks" << std::endl;

    // Find the rank that owns row 0 and use another rank to assemble into it.
    int owner_rank = 0;
    for(int r = 0; r < world_size; ++r) {
        auto bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, r);
        if(bounds[0] == 0 && bounds[1] > 0) {
            owner_rank = r;
            break;
        }
    }
    KRATOS_ERROR_IF(owner_rank == world_size) << "No rank owns the test entry" << std::endl;

    const int assembler_rank = owner_rank == 0 ? 1 : 0;
    const IndexType global_i = 0;
    const IndexType global_j = 0;

    DistributedSparseGraph<IndexType> A_graph(dofs_bounds[1] - dofs_bounds[0], r_comm);
    A_graph.AddEntry(global_i, global_j);
    A_graph.Finalize();

    DistributedCsrMatrix<double, IndexType> A(A_graph);
    A.BeginAssemble();

    if(my_rank == assembler_rank) {
        A.AssembleEntry(5.0, global_i, global_j); // cached as a nonlocal contribution
    }
    A.FinalizeAssemble();

    if(my_rank == owner_rank) {
        KRATOS_EXPECT_NEAR(A.GetLocalDataByGlobalId(global_i, global_j), 5.0, 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixCopySpMVUsesImporter, KratosMPICoreFastSuite)
{
    //SpMV of a DistributedCsrMatrix goes through its DistributedVectorImporter.
    //The importer copy constructor must carry over the whole communication plan
    //(imported size + per-color send lists), otherwise a copied matrix computes a
    //wrong off-diagonal contribution in SpMV.
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    //Copy ctor triggers the copy of the importer
    DistributedCsrMatrix<double, IndexType> B(A);

    DistributedSystemVector<> x(B.GetRowNumbering());
    DistributedSystemVector<> y(B.GetRowNumbering());
    x.SetValue(1.0);
    y.SetValue(0.0);
    B.SpMV(x, y);

    auto all_connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(std::vector<IndexType>{0,31});
    auto A_serial = AssembleSerialMatrix(40, all_connectivities);

    SystemVector<> x_serial(40);
    SystemVector<> y_serial(40);
    x_serial.SetValue(1.0);
    y_serial.SetValue(0.0);
    A_serial.SpMV(x_serial, y_serial);

    for(IndexType i = 0; i < y.LocalSize(); ++i) {
        IndexType global_i = y.GetNumbering().GlobalId(i);
        KRATOS_EXPECT_NEAR(y[i], y_serial(global_i), 1e-14);
    }
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixClear, KratosMPICoreFastSuite)
{
    //Clear() emulates CsrMatrix::Clear(): it releases the data of both blocks and
    //zeroes their sizes, and it also drops all distributed-only state (nonlocal
    //cached data and communication plans).
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();
    int world_size = r_comm.Size();
    int my_rank = r_comm.Rank();

    auto dofs_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(40, world_size, my_rank);
    auto el_bounds = DistributedSparseContainersTestUtilities::ComputeBounds<IndexType>(31, world_size, my_rank);
    const auto connectivities = DistributedSparseContainersTestUtilities::ElementConnectivities(el_bounds);

    auto A = AssembleDistributedMatrix(r_comm, dofs_bounds, connectivities);

    //Sanity check: the assembled matrix is non-empty (NormFrobenius sums over all ranks)
    KRATOS_EXPECT_GT(A.NormFrobenius(), 0.0);

    A.Clear();

    KRATOS_EXPECT_EQ(A.local_size1(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.size2(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetRowNumbering().Size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetRowNumbering().LocalSize(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetColNumbering().Size(), static_cast<IndexType>(0));

    KRATOS_EXPECT_EQ(A.GetDiagonalBlock().size1(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetOffDiagonalBlock().size1(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetDiagonalBlock().nnz(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetOffDiagonalBlock().nnz(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetDiagonalBlock().size2(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(A.GetOffDiagonalBlock().size2(), static_cast<IndexType>(0));
    KRATOS_EXPECT_NEAR(A.NormFrobenius(), 0.0, 1e-14);
}

KRATOS_TEST_CASE_IN_SUITE(DistributedCSRMatrixEmptyCopyBindsEmptyViews, KratosMPICoreFastSuite)
{
    //Copying a freshly constructed (never numbered) matrix must leave the block views empty
    //rather than binding size-1 row-pointer spans over the null master buffer.
    using IndexType = DistributedSparseContainersTestUtilities::IndexType;
    const auto& r_comm = ParallelEnvironment::GetDefaultDataCommunicator();

    DistributedCsrMatrix<double, IndexType> empty(r_comm);
    DistributedCsrMatrix<double, IndexType> copy(empty);

    KRATOS_EXPECT_EQ(copy.raw_index1_data().size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(copy.raw_index2_data().size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(copy.GetDiagonalBlock().index1_data().size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(copy.GetOffDiagonalBlock().index1_data().size(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(copy.GetDiagonalBlock().size1(), static_cast<IndexType>(0));
    KRATOS_EXPECT_EQ(copy.GetOffDiagonalBlock().size1(), static_cast<IndexType>(0));
    KRATOS_EXPECT_FALSE(copy.GetDiagonalBlock().IsOwnerOfData());
    KRATOS_EXPECT_FALSE(copy.GetOffDiagonalBlock().IsOwnerOfData());
}

} // namespace Kratos::Testing
