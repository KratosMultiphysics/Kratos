
//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Denis Demidov
//                   Riccardo Rossi
//
//

#if !defined(KRATOS_DISTRIBUTED_CSR_CONVERSION_UTILITIES_H_INCLUDED)
#define  KRATOS_DISTRIBUTED_CSR_CONVERSION_UTILITIES_H_INCLUDED

// System includes

// External includes
#include <amgcl/backend/builtin.hpp>
#include <amgcl/backend/interface.hpp>
#include <amgcl/mpi/distributed_matrix.hpp>
#include <amgcl/adapter/zero_copy.hpp>

// Project includes
#include "containers/distributed_csr_matrix.h"
#include "utilities/amgcl_csr_conversion_utilities.h"
#include "mpi/includes/mpi_data_communicator.h"

namespace Kratos
{

/**
Utilities to convert the distributed_csr matrix to other libraries
 */
class AmgclDistributedCSRConversionUtilities
{

public:

    /**
     This function returns a shared pointer to an Amgcl distributed_matrix
     */
    template< class TDataType, class TIndexType >
    static Kratos::shared_ptr<amgcl::mpi::distributed_matrix<amgcl::backend::builtin<double>>> ConvertToAmgcl(
        const DistributedCsrMatrix<TDataType, TIndexType>& rA,
        DenseVector<TIndexType>& global_index2,
        bool MoveToBackend=true)
    {
        IndexType chunk = rA.local_size1();
        auto loc_a = amgcl::adapter::zero_copy(chunk,
                                               rA.GetDiagonalBlock().index1_data().begin(),
                                               rA.GetDiagonalBlock().index2_data().begin(),
                                               rA.GetDiagonalBlock().value_data().begin()
                                              );
        loc_a->ncols = rA.GetDiagonalBlock().size2(); //important if the matrix is not square

        auto rem_a = amgcl::adapter::zero_copy(chunk,
                                               rA.GetOffDiagonalBlock().index1_data().begin(),
                                               global_index2.data().begin(),
                                               rA.GetOffDiagonalBlock().value_data().begin()
                                              );

        rem_a->ncols = rA.GetOffDiagonalBlock().size2(); //important if the matrix is not square

        auto raw_mpi_comm = MPIDataCommunicator::GetMPICommunicator( rA.GetComm());
        amgcl::mpi::communicator comm(raw_mpi_comm);

        auto pAmgcl = Kratos::make_shared<amgcl::mpi::distributed_matrix<amgcl::backend::builtin<double>>>(comm, loc_a, rem_a);

        if(MoveToBackend)
            pAmgcl->move_to_backend();

        return pAmgcl;
    }

    template< class TDataType, class TIndexType >
    static typename DistributedCsrMatrix<TDataType, TIndexType>::UniquePointer ConvertToCsrMatrix(
        amgcl::mpi::distributed_matrix<amgcl::backend::builtin<double>>& rA, //cannot be made const since i need to modify some data in-place,
        const DataCommunicator& kratos_comm
    )
    {
        if(!rA.local())
            KRATOS_ERROR << "matrix A was moved to backend, so it is impossible to convert it back to CSR matrix" << std::endl;

        MPI_Comm amgcl_raw_comm = rA.comm();
        if(amgcl_raw_comm != MPIDataCommunicator::GetMPICommunicator( kratos_comm) )
            KRATOS_ERROR << "MPI communicator mismatch between the communicator passed to the conversion function and the one used internally by amgcl" << std::endl;

        //create row numbering and col numbering
        DistributedNumbering<IndexType> row_numbering(kratos_comm,rA.local()->nrows);
        DistributedNumbering<IndexType> col_numbering(kratos_comm,rA.local()->ncols);

        //here we fill the global to local mapping
        std::map<TIndexType,TIndexType> offdiag_local_ids;
        const auto& comm_pattern = rA.cpat();
        for(TIndexType i=0; i<rA.remote()->nnz; ++i)   //TODO: i suspect there is a smarter way to do this
        {
            TIndexType id = rA.remote()->col[i];
            TIndexType local_id = comm_pattern.local_index(id);
            offdiag_local_ids[id] = local_id;
            rA.remote()->col[i] = local_id; //note that here we overwrite the amgcl data!
        }

        //convert diagonal block
        auto pdiag = AmgclCSRConversionUtilities::ConvertToCsrMatrix<TDataType,TIndexType>(*(rA.local().get()));

        //convert off diagonal block. Note that we need to change the usage of the index2. We do it in place
        auto poffdiag = AmgclCSRConversionUtilities::ConvertToCsrMatrix<TDataType,TIndexType>(*(rA.remote().get()));
        //the off-diagonal block columns are the local off-diagonal column ids
        poffdiag->SetColSize(offdiag_local_ids.size());

        //the following data are simply not available in Amgcl.
        //warning: THE IMPORTANT IMPLICATION IS THAT THE MATRIX CANNOT BE USED FOR ASSEMBLY WITHOUT PROVIDING MORE INFORMATION
        // mSendCachedIJ
        // mRecvCachedIJ
        // mfem_assemble_colors

        //build the distributed matrix consolidating the two blocks into the contiguous master storage
        return Kratos::make_unique<DistributedCsrMatrix<TDataType, TIndexType>>(
            kratos_comm,
            row_numbering,
            col_numbering,
            *pdiag,
            *poffdiag,
            offdiag_local_ids);
    }

    template< class TDataType, class TIndexType >
    static typename DistributedCsrMatrix<TDataType, TIndexType>::Pointer Transpose(
        const DistributedCsrMatrix<TDataType, TIndexType>& rA
    )
    {
        auto& comm = rA.GetComm();

        bool move_to_backend=false; //important!
        auto offdiag_global_index2 = rA.GetOffDiagonalIndex2DataInGlobalNumbering();
        const auto pAamgcl = ConvertToAmgcl<TDataType,TIndexType>(rA, offdiag_global_index2, move_to_backend);

        const auto pAamgcl_transpose = transpose(*pAamgcl);

        return ConvertToCsrMatrix<TDataType,TIndexType>(*pAamgcl_transpose, comm);
    }
};

}

#endif // KRATOS_DISTRIBUTED_CSR_CONVERSION_UTILITIES_H_INCLUDED
