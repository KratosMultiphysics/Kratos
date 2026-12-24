//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Riccardo Rossi
//

#pragma once

// System includes
#include <iostream>
#include <memory>
#include <vector>
#include <map>
#include <algorithm>
#include <limits>
#include <cmath>
#include <utility>

// External includes
#include <span/span.hpp>

// Project includes
#include "includes/define.h"
#include "containers/csr_matrix.h"
#include "containers/distributed_sparse_graph.h"
#include "containers/distributed_vector_importer.h"
#include "containers/distributed_vector_exporter.h"
#include "includes/key_hash.h"
#include "utilities/atomic_utilities.h"

namespace Kratos
{
///@addtogroup KratosCore
///@{

///@name Kratos Classes
///@{

/**
 * @class DistributedCsrMatrix
 * @ingroup KratosCore
 * @brief Implements a distributed MPI CSR matrix with contiguous master index/value storage and FEM assembly capabilities.
 * @details Allocates unified contiguous master buffers for row pointers, column indices, and values:
 *          - Row pointers (mRowIndices): [ diag_index1 (nlocal_rows+1) | offdiag_index1 (nlocal_rows+1) | nonlocal_index1 (n_nl_rows+1) ]
 *          - Column indices (mColIndices): [ diag_index2 (mDiagNnz) | offdiag_index2 (mOffDiagNnz) | nonlocal_global_cols (mNonLocalNnz) ]
 *          - Values (mValuesVector): [ diag_values (mDiagNnz) | offdiag_values (mOffDiagNnz) | nonlocal_send_values (mNonLocalNnz) ]
 *          DiagonalBlock and OffDiagonalBlock are configured as non-owning CsrMatrix views over their respective slices.
 *          This contiguous layout enables single-offset bulk lookup (FindValueIndex / GetEquationIdCsrIndices) and
 *          branch-free parallel assembly (AssembleWithCsrIndices) across diagonal, off-diagonal, and MPI-cached non-local entries.
 */
template< class TDataType=double, class TIndexType=std::size_t>
class DistributedCsrMatrix final
{
public:
    ///@name Type Definitions
    ///@{
    typedef TDataType DataType;
    typedef TIndexType IndexType;
    using SizeType = IndexType;
    typedef int MpiIndexType;
    typedef CsrMatrix<TDataType,TIndexType> BlockMatrixType;
    typedef typename CsrMatrix<TDataType,TIndexType>::MatrixMapType MatrixMapType;

    /// Pointer definition of DistributedCsrMatrix
    KRATOS_CLASS_POINTER_DEFINITION(DistributedCsrMatrix);

    ///@}
    ///@name Life Cycle
    ///@{

    // Default constructor. To be used for low level operations
    DistributedCsrMatrix() = default;

    DistributedCsrMatrix(const DataCommunicator& rComm)
        : mpComm(&rComm)
    {}

    DistributedCsrMatrix(const DistributedSparseGraph<TIndexType>& rSparseGraph)
        : mpComm(&rSparseGraph.GetComm())
    {
        mpRowNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(rSparseGraph.GetRowNumbering());

        // Compute the columns size
        const TIndexType max_col_index = rSparseGraph.ComputeMaxGlobalColumnIndex();
        const TIndexType tot_col_size = max_col_index + 1;

        // Ensure that diagonal blocks are square for square matrices
        if (tot_col_size == mpRowNumbering->Size()) {
            mpColNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(*mpComm, mpRowNumbering->GetCpuBounds());
        } else {
            mpColNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(*mpComm, tot_col_size, mpComm->Size());
        }

        // 1. Count entries in diagonal and off-diagonal blocks
        const auto& local_graph = rSparseGraph.GetLocalGraph();
        const TIndexType nlocal_rows = local_graph.Size();

        mDiagNnz = 0;
        mOffDiagNnz = 0;
        std::vector<TIndexType> off_diagonal_global_ids;
        for (const auto& entries : local_graph) {
            for (const auto& global_j : entries) {
                if (GetColNumbering().IsLocal(global_j)) {
                    mDiagNnz += 1;
                } else {
                    mOffDiagNnz += 1;
                    off_diagonal_global_ids.push_back(global_j);
                }
            }
        }

        // Flat ordered array of the unique off-diagonal global column IDs; the position in the
        // array is the local column ID (ascending global ID order maps to ascending local IDs)
        std::sort(off_diagonal_global_ids.begin(), off_diagonal_global_ids.end());
        off_diagonal_global_ids.erase(
            std::unique(off_diagonal_global_ids.begin(), off_diagonal_global_ids.end()),
            off_diagonal_global_ids.end());

        mOffDiagonalGlobalIds.resize(off_diagonal_global_ids.size(), false);
        for (TIndexType i = 0; i < off_diagonal_global_ids.size(); ++i) {
            mOffDiagonalGlobalIds[i] = off_diagonal_global_ids[i];
        }

        TIndexType counter = 0;

        // 2. Count non-local cached entries (ordered by owner rank 0..CommSize-1, then ascending GlobalI)
        const auto& nonlocal_graphs = rSparseGraph.GetNonLocalGraphs();
        const std::size_t num_ranks = nonlocal_graphs.size();
        std::vector<RankNonLocalInfo> rank_nl_info(num_ranks);

        TIndexType num_nonlocal_rows = 0;
        mNonLocalNnz = 0;
        for (std::size_t rank = 0; rank < num_ranks; ++rank) {
            rank_nl_info[rank].NonLocalRowBegin = num_nonlocal_rows;
            rank_nl_info[rank].ValueOffset = mNonLocalNnz;
            const auto& r_nl_graph = nonlocal_graphs[rank];
            for (auto row_it = r_nl_graph.begin(); row_it != r_nl_graph.end(); ++row_it) {
                num_nonlocal_rows += 1;
                mNonLocalNnz += (*row_it).size();
            }
            rank_nl_info[rank].NonLocalRowEnd = num_nonlocal_rows;
            rank_nl_info[rank].ValueCount = mNonLocalNnz - rank_nl_info[rank].ValueOffset;
        }

        // 3. Allocate unified contiguous master buffers and bind non-owning block views
        const TIndexType total_row_indices_size = 2 * (nlocal_rows + 1) + (num_nonlocal_rows + 1);
        const TIndexType total_values_size = mDiagNnz + mOffDiagNnz + mNonLocalNnz;
        AllocateMasterBuffers(total_row_indices_size, total_values_size);

        BindViews(
            nlocal_rows,
            GetColNumbering().LocalSize(),
            nlocal_rows,
            mOffDiagonalGlobalIds.size(),
            num_nonlocal_rows);

        // 4. Populate Diagonal Block CSR arrays (in-place within master buffers)
        auto& diag_index1 = GetDiagonalBlock().index1_data();
        auto& diag_index2 = GetDiagonalBlock().index2_data();
        diag_index1[0] = 0;
        if (mDiagNnz == 0) {
            for (TIndexType i = 0; i < nlocal_rows + 1; ++i) {
                diag_index1[i] = 0;
            }
        } else {
            counter = 0;
            for (const auto& entries : local_graph) {
                TIndexType k = 0;
                const TIndexType row_begin = diag_index1[counter];
                for (auto global_j : entries) {
                    if (GetColNumbering().IsLocal(global_j)) {
                        diag_index2[row_begin + k] = GetColNumbering().LocalId(global_j);
                        k++;
                    }
                }
                const TIndexType row_end = row_begin + k;
                diag_index1[counter + 1] = row_end;
                if (row_end > row_begin) {
                    std::sort(diag_index2.begin() + row_begin, diag_index2.begin() + row_end);
                }
                counter++;
            }
        }
#ifdef KRATOS_DEBUG
        GetDiagonalBlock().CheckColSize();
#endif

        // 5. Populate Off-Diagonal Block CSR arrays (in-place within master buffers)
        auto& offdiag_index1 = GetOffDiagonalBlock().index1_data();
        auto& offdiag_index2 = GetOffDiagonalBlock().index2_data();
        offdiag_index1[0] = 0;
        if (mOffDiagNnz == 0) {
            for (TIndexType i = 0; i < nlocal_rows + 1; ++i) {
                offdiag_index1[i] = 0;
            }
        } else {
            counter = 0;
            for (const auto& entries : local_graph) {
                TIndexType k = 0;
                const TIndexType row_begin = offdiag_index1[counter];
                for (auto global_j : entries) {
                    if (!GetColNumbering().IsLocal(global_j)) {
                        offdiag_index2[row_begin + k] = GetOffDiagonalBlockLocalId(global_j);
                        k++;
                    }
                }
                const TIndexType row_end = row_begin + k;
                offdiag_index1[counter + 1] = row_end;
                if (row_end > row_begin) {
                    std::sort(offdiag_index2.begin() + row_begin, offdiag_index2.begin() + row_end);
                }
                counter++;
            }
        }
#ifdef KRATOS_DEBUG
        GetOffDiagonalBlock().CheckColSize();
#endif

        // 6. Populate Non-Local Cached CSR arrays (in-place within master buffers)
        mNonLocalRowGlobalIds.resize(num_nonlocal_rows);
        mNonLocalRowIndices[0] = 0;
        TIndexType nl_row_idx = 0;
        for (std::size_t rank = 0; rank < num_ranks; ++rank) {
            const auto& r_nl_graph = nonlocal_graphs[rank];
            for (auto row_it = r_nl_graph.begin(); row_it != r_nl_graph.end(); ++row_it) {
                const TIndexType remote_local_I = row_it.GetRowIndex();
                const TIndexType remote_global_I = GetRowNumbering().RemoteGlobalId(remote_local_I, rank);
                mNonLocalRowGlobalIds[nl_row_idx] = remote_global_I;

                const TIndexType row_begin = mNonLocalRowIndices[nl_row_idx];
                TIndexType k = 0;
                for (auto global_j : *row_it) {
                    mNonLocalColIndices[row_begin + k] = global_j;
                    k++;
                }
                const TIndexType row_end = row_begin + k;
                mNonLocalRowIndices[nl_row_idx + 1] = row_end;
                if (row_end > row_begin) {
                    std::sort(mNonLocalColIndices.begin() + row_begin, mNonLocalColIndices.begin() + row_end);
                }
                nl_row_idx++;
            }
        }

        // 7. Set up MPI assembly schedule over the contiguous non-local send slices
        PrepareNonLocalCommunications(rSparseGraph, rank_nl_info);

        // 8. Mount importer for SpMV calculations
        auto pimporter = Kratos::make_unique<DistributedVectorImporter<TDataType,TIndexType>>(
            GetComm(), mOffDiagonalGlobalIds, GetColNumbering());
        mpVectorImporter.swap(pimporter);

        ValidateContiguousLayout();
    }

    /**
     * @brief Constructs the matrix from already-assembled diagonal and off-diagonal CSR blocks.
     * @details The two blocks are copied into the unified contiguous master storage, so the
     *          invariant that the diagonal/off-diagonal blocks are non-owning views over the
     *          master buffers holds from construction. The non-local assembly cache and the
     *          communication schedule are empty (such a matrix cannot be used for assembly);
     *          the vector importer is mounted from the off-diagonal column ids.
     */
    DistributedCsrMatrix(
        const DataCommunicator& rComm,
        const DistributedNumbering<TIndexType>& rRowNumbering,
        const DistributedNumbering<TIndexType>& rColNumbering,
        const CsrMatrix<TDataType,TIndexType>& rDiagonalBlock,
        const CsrMatrix<TDataType,TIndexType>& rOffDiagonalBlock,
        const std::map<TIndexType,TIndexType>& rOffDiagonalLocalIds)
        : mpComm(&rComm)
    {
        mpRowNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(rRowNumbering);
        mpColNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(rColNumbering);

        const TIndexType nlocal_rows = rDiagonalBlock.size1();
        KRATOS_ERROR_IF(nlocal_rows != rOffDiagonalBlock.size1())
            << "DistributedCsrMatrix: the diagonal and off-diagonal blocks must have the same number "
            << "of rows (" << nlocal_rows << " vs " << rOffDiagonalBlock.size1() << ")" << std::endl;

        // Off-diagonal column mappings: local column id -> off-diagonal global column id
        mOffDiagonalGlobalIds.resize(rOffDiagonalLocalIds.size(), false);
        for (const auto& item : rOffDiagonalLocalIds) {
            KRATOS_ERROR_IF(item.second >= rOffDiagonalLocalIds.size())
                << "DistributedCsrMatrix: off-diagonal local column id " << item.second
                << " is out of range [0, " << rOffDiagonalLocalIds.size() << ")" << std::endl;
            mOffDiagonalGlobalIds[item.second] = item.first;
        }
        // GetOffDiagonalBlockLocalId() and FindValueIndex() binary-search mOffDiagonalGlobalIds,
        // so the global ids must be ascending in local-id order.
        KRATOS_DEBUG_ERROR_IF(!std::is_sorted(mOffDiagonalGlobalIds.begin(), mOffDiagonalGlobalIds.end()))
            << "DistributedCsrMatrix: the off-diagonal global column ids must be sorted in ascending "
            << "order (the local ids must be monotonic in global-id order)." << std::endl;
        KRATOS_ERROR_IF(rOffDiagonalBlock.size2() != static_cast<TIndexType>(rOffDiagonalLocalIds.size()))
            << "DistributedCsrMatrix: the off-diagonal block column count (" << rOffDiagonalBlock.size2()
            << ") does not match the number of off-diagonal column ids (" << rOffDiagonalLocalIds.size() << ")" << std::endl;

        mDiagNnz = rDiagonalBlock.nnz();
        mOffDiagNnz = rOffDiagonalBlock.nnz();
        mNonLocalNnz = 0;
        mNonLocalRowGlobalIds.clear();

        // Allocate the unified contiguous master buffers and bind the non-owning block views
        const TIndexType total_row_indices_size = 2 * (nlocal_rows + 1) + 1;
        const TIndexType total_values_size = mDiagNnz + mOffDiagNnz;
        AllocateMasterBuffers(total_row_indices_size, total_values_size, false);
        BindViews(nlocal_rows, rDiagonalBlock.size2(), nlocal_rows, rOffDiagonalBlock.size2(), 0);
        mNonLocalRowIndices[0] = 0;

        // Copy the diagonal block into the diagonal slice of the master buffers
        const auto& r_diag_src_index1 = rDiagonalBlock.index1_data();
        auto& r_diag_index1 = GetDiagonalBlock().index1_data();
        const std::size_t diag_row_ptr_count = std::min<std::size_t>(
            static_cast<std::size_t>(r_diag_src_index1.size()),
            static_cast<std::size_t>(r_diag_index1.size()));
        for (std::size_t i = 0; i < diag_row_ptr_count; ++i) {
            r_diag_index1[i] = r_diag_src_index1[i];
        }
        for (std::size_t i = diag_row_ptr_count; i < r_diag_index1.size(); ++i) {
            r_diag_index1[i] = 0;
        }
        const auto& r_diag_src_index2 = rDiagonalBlock.index2_data();
        const auto& r_diag_src_values = rDiagonalBlock.value_data();
        auto& r_diag_index2 = GetDiagonalBlock().index2_data();
        auto& r_diag_values = GetDiagonalBlock().value_data();
        for (TIndexType i = 0; i < mDiagNnz; ++i) {
            r_diag_index2[i] = r_diag_src_index2[i];
            r_diag_values[i] = r_diag_src_values[i];
        }

        // Copy the off-diagonal block into the off-diagonal slice of the master buffers
        const auto& r_offdiag_src_index1 = rOffDiagonalBlock.index1_data();
        auto& r_offdiag_index1 = GetOffDiagonalBlock().index1_data();
        const std::size_t offdiag_row_ptr_count = std::min<std::size_t>(
            static_cast<std::size_t>(r_offdiag_src_index1.size()),
            static_cast<std::size_t>(r_offdiag_index1.size()));
        for (std::size_t i = 0; i < offdiag_row_ptr_count; ++i) {
            r_offdiag_index1[i] = r_offdiag_src_index1[i];
        }
        for (std::size_t i = offdiag_row_ptr_count; i < r_offdiag_index1.size(); ++i) {
            r_offdiag_index1[i] = 0;
        }
        const auto& r_offdiag_src_index2 = rOffDiagonalBlock.index2_data();
        const auto& r_offdiag_src_values = rOffDiagonalBlock.value_data();
        auto& r_offdiag_index2 = GetOffDiagonalBlock().index2_data();
        auto& r_offdiag_values = GetOffDiagonalBlock().value_data();
        for (TIndexType i = 0; i < mOffDiagNnz; ++i) {
            r_offdiag_index2[i] = r_offdiag_src_index2[i];
            r_offdiag_values[i] = r_offdiag_src_values[i];
        }

        // Mount importer for SpMV calculations
        auto pimporter = Kratos::make_unique<DistributedVectorImporter<TDataType,TIndexType>>(
            GetComm(), mOffDiagonalGlobalIds, GetColNumbering());
        mpVectorImporter.swap(pimporter);

        ValidateContiguousLayout();
    }

    /// Copy constructor
    explicit DistributedCsrMatrix(const DistributedCsrMatrix& rOtherMatrix)
        : mpComm(rOtherMatrix.mpComm),
          mpRowNumbering(rOtherMatrix.mpRowNumbering
              ? Kratos::make_unique<DistributedNumbering<TIndexType>>(rOtherMatrix.GetRowNumbering())
              : nullptr),
          mpColNumbering(rOtherMatrix.mpColNumbering
              ? Kratos::make_unique<DistributedNumbering<TIndexType>>(rOtherMatrix.GetColNumbering())
              : nullptr),
          mDiagNnz(rOtherMatrix.mDiagNnz),
          mOffDiagNnz(rOtherMatrix.mOffDiagNnz),
          mNonLocalNnz(rOtherMatrix.mNonLocalNnz),
          mNonLocalRowGlobalIds(rOtherMatrix.mNonLocalRowGlobalIds),
          mOffDiagonalGlobalIds(rOtherMatrix.mOffDiagonalGlobalIds),
          mfem_assemble_colors(rOtherMatrix.mfem_assemble_colors),
          mSendValueSlices(rOtherMatrix.mSendValueSlices),
          mRecvValueSlices(rOtherMatrix.mRecvValueSlices),
          mRecvValueIndices(rOtherMatrix.mRecvValueIndices),
          mpVectorImporter(rOtherMatrix.mpVectorImporter
              ? Kratos::make_unique<DistributedVectorImporter<TDataType,TIndexType>>(*rOtherMatrix.mpVectorImporter)
              : nullptr)
    {
        AllocateMasterBuffers(rOtherMatrix.mRowIndices.size(), rOtherMatrix.mValuesVector.size(), false);
        IndexPartition<TIndexType>(mRowIndices.size()).for_each([&](TIndexType i) {
            mRowIndices[i] = rOtherMatrix.mRowIndices[i];
        });
        IndexPartition<TIndexType>(mColIndices.size()).for_each([&](TIndexType i) {
            mColIndices[i] = rOtherMatrix.mColIndices[i];
        });
        IndexPartition<TIndexType>(mValuesVector.size()).for_each([&](TIndexType i) {
            mValuesVector[i] = rOtherMatrix.mValuesVector[i];
        });

        BindViews(
            rOtherMatrix.GetDiagonalBlock().size1(),
            rOtherMatrix.GetDiagonalBlock().size2(),
            rOtherMatrix.GetOffDiagonalBlock().size1(),
            rOtherMatrix.GetOffDiagonalBlock().size2(),
            mNonLocalRowGlobalIds.size());

        ValidateContiguousLayout();
    }

    /// Move constructor
    DistributedCsrMatrix(DistributedCsrMatrix<TDataType,TIndexType>&& rOtherMatrix) noexcept
        : mpComm(rOtherMatrix.mpComm),
          mpRowNumbering(std::move(rOtherMatrix.mpRowNumbering)),
          mpColNumbering(std::move(rOtherMatrix.mpColNumbering)),
          mIsOwnerOfData(rOtherMatrix.mIsOwnerOfData),
          mpRowIndicesData(rOtherMatrix.mpRowIndicesData),
          mpColIndicesData(rOtherMatrix.mpColIndicesData),
          mpValuesVectorData(rOtherMatrix.mpValuesVectorData),
          mRowIndices(rOtherMatrix.mRowIndices),
          mColIndices(rOtherMatrix.mColIndices),
          mValuesVector(rOtherMatrix.mValuesVector),
          mNonLocalRowIndices(rOtherMatrix.mNonLocalRowIndices),
          mNonLocalColIndices(rOtherMatrix.mNonLocalColIndices),
          mNonLocalValues(rOtherMatrix.mNonLocalValues),
          mDiagNnz(rOtherMatrix.mDiagNnz),
          mOffDiagNnz(rOtherMatrix.mOffDiagNnz),
          mNonLocalNnz(rOtherMatrix.mNonLocalNnz),
          mNonLocalRowGlobalIds(std::move(rOtherMatrix.mNonLocalRowGlobalIds)),
          mpDiagonalBlock(std::move(rOtherMatrix.mpDiagonalBlock)),
          mpOffDiagonalBlock(std::move(rOtherMatrix.mpOffDiagonalBlock)),
          mOffDiagonalGlobalIds(std::move(rOtherMatrix.mOffDiagonalGlobalIds)),
          mfem_assemble_colors(std::move(rOtherMatrix.mfem_assemble_colors)),
          mSendValueSlices(std::move(rOtherMatrix.mSendValueSlices)),
          mRecvValueSlices(std::move(rOtherMatrix.mRecvValueSlices)),
          mRecvValueIndices(std::move(rOtherMatrix.mRecvValueIndices)),
          mRecvValueStaging(std::move(rOtherMatrix.mRecvValueStaging)),
          mpVectorImporter(std::move(rOtherMatrix.mpVectorImporter))
    {
        rOtherMatrix.ResetMovedFromState();
    }

    /// Move assignment operator
    DistributedCsrMatrix& operator=(DistributedCsrMatrix&& rOtherMatrix) noexcept
    {
        if (this != &rOtherMatrix) {
            ReleaseMasterBuffers();

            mpComm = rOtherMatrix.mpComm;
            mpRowNumbering = std::move(rOtherMatrix.mpRowNumbering);
            mpColNumbering = std::move(rOtherMatrix.mpColNumbering);
            mIsOwnerOfData = rOtherMatrix.mIsOwnerOfData;
            mpRowIndicesData = rOtherMatrix.mpRowIndicesData;
            mpColIndicesData = rOtherMatrix.mpColIndicesData;
            mpValuesVectorData = rOtherMatrix.mpValuesVectorData;
            mRowIndices = rOtherMatrix.mRowIndices;
            mColIndices = rOtherMatrix.mColIndices;
            mValuesVector = rOtherMatrix.mValuesVector;
            mNonLocalRowIndices = rOtherMatrix.mNonLocalRowIndices;
            mNonLocalColIndices = rOtherMatrix.mNonLocalColIndices;
            mNonLocalValues = rOtherMatrix.mNonLocalValues;
            mDiagNnz = rOtherMatrix.mDiagNnz;
            mOffDiagNnz = rOtherMatrix.mOffDiagNnz;
            mNonLocalNnz = rOtherMatrix.mNonLocalNnz;
            mNonLocalRowGlobalIds = std::move(rOtherMatrix.mNonLocalRowGlobalIds);
            mpDiagonalBlock = std::move(rOtherMatrix.mpDiagonalBlock);
            mpOffDiagonalBlock = std::move(rOtherMatrix.mpOffDiagonalBlock);
            mOffDiagonalGlobalIds = std::move(rOtherMatrix.mOffDiagonalGlobalIds);
            mfem_assemble_colors = std::move(rOtherMatrix.mfem_assemble_colors);
            mSendValueSlices = std::move(rOtherMatrix.mSendValueSlices);
            mRecvValueSlices = std::move(rOtherMatrix.mRecvValueSlices);
            mRecvValueIndices = std::move(rOtherMatrix.mRecvValueIndices);
            mRecvValueStaging = std::move(rOtherMatrix.mRecvValueStaging);
            mpVectorImporter = std::move(rOtherMatrix.mpVectorImporter);

            rOtherMatrix.ResetMovedFromState();
        }
        return *this;
    }

    /// Destructor.
    ~DistributedCsrMatrix()
    {
        ReleaseMasterBuffers();
    }

    /// Copy assignment operator deleted.
    DistributedCsrMatrix& operator=(DistributedCsrMatrix const& rOther) = delete;

    ///@}
    ///@name Operators
    ///@{
    void Clear()
    {
        ReleaseMasterBuffers();

        if (mpComm != nullptr) {
            mpRowNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(GetComm(), static_cast<TIndexType>(0), GetComm().Size());
            mpColNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(GetComm(), static_cast<TIndexType>(0), GetComm().Size());
        } else {
            mpRowNumbering.reset();
            mpColNumbering.reset();
        }

        mDiagNnz = 0;
        mOffDiagNnz = 0;
        mNonLocalNnz = 0;
        mNonLocalRowGlobalIds.clear();
        mOffDiagonalGlobalIds.resize(0, false);

        mfem_assemble_colors.clear();
        mSendValueSlices.clear();
        mRecvValueSlices.clear();
        mRecvValueIndices.clear();
        mRecvValueStaging.clear();

        mpVectorImporter.reset();
    }

    inline const DistributedNumbering<TIndexType>& GetRowNumbering() const
    {
        return *mpRowNumbering;
    }

    inline const DistributedNumbering<TIndexType>& GetColNumbering() const
    {
        return *mpColNumbering;
    }

    void SetValue(const TDataType value)
    {
        GetDiagonalBlock().SetValue(value);
        GetOffDiagonalBlock().SetValue(value);
        // Always reset non-local staging values to zero so stale cached data cannot corrupt FinalizeAssemble
        IndexPartition<TIndexType>(mNonLocalValues.size()).for_each([&](TIndexType i) {
            mNonLocalValues[i] = TDataType();
        });
    }

    TIndexType local_size1() const
    {
        return GetDiagonalBlock().size1();
    }

    TIndexType size1() const
    {
        return GetRowNumbering().Size();
    }

    TIndexType size2() const
    {
        return GetColNumbering().Size();
    }

    inline TIndexType local_nnz() const
    {
        return GetDiagonalBlock().nnz();
    }

    inline TIndexType diag_nnz() const noexcept
    {
        return GetDiagonalBlock().nnz();
    }

    inline TIndexType off_diag_nnz() const noexcept
    {
        return GetOffDiagonalBlock().nnz();
    }

    inline TIndexType non_local_nnz() const noexcept
    {
        return mNonLocalNnz;
    }

    inline TIndexType total_cached_values_size() const noexcept
    {
        return mValuesVector.size();
    }

    /// Contiguous span over the entire master values buffer: [diag | offdiag | nonlocal_send].
    inline Kratos::span<TDataType>& value_data()
    {
        return mValuesVector;
    }

    inline const Kratos::span<TDataType>& value_data() const
    {
        return mValuesVector;
    }

    /// Contiguous span over the master row-pointer buffer: [diag_index1 | offdiag_index1 | nonlocal_index1].
    inline Kratos::span<TIndexType>& raw_index1_data()
    {
        return mRowIndices;
    }

    inline const Kratos::span<TIndexType>& raw_index1_data() const
    {
        return mRowIndices;
    }

    /// Contiguous span over the master column-index buffer: [diag_index2 | offdiag_index2 | nonlocal_col_indices].
    inline Kratos::span<TIndexType>& raw_index2_data()
    {
        return mColIndices;
    }

    inline const Kratos::span<TIndexType>& raw_index2_data() const
    {
        return mColIndices;
    }

    inline Kratos::span<TDataType>& non_local_value_data()
    {
        return mNonLocalValues;
    }

    inline const Kratos::span<TDataType>& non_local_value_data() const
    {
        return mNonLocalValues;
    }

    ///@name Communication graph access (for external/scripted assembly phases)
    ///@{

    /// Partner rank for each communication epoch of the assembly exchange (-1 = idle epoch).
    const std::vector<int>& GetAssembleCommunicationColors() const noexcept
    {
        return mfem_assemble_colors;
    }

    /// Per-rank send slices: row r = [offset, count] into value_data() of the contiguous
    /// block of non-local cached values cached for rows owned by rank r.
    const std::vector<TIndexType>& GetAssembleSendSlices() const noexcept
    {
        return mSendValueSlices;
    }

    /// Per-rank receive slices: row r = [offset, count] into the flat receive
    /// scatter-index array returned by GetAssembleRecvValueIndices().
    const std::vector<TIndexType>& GetAssembleRecvSlices() const noexcept
    {
        return mRecvValueSlices;
    }

    /// Flat array of scatter-add target indices into value_data() for the received
    /// contributions (per-rank slices defined by GetAssembleRecvSlices()).
    /// Counterpart of DistributedVectorExporter::GetRecvLocalIndices(), which expresses
    /// the same scatter-add targets as positions within a vector's local array.
    const std::vector<TIndexType>& GetAssembleRecvValueIndices() const noexcept
    {
        return mRecvValueIndices;
    }

    ///@}

    const DataCommunicator& GetComm() const
    {
        return *mpComm;
    }

    const DataCommunicator* pGetComm() const
    {
        return mpComm;
    }

    inline CsrMatrix<TDataType,TIndexType>& GetDiagonalBlock()
    {
        return *mpDiagonalBlock;
    }

    inline CsrMatrix<TDataType,TIndexType>& GetOffDiagonalBlock()
    {
        return *mpOffDiagonalBlock;
    }

    inline const CsrMatrix<TDataType,TIndexType>& GetDiagonalBlock() const
    {
        return *mpDiagonalBlock;
    }

    inline const CsrMatrix<TDataType,TIndexType>& GetOffDiagonalBlock() const
    {
        return *mpOffDiagonalBlock;
    }

    /// Returns the off-diagonal global -> local column ID mapping, built from the flat ordered
    /// array of off-diagonal global IDs (position = local column ID).
    std::map<TIndexType, TIndexType> GetOffDiagonalLocalIds() const
    {
        std::map<TIndexType, TIndexType> local_ids;
        for (TIndexType local_j = 0; local_j < mOffDiagonalGlobalIds.size(); ++local_j) {
            local_ids[mOffDiagonalGlobalIds[local_j]] = local_j;
        }
        return local_ids;
    }

    const DenseVector<TIndexType>& GetOffDiagonalGlobalIds() const
    {
        return mOffDiagonalGlobalIds;
    }

    TIndexType GetOffDiagonalBlockLocalId(TIndexType GlobalJ) const
    {
        const TIndexType pos = (mOffDiagonalGlobalIds.size() > 0)
            ? FindInSortedRange(
                &mOffDiagonalGlobalIds[0],
                &mOffDiagonalGlobalIds[0] + mOffDiagonalGlobalIds.size(),
                GlobalJ)
            : std::numeric_limits<TIndexType>::max();
        KRATOS_DEBUG_ERROR_IF(pos == std::numeric_limits<TIndexType>::max())
            << "GlobalJ is not in the nonlocal list" << std::endl;
        return pos;
    }

    TIndexType GetOffDiaGlobalId(TIndexType LocalJ) const
    {
        return mOffDiagonalGlobalIds[LocalJ];
    }

    /**
     * @brief Returns the flat offset into value_data() for (GlobalI, GlobalJ).
     * @details Maps entries uniformly across all three contiguous segments:
     *          - [0, mDiagNnz): local row, local column (DiagonalBlock)
     *          - [mDiagNnz, mDiagNnz + mOffDiagNnz): local row, non-local column (OffDiagonalBlock)
     *          - [mDiagNnz + mOffDiagNnz, mDiagNnz + mOffDiagNnz + mNonLocalNnz): non-local row cached for MPI send
     *          Returns std::numeric_limits<TIndexType>::max() if (GlobalI, GlobalJ) is not in the sparsity pattern.
     */
    TIndexType FindValueIndex(const TIndexType GlobalI, const TIndexType GlobalJ) const
    {
        if (GetRowNumbering().IsLocal(GlobalI)) {
            const TIndexType local_i = GetRowNumbering().LocalId(GlobalI);
            if (GetColNumbering().IsLocal(GlobalJ)) {
                const TIndexType local_j = GetColNumbering().LocalId(GlobalJ);
                const TIndexType k = GetDiagonalBlock().FindValueIndex(local_i, local_j);
                return k;
            } else {
                if (mOffDiagonalGlobalIds.size() == 0) {
                    return std::numeric_limits<TIndexType>::max();
                }
                const TIndexType offdiag_local_j = FindInSortedRange(
                    &mOffDiagonalGlobalIds[0],
                    &mOffDiagonalGlobalIds[0] + mOffDiagonalGlobalIds.size(),
                    GlobalJ);
                if (offdiag_local_j == std::numeric_limits<TIndexType>::max()) {
                    return std::numeric_limits<TIndexType>::max();
                }
                const TIndexType k = GetOffDiagonalBlock().FindValueIndex(local_i, offdiag_local_j);
                if (k == std::numeric_limits<TIndexType>::max()) {
                    return std::numeric_limits<TIndexType>::max();
                }
                return mDiagNnz + k;
            }
        } else {
            if (mNonLocalRowGlobalIds.empty()) {
                return std::numeric_limits<TIndexType>::max();
            }
            const TIndexType nl_row = FindInSortedRange(
                mNonLocalRowGlobalIds.data(),
                mNonLocalRowGlobalIds.data() + mNonLocalRowGlobalIds.size(),
                GlobalI);
            if (nl_row == std::numeric_limits<TIndexType>::max()) {
                return std::numeric_limits<TIndexType>::max();
            }
            const TIndexType row_begin = mNonLocalRowIndices[nl_row];
            const TIndexType row_end = mNonLocalRowIndices[nl_row + 1];
            const TIndexType pos_in_row = FindInSortedRange(
                mNonLocalColIndices.data() + row_begin,
                mNonLocalColIndices.data() + row_end,
                GlobalJ);
            if (pos_in_row == std::numeric_limits<TIndexType>::max()) {
                return std::numeric_limits<TIndexType>::max();
            }
            return mDiagNnz + mOffDiagNnz + row_begin + pos_in_row;
        }
    }

    bool Has(const TIndexType GlobalI, const TIndexType GlobalJ) const
    {
        return FindValueIndex(GlobalI, GlobalJ) != std::numeric_limits<TIndexType>::max();
    }

    TDataType& GetLocalDataByGlobalId(TIndexType GlobalI, TIndexType GlobalJ)
    {
        KRATOS_DEBUG_ERROR_IF(!GetRowNumbering().IsLocal(GlobalI))
            << "non local row access for GlobalI,GlobalJ = " << GlobalI << " " << GlobalJ << std::endl;

        const TIndexType local_i = GetRowNumbering().LocalId(GlobalI);
        if (GetColNumbering().IsLocal(GlobalJ)) {
            return GetDiagonalBlock()(local_i, GetColNumbering().LocalId(GlobalJ));
        } else {
            return GetOffDiagonalBlock()(local_i, GetOffDiagonalBlockLocalId(GlobalJ));
        }
    }

    const TDataType& GetLocalDataByGlobalId(TIndexType GlobalI, TIndexType GlobalJ) const
    {
        KRATOS_DEBUG_ERROR_IF(!GetRowNumbering().IsLocal(GlobalI))
            << "non local row access for GlobalI,GlobalJ = " << GlobalI << " " << GlobalJ << std::endl;

        const TIndexType local_i = GetRowNumbering().LocalId(GlobalI);
        if (GetColNumbering().IsLocal(GlobalJ)) {
            return GetDiagonalBlock()(local_i, GetColNumbering().LocalId(GlobalJ));
        } else {
            return GetOffDiagonalBlock()(local_i, GetOffDiagonalBlockLocalId(GlobalJ));
        }
    }

    TDataType& GetNonLocalCachedDataByGlobalId(TIndexType GlobalI, TIndexType GlobalJ)
    {
        KRATOS_DEBUG_ERROR_IF(GetRowNumbering().IsLocal(GlobalI))
            << "local row access for GlobalI,GlobalJ = " << GlobalI << " " << GlobalJ << " expected to be nonlocal" << std::endl;
        const TIndexType idx = FindValueIndex(GlobalI, GlobalJ);
        KRATOS_DEBUG_ERROR_IF(idx == std::numeric_limits<TIndexType>::max())
            << "entry GlobalI,GlobalJ = " << GlobalI << " " << GlobalJ << " not found in NonLocalData" << std::endl;
        return mValuesVector[idx];
    }

    const TDataType& GetNonLocalCachedDataByGlobalId(TIndexType GlobalI, TIndexType GlobalJ) const
    {
        KRATOS_DEBUG_ERROR_IF(GetRowNumbering().IsLocal(GlobalI))
            << "local row access for GlobalI,GlobalJ = " << GlobalI << " " << GlobalJ << " expected to be nonlocal" << std::endl;
        const TIndexType idx = FindValueIndex(GlobalI, GlobalJ);
        KRATOS_DEBUG_ERROR_IF(idx == std::numeric_limits<TIndexType>::max())
            << "entry GlobalI,GlobalJ = " << GlobalI << " " << GlobalJ << " not found in NonLocalData" << std::endl;
        return mValuesVector[idx];
    }

    DenseVector<TIndexType> GetDiagonalIndex2DataInGlobalNumbering() const
    {
        DenseVector<TIndexType> tmp(GetDiagonalBlock().index2_data().size());
        IndexPartition<TIndexType>(tmp.size()).for_each([&](TIndexType i) {
            tmp[i] = GetColNumbering().GlobalId(GetDiagonalBlock().index2_data()[i]);
        });
        return tmp;
    }

    DenseVector<TIndexType> GetOffDiagonalIndex2DataInGlobalNumbering() const
    {
        DenseVector<TIndexType> tmp(GetOffDiagonalBlock().index2_data().size());
        IndexPartition<TIndexType>(tmp.size()).for_each([&](TIndexType i) {
            tmp[i] = GetOffDiaGlobalId(GetOffDiagonalBlock().index2_data()[i]);
        });
        return tmp;
    }

    void ApplyHomogeneousDirichlet(const DistributedSystemVector<TDataType,TIndexType>& rFreeDofsVector,
                                   const TDataType DiagonalValue,
                                   DistributedSystemVector<TDataType,TIndexType>& rRHS)
    {
        KRATOS_TRY
        KRATOS_ERROR_IF(local_size1() != rFreeDofsVector.LocalSize())
            << "ApplyHomogeneousDirichlet: mismatch between row sizes : " << local_size1()
            << " and free_dofs_vector size " << rFreeDofsVector.LocalSize() << std::endl;

        // Diagonal block
        GetDiagonalBlock().ApplyHomogeneousDirichlet(rFreeDofsVector.GetLocalData(), DiagonalValue, rRHS.GetLocalData());

        // Off-diagonal block
        auto off_diag_free = mpVectorImporter->ImportData(rFreeDofsVector);
        if (GetOffDiagonalBlock().nnz() != 0) {
            KRATOS_ERROR_IF(GetOffDiagonalBlock().size1() != rFreeDofsVector.LocalSize())
                << "ApplyHomogeneousDirichlet - OffDiagonalBlock: mismatch between row sizes : " << GetOffDiagonalBlock().size1()
                << " and free_dofs_vector size " << rFreeDofsVector.LocalSize() << std::endl;
            KRATOS_ERROR_IF(GetOffDiagonalBlock().size2() != off_diag_free.size())
                << "ApplyHomogeneousDirichlet - OffDiagonalBlock: mismatch between col sizes : " << GetOffDiagonalBlock().size2()
                << " and free_dofs_vector size " << off_diag_free.size() << std::endl;
            IndexPartition<IndexType>(GetDiagonalBlock().size1()).for_each([&](IndexType i) {
                const IndexType row_begin = GetOffDiagonalBlock().index1_data()[i];
                const IndexType row_end   = GetOffDiagonalBlock().index1_data()[i + 1];
                if (std::abs(rFreeDofsVector.GetLocalData()[i] - 1.0) < 1e-14) {
                    for (IndexType k = row_begin; k < row_end; ++k) {
                        const IndexType col = GetOffDiagonalBlock().index2_data()[k];
                        GetOffDiagonalBlock().value_data()[k] *= off_diag_free[col];
                    }
                } else {
                    for (IndexType k = row_begin; k < row_end; ++k) {
                        GetOffDiagonalBlock().value_data()[k] = TDataType();
                    }
                }
            });
        }

        KRATOS_CATCH("")
    }

    ///@}
    ///@name Operations
    ///@{

    // y += A*x  -- where A is *this
    void SpMV(const DistributedSystemVector<TDataType,TIndexType>& x,
              DistributedSystemVector<TDataType,TIndexType>& y) const
    {
        auto off_diag_x = mpVectorImporter->ImportData(x);
        GetOffDiagonalBlock().SpMV(off_diag_x, y.GetLocalData());
        GetDiagonalBlock().SpMV(x.GetLocalData(), y.GetLocalData());
    }

    // y = beta*y + alpha*A*x
    void SpMV(const TDataType alpha,
              const DistributedSystemVector<TDataType,TIndexType>& x,
              const TDataType beta,
              DistributedSystemVector<TDataType,TIndexType>& y) const
    {
        auto off_diag_x = mpVectorImporter->ImportData(x);
        GetDiagonalBlock().SpMV(alpha, x.GetLocalData(), beta, y.GetLocalData());
        GetOffDiagonalBlock().SpMV(alpha, off_diag_x, 1.0, y.GetLocalData());
    }

    // y += A^t*x  -- where A is *this
    std::unique_ptr<DistributedVectorExporter<TIndexType>> TransposeSpMV(
        const DistributedSystemVector<TDataType,TIndexType>& x,
        DistributedSystemVector<TDataType,TIndexType>& y,
        std::unique_ptr<DistributedVectorExporter<TIndexType>> pTransposeExporter = nullptr) const
    {
        GetDiagonalBlock().TransposeSpMV(x.GetLocalData(), y.GetLocalData());

        DenseVector<TDataType> non_local_transpose_data = ZeroVector(GetOffDiagonalBlock().size2());
        GetOffDiagonalBlock().TransposeSpMV(x.GetLocalData(), non_local_transpose_data);

        if (pTransposeExporter == nullptr) {
            pTransposeExporter = std::make_unique<DistributedVectorExporter<TIndexType>>(
                GetComm(), mOffDiagonalGlobalIds, y.GetNumbering());
        }
        pTransposeExporter->Apply(y, non_local_transpose_data);

        return pTransposeExporter;
    }

    // y = alpha*A^t*x + beta*y  -- where A is *this
    std::unique_ptr<DistributedVectorExporter<TIndexType>> TransposeSpMV(
        TDataType alpha,
        const DistributedSystemVector<TDataType,TIndexType>& x,
        TDataType beta,
        DistributedSystemVector<TDataType,TIndexType>& y,
        std::unique_ptr<DistributedVectorExporter<TIndexType>> pTransposeExporter = nullptr) const
    {
        GetDiagonalBlock().TransposeSpMV(alpha, x.GetLocalData(), beta, y.GetLocalData());

        DenseVector<TDataType> non_local_transpose_data = ZeroVector(GetOffDiagonalBlock().size2());
        GetOffDiagonalBlock().TransposeSpMV(alpha, x.GetLocalData(), beta, non_local_transpose_data);

        if (pTransposeExporter == nullptr) {
            pTransposeExporter = std::make_unique<DistributedVectorExporter<TIndexType>>(
                GetComm(), mOffDiagonalGlobalIds, y.GetNumbering());
        }
        pTransposeExporter->Apply(y, non_local_transpose_data);

        return pTransposeExporter;
    }

    TDataType NormFrobenius() const
    {
        TDataType diag_norm = GetDiagonalBlock().NormFrobenius();
        TDataType off_diag_norm = GetOffDiagonalBlock().NormFrobenius();
        TDataType sum_squared = std::pow(diag_norm, 2) + std::pow(off_diag_norm, 2);
        sum_squared = GetComm().SumAll(sum_squared);
        return std::sqrt(sum_squared);
    }

    void BeginAssemble()
    {
        // Reset contiguous non-local send staging buffer in parallel
        IndexPartition<TIndexType>(mNonLocalValues.size()).for_each([&](TIndexType i) {
            mNonLocalValues[i] = TDataType();
        });
    }

    void FinalizeAssemble()
    {
        auto& rComm = GetComm();

        for (auto color : mfem_assemble_colors) {
            if (color >= 0) {
                const auto ucolor = static_cast<unsigned int>(color);

                const TIndexType send_offset = mSendValueSlices[2 * ucolor];
                const TIndexType send_count = mSendValueSlices[2 * ucolor + 1];
                const TIndexType recv_offset = mRecvValueSlices[2 * ucolor];
                const TIndexType recv_count = mRecvValueSlices[2 * ucolor + 1];

                // Zero-copy send: the contiguous slice of master values (entries cached for rows owned
                // by rank 'color') is communicated directly from its master storage. The scatter-add
                // targets below are rows owned by this rank, hence the communicated segments are disjoint
                mRecvValueStaging.resize(recv_count);

                rComm.SendRecv(
                    mValuesVector.data() + send_offset, static_cast<int>(send_count), color, 0,
                    mRecvValueStaging.data(), static_cast<int>(recv_count), color, 0);

                // All (I, J) entries received within a single color are pairwise distinct, allowing parallel scatter-add
                IndexPartition<TIndexType>(recv_count).for_each([&](TIndexType i) {
                    mValuesVector[mRecvValueIndices[recv_offset + i]] += mRecvValueStaging[i];
                });
            }
        }
    }

    template<class TMatrixType, class TIndexVectorType>
    void Assemble(
        const TMatrixType& rMatrixInput,
        const TIndexVectorType& EquationId)
    {
        KRATOS_DEBUG_ERROR_IF(rMatrixInput.size1() != EquationId.size())
            << "sizes of matrix and equation id do not match in Assemble" << std::endl;
        KRATOS_DEBUG_ERROR_IF(rMatrixInput.size2() != EquationId.size())
            << "sizes of matrix and equation id do not match in Assemble" << std::endl;

        for (unsigned int i = 0; i < EquationId.size(); ++i) {
            const TIndexType global_i = EquationId[i];
            for (unsigned int j = 0; j < EquationId.size(); ++j) {
                const TIndexType global_j = EquationId[j];
                const TIndexType flat_idx = FindValueIndex(global_i, global_j);
                KRATOS_DEBUG_ERROR_IF(flat_idx == std::numeric_limits<TIndexType>::max())
                    << "Entry (" << global_i << ", " << global_j << ") not found in DistributedCsrMatrix::Assemble" << std::endl;
                AtomicAdd(mValuesVector[flat_idx], rMatrixInput(i, j));
            }
        }
    }

    void AssembleEntry(const TDataType Value, const TIndexType GlobalI, const TIndexType GlobalJ)
    {
        const TIndexType flat_idx = FindValueIndex(GlobalI, GlobalJ);
        KRATOS_DEBUG_ERROR_IF(flat_idx == std::numeric_limits<TIndexType>::max())
            << "Entry (" << GlobalI << ", " << GlobalJ << ") not found in DistributedCsrMatrix::AssembleEntry" << std::endl;
        if (flat_idx != std::numeric_limits<TIndexType>::max()) { // skip entries not present in the sparsity pattern
            AtomicAdd(mValuesVector[flat_idx], Value);
        }
    }

    template<class TMatrixType, class TIndexVectorType>
    void Assemble(
        const TMatrixType& rMatrixInput,
        const TIndexVectorType& RowEquationId,
        const TIndexVectorType& ColEquationId)
    {
        KRATOS_DEBUG_ERROR_IF(rMatrixInput.size1() != RowEquationId.size())
            << "sizes of matrix and equation id do not match in Assemble" << std::endl;
        KRATOS_DEBUG_ERROR_IF(rMatrixInput.size2() != ColEquationId.size())
            << "sizes of matrix and equation id do not match in Assemble" << std::endl;

        for (unsigned int i = 0; i < RowEquationId.size(); ++i) {
            const TIndexType global_i = RowEquationId[i];
            for (unsigned int j = 0; j < ColEquationId.size(); ++j) {
                const TIndexType global_j = ColEquationId[j];
                const TIndexType flat_idx = FindValueIndex(global_i, global_j);
                KRATOS_DEBUG_ERROR_IF(flat_idx == std::numeric_limits<TIndexType>::max())
                    << "Entry (" << global_i << ", " << global_j << ") not found in DistributedCsrMatrix::Assemble" << std::endl;
                AtomicAdd(mValuesVector[flat_idx], rMatrixInput(i, j));
            }
        }
    }

    MatrixMapType ToMap() const
    {
        MatrixMapType value_map;
        for (unsigned int i = 0; i < local_size1(); ++i) {
            TIndexType row_begin = GetDiagonalBlock().index1_data()[i];
            TIndexType row_end   = GetDiagonalBlock().index1_data()[i + 1];
            for (TIndexType k = row_begin; k < row_end; ++k) {
                TIndexType j = GetDiagonalBlock().index2_data()[k];
                TDataType v = GetDiagonalBlock().value_data()[k];
                value_map[{GetRowNumbering().GlobalId(i), GetColNumbering().GlobalId(j)}] = v;
            }
        }

        for (unsigned int i = 0; i < local_size1(); ++i) {
            TIndexType row_begin = GetOffDiagonalBlock().index1_data()[i];
            TIndexType row_end   = GetOffDiagonalBlock().index1_data()[i + 1];
            for (TIndexType k = row_begin; k < row_end; ++k) {
                TIndexType j = GetOffDiagonalBlock().index2_data()[k];
                TDataType v = GetOffDiagonalBlock().value_data()[k];
                value_map[{GetRowNumbering().GlobalId(i), mOffDiagonalGlobalIds[j]}] = v;
            }
        }

        return value_map;
    }

    typename CsrMatrix<TDataType,TIndexType>::Pointer ToSerialCSR(MpiIndexType target_rank=0) const
    {
        std::vector<double> tmp_data;
        tmp_data.reserve(GetDiagonalBlock().nnz() * 3 + GetOffDiagonalBlock().nnz() * 3);
        for (unsigned int i = 0; i < GetDiagonalBlock().size1(); ++i) {
            IndexType row_begin = GetDiagonalBlock().index1_data()[i];
            IndexType row_end   = GetDiagonalBlock().index1_data()[i + 1];
            for (IndexType k = row_begin; k < row_end; ++k) {
                const IndexType j = GetDiagonalBlock().index2_data()[k];
                const TDataType v = GetDiagonalBlock().value_data()[k];
                tmp_data.push_back(GetRowNumbering().GlobalId(i));
                tmp_data.push_back(GetColNumbering().GlobalId(j));
                tmp_data.push_back(v);
            }
        }
        for (unsigned int i = 0; i < GetOffDiagonalBlock().size1(); ++i) {
            IndexType row_begin = GetOffDiagonalBlock().index1_data()[i];
            IndexType row_end   = GetOffDiagonalBlock().index1_data()[i + 1];
            for (IndexType k = row_begin; k < row_end; ++k) {
                const IndexType j = GetOffDiagonalBlock().index2_data()[k];
                const TDataType v = GetOffDiagonalBlock().value_data()[k];
                tmp_data.push_back(GetRowNumbering().GlobalId(i));
                tmp_data.push_back(mOffDiagonalGlobalIds[j]);
                tmp_data.push_back(v);
            }
        }

        auto collected_data = GetComm().Gatherv(tmp_data, target_rank);

        const MpiIndexType num_processors = GetComm().Size();
        const MpiIndexType my_rank = GetComm().Rank();

        typename SparseContiguousRowGraph<TIndexType>::UniquePointer p_csr_graph;
        typename CsrMatrix<TDataType,TIndexType>::Pointer p_csr_output;

        if (my_rank == target_rank) {
            p_csr_graph = Kratos::make_unique<SparseContiguousRowGraph<TIndexType>>(GetRowNumbering().Size());

            for (int i_proc = 0; i_proc < num_processors; ++i_proc) {
                const auto& data = collected_data[i_proc];
                for (IndexType i = 0; i < data.size(); i += 3) {
                    IndexType I = static_cast<IndexType>(data[i]);
                    IndexType J = static_cast<IndexType>(data[i + 1]);
                    p_csr_graph->AddEntry(I, J);
                }
            }
            p_csr_graph->Finalize();
        }

        if (my_rank == target_rank) {
            p_csr_output = Kratos::make_shared<CsrMatrix<TDataType,TIndexType>>(*p_csr_graph);
            p_csr_output->BeginAssemble();
            for (int i_proc = 0; i_proc < num_processors; ++i_proc) {
                const auto& data = collected_data[i_proc];
                for (IndexType i = 0; i < data.size(); i += 3) {
                    const IndexType I = static_cast<IndexType>(data[i]);
                    const IndexType J = static_cast<IndexType>(data[i + 1]);
                    const double    v = data[i + 2];
                    p_csr_output->AssembleEntry(v, I, J);
                }
            }
            p_csr_output->FinalizeAssemble();
        }

        return p_csr_output;
    }

    TDataType NormDiagonal() const
    {
        TDataType diagonal_norm_squared = std::pow(GetDiagonalBlock().NormDiagonal(), 2);
        diagonal_norm_squared = GetComm().SumAll(diagonal_norm_squared);
        return std::sqrt(diagonal_norm_squared);
    }

    TDataType MaxDiagonal() const
    {
        TDataType diagonal_max = GetDiagonalBlock().MaxDiagonal();
        diagonal_max = GetComm().MaxAll(diagonal_max);
        return diagonal_max;
    }

    TDataType MinDiagonal() const
    {
        TDataType diagonal_min = GetDiagonalBlock().MinDiagonal();
        diagonal_min = GetComm().MinAll(diagonal_min);
        return diagonal_min;
    }

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const
    {
        std::stringstream buffer;
        buffer << "DistributedCsrMatrix";
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const
    {
        rOStream << "DistributedCsrMatrix" << std::endl;
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const
    {
        rOStream << "--- Diagonal Block: ---" << std::endl;
        rOStream << "size1 : " << GetDiagonalBlock().size1() << std::endl;
        rOStream << "size2 : " << GetDiagonalBlock().size2() << std::endl;
        rOStream << "nnz : " << GetDiagonalBlock().nnz() << std::endl;
        rOStream << "index1_data : " << std::endl;
        for (auto item : GetDiagonalBlock().index1_data())
            rOStream << item << ",";
        rOStream << std::endl;
        rOStream << "index2_data in local numbering: " << std::endl;
        for (auto item : GetDiagonalBlock().index2_data())
            rOStream << item << ",";
        rOStream << std::endl;
        rOStream << "index2_data in global numbering: " << std::endl;
        for (auto item : GetDiagonalIndex2DataInGlobalNumbering())
            rOStream << item << ",";
        rOStream << std::endl;
        rOStream << "value_data  : " << std::endl;
        for (auto item : GetDiagonalBlock().value_data())
            rOStream << item << ",";
        rOStream << std::endl << std::endl;

        rOStream << "--- OffDiagonal Block: ---" << std::endl;
        rOStream << "size1 : " << GetOffDiagonalBlock().size1() << std::endl;
        rOStream << "size2 : " << GetOffDiagonalBlock().size2() << std::endl;
        rOStream << "nnz : " << GetOffDiagonalBlock().nnz() << std::endl;
        rOStream << "index1_data : " << std::endl;
        for (auto item : GetOffDiagonalBlock().index1_data())
            rOStream << item << ",";
        rOStream << std::endl;
        rOStream << "index2_data in local numbering: " << std::endl;
        for (auto item : GetOffDiagonalBlock().index2_data())
            rOStream << item << ",";
        rOStream << std::endl;
        rOStream << "index2_data in global numbering: " << std::endl;
        for (auto item : GetOffDiagonalIndex2DataInGlobalNumbering())
            rOStream << item << ",";
        rOStream << std::endl;
        rOStream << "value_data  : " << std::endl;
        for (auto item : GetOffDiagonalBlock().value_data())
            rOStream << item << ",";
        rOStream << std::endl;
    }

    ///@}

protected:
    ///@name Protected Operators
    ///@{

    /// Per-rank bookkeeping of the non-local cached data built from the sparse graph:
    /// the non-local rows of rank r occupy [NonLocalRowBegin, NonLocalRowEnd) in the master
    /// index arrays, and their cached values start at ValueOffset and number ValueCount.
    struct RankNonLocalInfo {
        TIndexType NonLocalRowBegin;
        TIndexType NonLocalRowEnd;
        TIndexType ValueOffset;
        TIndexType ValueCount;
    };

    ///@}
    ///@name Protected Operations
    ///@{
    void PrepareNonLocalCommunications(
        const DistributedSparseGraph<TIndexType>& rSparseGraph,
        const std::vector<RankNonLocalInfo>& rRankNlInfo)
    {
        auto& rComm = GetComm();
        const auto& nonlocal_graphs = rSparseGraph.GetNonLocalGraphs();
        std::vector<int> send_list;
        for (unsigned int id = 0; id < nonlocal_graphs.size(); ++id) {
            if (!nonlocal_graphs[id].IsEmpty()) {
                send_list.push_back(static_cast<int>(id));
            }
        }

        mfem_assemble_colors = MPIColoringUtilities::ComputeCommunicationScheduling(send_list, rComm);

        const TIndexType nl_base_offset = mDiagNnz + mOffDiagNnz;
        const auto num_ranks = static_cast<unsigned int>(nonlocal_graphs.size());

        // Rank-indexed communication metadata (keys are dense owner ranks, so a contiguous
        // matrix replaces the previous unordered_maps): for each owner rank, the contiguous
        // [offset, count] slice of master values to send, and the [offset, count] slice of the
        // flat receive-index array mRecvValueIndices to scatter the received values into.
        mSendValueSlices.assign(2 * num_ranks, 0);
        mRecvValueSlices.assign(2 * num_ranks, 0);
        mRecvValueIndices.clear();

        for (auto color : mfem_assemble_colors) {
            if (color >= 0) {
                const unsigned int ucolor = static_cast<unsigned int>(color);
                const TIndexType send_offset = nl_base_offset + rRankNlInfo[ucolor].ValueOffset;
                const TIndexType send_count = rRankNlInfo[ucolor].ValueCount;
                mSendValueSlices[2 * ucolor] = send_offset;
                mSendValueSlices[2 * ucolor + 1] = send_count;

                // Build (GlobalI, GlobalJ) pairs in the exact contiguous order of mValuesVector[send_offset .. send_offset + send_count)
                std::vector<TIndexType> send_ij;
                send_ij.reserve(2 * send_count);
                for (TIndexType nl_row = rRankNlInfo[ucolor].NonLocalRowBegin; nl_row < rRankNlInfo[ucolor].NonLocalRowEnd; ++nl_row) {
                    const TIndexType remote_global_I = mNonLocalRowGlobalIds[nl_row];
                    const TIndexType row_begin = mNonLocalRowIndices[nl_row];
                    const TIndexType row_end = mNonLocalRowIndices[nl_row + 1];
                    for (TIndexType k = row_begin; k < row_end; ++k) {
                        send_ij.push_back(remote_global_I);
                        send_ij.push_back(mNonLocalColIndices[k]);
                    }
                }

                const auto recv_ij = rComm.SendRecv(send_ij, color, color);

                // Append this owner rank's receive scatter targets to the flat index array
                const TIndexType recv_offset = static_cast<TIndexType>(mRecvValueIndices.size());
                const TIndexType recv_count = static_cast<TIndexType>(recv_ij.size()) / 2;
                mRecvValueIndices.resize(recv_offset + recv_count);
                mRecvValueSlices[2 * ucolor] = recv_offset;
                mRecvValueSlices[2 * ucolor + 1] = recv_count;

                for (TIndexType k = 0; k < recv_ij.size(); k += 2) {
                    const TIndexType I = recv_ij[k];
                    const TIndexType J = recv_ij[k + 1];
                    const TIndexType target_idx = FindValueIndex(I, J);
                    KRATOS_ERROR_IF(target_idx == std::numeric_limits<TIndexType>::max())
                        << "Received non-local entry (" << I << ", " << J
                        << ") not found in local sparsity pattern. Ensure DistributedSparseGraph::Finalize() was called." << std::endl;
                    mRecvValueIndices[recv_offset + k / 2] = target_idx;
                }
            }
        }
    }

    ///@}

private:
    /// Creates an empty non-owning block view: the blocks are always views over the master buffers
    static typename BlockMatrixType::UniquePointer CreateEmptyBlockView()
    {
        auto p_block = Kratos::make_unique<BlockMatrixType>();
        p_block->SetIsOwnerOfData(false);
        return p_block;
    }

    ///@name Member Variables
    ///@{
    const DataCommunicator* mpComm = nullptr;

    typename DistributedNumbering<TIndexType>::UniquePointer mpRowNumbering;
    typename DistributedNumbering<TIndexType>::UniquePointer mpColNumbering;

    // Master contiguous allocations backing DiagonalBlock, OffDiagonalBlock, and NonLocal send cache
    bool mIsOwnerOfData = true;
    TIndexType* mpRowIndicesData = nullptr;
    TIndexType* mpColIndicesData = nullptr;
    TDataType* mpValuesVectorData = nullptr;

    Kratos::span<TIndexType> mRowIndices;
    Kratos::span<TIndexType> mColIndices;
    Kratos::span<TDataType> mValuesVector;

    // Sub-spans for the non-local assembly send cache
    Kratos::span<TIndexType> mNonLocalRowIndices;
    Kratos::span<TIndexType> mNonLocalColIndices;
    Kratos::span<TDataType> mNonLocalValues;

    TIndexType mDiagNnz = 0;
    TIndexType mOffDiagNnz = 0;
    TIndexType mNonLocalNnz = 0;
    std::vector<TIndexType> mNonLocalRowGlobalIds;

    // Non-owning CsrMatrix views over the diagonal and off-diagonal slices of the master buffers
    typename BlockMatrixType::UniquePointer mpDiagonalBlock = CreateEmptyBlockView();
    typename BlockMatrixType::UniquePointer mpOffDiagonalBlock = CreateEmptyBlockView();

    // Flat ordered array of off-diagonal global column IDs (position = off-diagonal local column ID)
    DenseVector<TIndexType> mOffDiagonalGlobalIds;

    // MPI assembly communication schedule. Keys are dense owner ranks, so the per-rank
    // metadata is stored in contiguous rank-indexed matrices rather than hash maps:
    //   mSendValueSlices[2*r], [2*r+1] = [offset, count] into the master values buffer to send to rank r
    //   mRecvValueSlices[2*r], [2*r+1] = [offset, count] into the flat mRecvValueIndices array for rank r
    //   mRecvValueIndices   = flat concatenation of the per-rank scatter target indices
    //   mRecvValueStaging   = persistent receive buffer reused across communication colors
    std::vector<int> mfem_assemble_colors;
    std::vector<TIndexType> mSendValueSlices;
    std::vector<TIndexType> mRecvValueSlices;
    std::vector<TIndexType> mRecvValueIndices;
    std::vector<TDataType> mRecvValueStaging;

    std::unique_ptr<DistributedVectorImporter<TDataType,TIndexType>> mpVectorImporter;

    ///@}
    ///@name Private Operations
    ///@{

    /// Half-open binary search over the ascending-sorted range [pBegin, pEnd).
    /// Returns the relative offset in [0, pEnd - pBegin) if Target is found,
    /// otherwise std::numeric_limits<TIndexType>::max().
    static inline TIndexType FindInSortedRange(
        const TIndexType* pBegin,
        const TIndexType* pEnd,
        const TIndexType Target) noexcept
    {
        if (pBegin >= pEnd) {
            return std::numeric_limits<TIndexType>::max();
        }
        const TIndexType* pIt = std::lower_bound(pBegin, pEnd, Target);
        if (pIt != pEnd && *pIt == Target) {
            return static_cast<TIndexType>(pIt - pBegin);
        }
        return std::numeric_limits<TIndexType>::max();
    }

    void AllocateMasterBuffers(
        const TIndexType TotalRowIndicesSize,
        const TIndexType TotalValuesSize,
        const bool ZeroValues = true)
    {
        ReleaseMasterBuffers();
        mIsOwnerOfData = true;

        // Row pointers and column indices are fully written by every caller (graph construction,
        // block copy, copy construction or deserialization), so they do not need a zeroing pass.
        if (TotalRowIndicesSize > 0) {
            mpRowIndicesData = new TIndexType[TotalRowIndicesSize];
            mRowIndices = Kratos::span<TIndexType>(mpRowIndicesData, TotalRowIndicesSize);
        }

        if (TotalValuesSize > 0) {
            mpColIndicesData = new TIndexType[TotalValuesSize];
            mpValuesVectorData = new TDataType[TotalValuesSize];
            mColIndices = Kratos::span<TIndexType>(mpColIndicesData, TotalValuesSize);
            mValuesVector = Kratos::span<TDataType>(mpValuesVectorData, TotalValuesSize);
            if (ZeroValues) {
                IndexPartition<TIndexType>(TotalValuesSize).for_each([&](TIndexType i) {
                    mValuesVector[i] = TDataType();
                });
            }
        }
    }

    void BindViews(
        const TIndexType DiagNRows,
        const TIndexType DiagNCols,
        const TIndexType OffDiagNRows,
        const TIndexType OffDiagNCols,
        const TIndexType NonLocalNRows)
    {
        // A matrix without a master row-index buffer (e.g. a copied/loaded never-numbered
        // matrix) has no row pointers at all: bind empty spans instead of spans over nullptr
        const bool has_master_row_buffer = (mpRowIndicesData != nullptr);

        // The blocks are always non-owning views over the master buffers: rebind their slices
        if (has_master_row_buffer) {
            mpDiagonalBlock->AssignIndex1Data(mpRowIndicesData, DiagNRows + 1);
        } else {
            mpDiagonalBlock->AssignIndex1Data(nullptr, 0);
        }
        mpDiagonalBlock->AssignIndex2Data(mDiagNnz > 0 ? mpColIndicesData : nullptr, mDiagNnz);
        mpDiagonalBlock->AssignValueData(mDiagNnz > 0 ? mpValuesVectorData : nullptr, mDiagNnz);
        mpDiagonalBlock->SetRowSize(DiagNRows);
        mpDiagonalBlock->SetColSize(DiagNCols);

        const TIndexType offdiag_row_offset = DiagNRows + 1;
        const TIndexType offdiag_val_offset = mDiagNnz;

        if (has_master_row_buffer) {
            mpOffDiagonalBlock->AssignIndex1Data(mpRowIndicesData + offdiag_row_offset, OffDiagNRows + 1);
        } else {
            mpOffDiagonalBlock->AssignIndex1Data(nullptr, 0);
        }
        mpOffDiagonalBlock->AssignIndex2Data(mOffDiagNnz > 0 ? (mpColIndicesData + offdiag_val_offset) : nullptr, mOffDiagNnz);
        mpOffDiagonalBlock->AssignValueData(mOffDiagNnz > 0 ? (mpValuesVectorData + offdiag_val_offset) : nullptr, mOffDiagNnz);
        mpOffDiagonalBlock->SetRowSize(OffDiagNRows);
        mpOffDiagonalBlock->SetColSize(OffDiagNCols);

        const TIndexType nl_row_offset = offdiag_row_offset + OffDiagNRows + 1;
        const TIndexType nl_val_offset = mDiagNnz + mOffDiagNnz;

        if (has_master_row_buffer) {
            mNonLocalRowIndices = Kratos::span<TIndexType>(mpRowIndicesData + nl_row_offset, NonLocalNRows + 1);
        } else {
            mNonLocalRowIndices = Kratos::span<TIndexType>();
        }
        if (mNonLocalNnz > 0) {
            mNonLocalColIndices = Kratos::span<TIndexType>(mpColIndicesData + nl_val_offset, mNonLocalNnz);
            mNonLocalValues = Kratos::span<TDataType>(mpValuesVectorData + nl_val_offset, mNonLocalNnz);
        } else {
            mNonLocalColIndices = Kratos::span<TIndexType>();
            mNonLocalValues = Kratos::span<TDataType>();
        }
    }

    /// Debug-only O(1) consistency check of the contiguous master-storage invariant:
    /// the diagonal/off-diagonal blocks must be non-owning views aliasing the master
    /// buffers, and the master buffer sizes must match the segment non-zero counts.
    void ValidateContiguousLayout() const
    {
#ifdef KRATOS_DEBUG
        const auto& r_diag = GetDiagonalBlock();
        const auto& r_offdiag = GetOffDiagonalBlock();

        KRATOS_DEBUG_ERROR_IF(r_diag.IsOwnerOfData() || r_offdiag.IsOwnerOfData())
            << "Diagonal/Off-diagonal blocks must be non-owning views over the master buffers in a contiguous layout." << std::endl;

        const std::size_t expected_values = static_cast<std::size_t>(mDiagNnz) + mOffDiagNnz + mNonLocalNnz;
        KRATOS_DEBUG_ERROR_IF(mValuesVector.size() != expected_values)
            << "Master values size (" << mValuesVector.size() << ") != diag+offdiag+nonlocal nnz (" << expected_values << ")." << std::endl;
        KRATOS_DEBUG_ERROR_IF(mColIndices.size() != mValuesVector.size())
            << "Master column-index size (" << mColIndices.size() << ") != master values size (" << mValuesVector.size() << ")." << std::endl;

        // Row-pointer aliasing. A matrix without a master row-index buffer (never-numbered
        // empty matrix) must expose empty row-pointer views on both blocks
        const TIndexType* p_master_rows = mRowIndices.data();
        if (p_master_rows != nullptr) {
            KRATOS_DEBUG_ERROR_IF(r_diag.index1_data().data() != p_master_rows)
                << "Diagonal block row pointers do not alias the master row-index buffer." << std::endl;
            KRATOS_DEBUG_ERROR_IF(r_offdiag.index1_data().data() != p_master_rows + r_diag.size1() + 1)
                << "Off-diagonal block row pointers do not alias the master row-index buffer at offset nrows+1." << std::endl;
        } else {
            KRATOS_DEBUG_ERROR_IF(!r_diag.index1_data().empty() || !r_offdiag.index1_data().empty())
                << "Blocks of a matrix without master row-index buffer must have empty row-pointer views." << std::endl;
        }

        // Value-pointer aliasing (only meaningful for non-empty segments)
        if (mDiagNnz > 0) {
            KRATOS_DEBUG_ERROR_IF(r_diag.value_data().data() != mValuesVector.data())
                << "Diagonal block values do not alias the master values buffer." << std::endl;
        }
        if (mOffDiagNnz > 0) {
            KRATOS_DEBUG_ERROR_IF(r_offdiag.value_data().data() != mValuesVector.data() + mDiagNnz)
                << "Off-diagonal block values do not alias the master values buffer at offset diag_nnz." << std::endl;
        }
#endif
    }

    void ReleaseMasterBuffers() noexcept
    {
        mpDiagonalBlock->Clear();
        mpOffDiagonalBlock->Clear();

        if (mIsOwnerOfData) {
            delete[] mpRowIndicesData;
            delete[] mpColIndicesData;
            delete[] mpValuesVectorData;
        }
        mpRowIndicesData = nullptr;
        mpColIndicesData = nullptr;
        mpValuesVectorData = nullptr;

        mRowIndices = Kratos::span<TIndexType>();
        mColIndices = Kratos::span<TIndexType>();
        mValuesVector = Kratos::span<TDataType>();
        mNonLocalRowIndices = Kratos::span<TIndexType>();
        mNonLocalColIndices = Kratos::span<TIndexType>();
        mNonLocalValues = Kratos::span<TDataType>();
    }

    void ResetMovedFromState()
    {
        mIsOwnerOfData = false;
        mpRowIndicesData = nullptr;
        mpColIndicesData = nullptr;
        mpValuesVectorData = nullptr;
        mRowIndices = Kratos::span<TIndexType>();
        mColIndices = Kratos::span<TIndexType>();
        mValuesVector = Kratos::span<TDataType>();
        mNonLocalRowIndices = Kratos::span<TIndexType>();
        mNonLocalColIndices = Kratos::span<TIndexType>();
        mNonLocalValues = Kratos::span<TDataType>();
        mDiagNnz = 0;
        mOffDiagNnz = 0;
        mNonLocalNnz = 0;
        mpDiagonalBlock = CreateEmptyBlockView();
        mpOffDiagonalBlock = CreateEmptyBlockView();
    }

    ///@}
    ///@name Private Operators
    ///@{
    friend class Serializer;

    void save(Serializer& rSerializer) const
    {
        rSerializer.save("CommunicatorName", ParallelEnvironment::RetrieveRegisteredName(*mpComm));

        // DistributedNumbering and DistributedVectorImporter are not serializable: the
        // numberings are saved as their CPU bounds (an empty vector means no numbering),
        // and the importer is flagged here and reconstructed on load from the communicator,
        // the off-diagonal global ids, and the column numbering.
        rSerializer.save("RowNumberingCpuBounds",
            mpRowNumbering ? mpRowNumbering->GetCpuBounds() : std::vector<TIndexType>());
        rSerializer.save("ColNumberingCpuBounds",
            mpColNumbering ? mpColNumbering->GetCpuBounds() : std::vector<TIndexType>());

        rSerializer.save("DiagNnz", mDiagNnz);
        rSerializer.save("OffDiagNnz", mOffDiagNnz);
        rSerializer.save("NonLocalNnz", mNonLocalNnz);

        rSerializer.save("DiagNRows", GetDiagonalBlock().size1());
        rSerializer.save("DiagNCols", GetDiagonalBlock().size2());
        rSerializer.save("OffDiagNRows", GetOffDiagonalBlock().size1());
        rSerializer.save("OffDiagNCols", GetOffDiagonalBlock().size2());

        // Both size fields are saved adjacently, before the element data: the load side
        // needs both sizes up front to allocate the master buffers before reading elements.
        rSerializer.save("RowIndicesSize", mRowIndices.size());
        rSerializer.save("ValuesSize", mValuesVector.size());
        for (TIndexType i = 0; i < mRowIndices.size(); ++i) {
            rSerializer.save("ri", mRowIndices[i]);
        }
        for (TIndexType i = 0; i < mValuesVector.size(); ++i) {
            rSerializer.save("ci", mColIndices[i]);
            rSerializer.save("v", mValuesVector[i]);
        }

        rSerializer.save("mNonLocalRowGlobalIds", mNonLocalRowGlobalIds);
        rSerializer.save("mOffDiagonalGlobalIds", mOffDiagonalGlobalIds);
        rSerializer.save("mfem_assemble_colors", mfem_assemble_colors);

        // Rank-indexed communication metadata, saved element-wise through repeated tags
        // (the serializer replays saves/loads in order): per rank, the send slice
        // [offset, count] into the master values buffer and the receive slice
        // [offset, count] into the flat mRecvValueIndices array.
        const TIndexType comm_num_ranks = static_cast<TIndexType>(mSendValueSlices.size() / 2);
        rSerializer.save("CommMetadataNumRanks", comm_num_ranks);
        for (TIndexType r = 0; r < comm_num_ranks; ++r) {
            rSerializer.save("send_slice", mSendValueSlices[2 * r]);
            rSerializer.save("send_slice", mSendValueSlices[2 * r + 1]);
            rSerializer.save("recv_slice", mRecvValueSlices[2 * r]);
            rSerializer.save("recv_slice", mRecvValueSlices[2 * r + 1]);
        }
        rSerializer.save("mRecvValueIndices", mRecvValueIndices);
        rSerializer.save("HasVectorImporter", mpVectorImporter != nullptr);
    }

    void load(Serializer& rSerializer)
    {
        std::string comm_name;
        rSerializer.load("CommunicatorName", comm_name);
        mpComm = &ParallelEnvironment::GetDataCommunicator(comm_name);

        // Reconstruct the numberings from the serialized CPU bounds (empty vector = no numbering)
        std::vector<TIndexType> row_numbering_bounds;
        rSerializer.load("RowNumberingCpuBounds", row_numbering_bounds);
        if (!row_numbering_bounds.empty()) {
            mpRowNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(*mpComm, row_numbering_bounds);
        } else {
            mpRowNumbering.reset();
        }
        std::vector<TIndexType> col_numbering_bounds;
        rSerializer.load("ColNumberingCpuBounds", col_numbering_bounds);
        if (!col_numbering_bounds.empty()) {
            mpColNumbering = Kratos::make_unique<DistributedNumbering<TIndexType>>(*mpComm, col_numbering_bounds);
        } else {
            mpColNumbering.reset();
        }

        rSerializer.load("DiagNnz", mDiagNnz);
        rSerializer.load("OffDiagNnz", mOffDiagNnz);
        rSerializer.load("NonLocalNnz", mNonLocalNnz);

        TIndexType diag_nrows = 0, diag_ncols = 0, offdiag_nrows = 0, offdiag_ncols = 0;
        rSerializer.load("DiagNRows", diag_nrows);
        rSerializer.load("DiagNCols", diag_ncols);
        rSerializer.load("OffDiagNRows", offdiag_nrows);
        rSerializer.load("OffDiagNCols", offdiag_ncols);

        TIndexType row_indices_size = 0;
        rSerializer.load("RowIndicesSize", row_indices_size);

        TIndexType values_size = 0;
        rSerializer.load("ValuesSize", values_size);

        // The contiguous master layout is an invariant: always rebuild the master
        // buffers and bind the block views over them.
        AllocateMasterBuffers(row_indices_size, values_size, false);
        for (TIndexType i = 0; i < row_indices_size; ++i) {
            rSerializer.load("ri", mRowIndices[i]);
        }
        for (TIndexType i = 0; i < values_size; ++i) {
            rSerializer.load("ci", mColIndices[i]);
            rSerializer.load("v", mValuesVector[i]);
        }

        rSerializer.load("mNonLocalRowGlobalIds", mNonLocalRowGlobalIds);
        rSerializer.load("mOffDiagonalGlobalIds", mOffDiagonalGlobalIds);
        rSerializer.load("mfem_assemble_colors", mfem_assemble_colors);

        TIndexType comm_num_ranks = 0;
        rSerializer.load("CommMetadataNumRanks", comm_num_ranks);
        mSendValueSlices.assign(2 * static_cast<std::size_t>(comm_num_ranks), 0);
        mRecvValueSlices.assign(2 * static_cast<std::size_t>(comm_num_ranks), 0);
        for (TIndexType r = 0; r < comm_num_ranks; ++r) {
            rSerializer.load("send_slice", mSendValueSlices[2 * r]);
            rSerializer.load("send_slice", mSendValueSlices[2 * r + 1]);
            rSerializer.load("recv_slice", mRecvValueSlices[2 * r]);
            rSerializer.load("recv_slice", mRecvValueSlices[2 * r + 1]);
        }
        rSerializer.load("mRecvValueIndices", mRecvValueIndices);

        // Reconstruct the vector importer (needs the communicator, the column numbering,
        // and the off-diagonal global ids, all loaded above)
        bool has_vector_importer = false;
        rSerializer.load("HasVectorImporter", has_vector_importer);
        if (has_vector_importer) {
            mpVectorImporter = Kratos::make_unique<DistributedVectorImporter<TDataType,TIndexType>>(
                *mpComm, mOffDiagonalGlobalIds, GetColNumbering());
        } else {
            mpVectorImporter.reset();
        }

        BindViews(diag_nrows, diag_ncols, offdiag_nrows, offdiag_ncols, mNonLocalRowGlobalIds.size());
    }

    ///@}

}; // Class DistributedCsrMatrix

///@}
///@name Input and output
///@{

/// input stream function
template< class TDataType>
inline std::istream& operator >> (std::istream& rIStream,
                                  DistributedCsrMatrix<TDataType>& rThis)
{
    return rIStream;
}

/// output stream function
template< class TDataType>
inline std::ostream& operator << (std::ostream& rOStream,
                                  const DistributedCsrMatrix<TDataType>& rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);

    return rOStream;
}
///@}

///@} addtogroup block

}  // namespace Kratos.
