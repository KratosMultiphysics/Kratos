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
#include <unordered_map>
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

        mOffDiagonalLocalIds.clear();

        // 1. Count entries in diagonal and off-diagonal blocks
        const auto& local_graph = rSparseGraph.GetLocalGraph();
        const TIndexType nlocal_rows = local_graph.Size();

        mDiagNnz = 0;
        mOffDiagNnz = 0;
        for (const auto& entries : local_graph) {
            for (const auto& global_j : entries) {
                if (GetColNumbering().IsLocal(global_j)) {
                    mDiagNnz += 1;
                } else {
                    mOffDiagNnz += 1;
                    mOffDiagonalLocalIds[global_j] = 0;
                }
            }
        }

        // Compute local IDs and sorted global IDs for the off-diagonal block
        TIndexType counter = 0;
        for (auto& item : mOffDiagonalLocalIds) {
            item.second = counter++;
        }

        mOffDiagonalGlobalIds.resize(mOffDiagonalLocalIds.size(), false);
        counter = 0;
        for (const auto& item : mOffDiagonalLocalIds) {
            mOffDiagonalGlobalIds[counter++] = item.first;
        }

        // 2. Count non-local cached entries (ordered by owner rank 0..CommSize-1, then ascending GlobalI)
        const auto& nonlocal_graphs = rSparseGraph.GetNonLocalGraphs();
        const std::size_t num_ranks = nonlocal_graphs.size();
        std::vector<TIndexType> rank_nl_row_begin(num_ranks, 0);
        std::vector<TIndexType> rank_nl_row_end(num_ranks, 0);
        std::vector<TIndexType> rank_nl_val_offset(num_ranks, 0);
        std::vector<TIndexType> rank_nl_val_size(num_ranks, 0);

        TIndexType num_nonlocal_rows = 0;
        mNonLocalNnz = 0;
        for (std::size_t rank = 0; rank < num_ranks; ++rank) {
            rank_nl_row_begin[rank] = num_nonlocal_rows;
            rank_nl_val_offset[rank] = mNonLocalNnz;
            const auto& r_nl_graph = nonlocal_graphs[rank];
            for (auto row_it = r_nl_graph.begin(); row_it != r_nl_graph.end(); ++row_it) {
                num_nonlocal_rows += 1;
                mNonLocalNnz += (*row_it).size();
            }
            rank_nl_row_end[rank] = num_nonlocal_rows;
            rank_nl_val_size[rank] = mNonLocalNnz - rank_nl_val_offset[rank];
        }

        // 3. Allocate unified contiguous master buffers and bind non-owning block views
        const TIndexType total_row_indices_size = 2 * (nlocal_rows + 1) + (num_nonlocal_rows + 1);
        const TIndexType total_values_size = mDiagNnz + mOffDiagNnz + mNonLocalNnz;
        AllocateMasterBuffers(total_row_indices_size, total_values_size);

        BindViews(
            nlocal_rows,
            GetColNumbering().LocalSize(),
            nlocal_rows,
            mOffDiagonalLocalIds.size(),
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
        PrepareNonLocalCommunications(
            rSparseGraph,
            rank_nl_row_begin,
            rank_nl_row_end,
            rank_nl_val_offset,
            rank_nl_val_size);

        // 8. Mount importer for SpMV calculations
        auto pimporter = Kratos::make_unique<DistributedVectorImporter<TDataType,TIndexType>>(
            GetComm(), mOffDiagonalGlobalIds, GetColNumbering());
        mpVectorImporter.swap(pimporter);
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
          mOffDiagonalLocalIds(rOtherMatrix.mOffDiagonalLocalIds),
          mOffDiagonalGlobalIds(rOtherMatrix.mOffDiagonalGlobalIds),
          mfem_assemble_colors(rOtherMatrix.mfem_assemble_colors),
          mSendValueSlices(rOtherMatrix.mSendValueSlices),
          mRecvValueIndices(rOtherMatrix.mRecvValueIndices),
          mpVectorImporter(rOtherMatrix.mpVectorImporter
              ? Kratos::make_unique<DistributedVectorImporter<TDataType,TIndexType>>(*rOtherMatrix.mpVectorImporter)
              : nullptr)
    {
        if (rOtherMatrix.mIsContiguousLayout) {
            AllocateMasterBuffers(rOtherMatrix.mRowIndices.size(), rOtherMatrix.mValuesVector.size());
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
        } else {
            // Fallback for low-level externally populated block matrices
            mpDiagonalBlock = Kratos::make_unique<BlockMatrixType>(rOtherMatrix.GetDiagonalBlock());
            mpOffDiagonalBlock = Kratos::make_unique<BlockMatrixType>(rOtherMatrix.GetOffDiagonalBlock());
        }
    }

    /// Move constructor
    DistributedCsrMatrix(DistributedCsrMatrix<TDataType,TIndexType>&& rOtherMatrix) noexcept
        : mpComm(rOtherMatrix.mpComm),
          mpRowNumbering(std::move(rOtherMatrix.mpRowNumbering)),
          mpColNumbering(std::move(rOtherMatrix.mpColNumbering)),
          mIsOwnerOfData(rOtherMatrix.mIsOwnerOfData),
          mIsContiguousLayout(rOtherMatrix.mIsContiguousLayout),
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
          mOffDiagonalLocalIds(std::move(rOtherMatrix.mOffDiagonalLocalIds)),
          mOffDiagonalGlobalIds(std::move(rOtherMatrix.mOffDiagonalGlobalIds)),
          mfem_assemble_colors(std::move(rOtherMatrix.mfem_assemble_colors)),
          mSendValueSlices(std::move(rOtherMatrix.mSendValueSlices)),
          mRecvValueIndices(std::move(rOtherMatrix.mRecvValueIndices)),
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
            mIsContiguousLayout = rOtherMatrix.mIsContiguousLayout;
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
            mOffDiagonalLocalIds = std::move(rOtherMatrix.mOffDiagonalLocalIds);
            mOffDiagonalGlobalIds = std::move(rOtherMatrix.mOffDiagonalGlobalIds);
            mfem_assemble_colors = std::move(rOtherMatrix.mfem_assemble_colors);
            mSendValueSlices = std::move(rOtherMatrix.mSendValueSlices);
            mRecvValueIndices = std::move(rOtherMatrix.mRecvValueIndices);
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

        if (mpDiagonalBlock != nullptr) mpDiagonalBlock->SetIsOwnerOfData(true);
        if (mpOffDiagonalBlock != nullptr) mpOffDiagonalBlock->SetIsOwnerOfData(true);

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
        mOffDiagonalLocalIds.clear();
        mOffDiagonalGlobalIds.resize(0, false);

        mfem_assemble_colors.clear();
        mSendValueSlices.clear();
        mRecvValueIndices.clear();

        mpVectorImporter.reset();
    }

    /**
     * @brief Consolidates DiagonalBlock and OffDiagonalBlock into unified contiguous master arrays
     *        if the matrix was constructed externally via low-level block manipulation (e.g. SpMM).
     */
    void RebuildContiguousLayout()
    {
        if (mIsContiguousLayout) {
            return;
        }

        const auto& r_diag = GetDiagonalBlock();
        const auto& r_offdiag = GetOffDiagonalBlock();

        const TIndexType n_rows_diag = r_diag.size1();
        const TIndexType n_cols_diag = r_diag.size2();
        const TIndexType n_rows_offdiag = r_offdiag.size1();
        const TIndexType n_cols_offdiag = r_offdiag.size2();
        KRATOS_ERROR_IF(n_rows_diag != n_rows_offdiag)
            << "DiagonalBlock and OffDiagonalBlock row counts differ in RebuildContiguousLayout: "
            << n_rows_diag << " vs " << n_rows_offdiag << std::endl;

        mDiagNnz = r_diag.nnz();
        mOffDiagNnz = r_offdiag.nnz();
        mNonLocalNnz = 0;
        mNonLocalRowGlobalIds.clear();

        const TIndexType total_row_indices_size = 2 * (n_rows_diag + 1) + 1;
        const TIndexType total_values_size = mDiagNnz + mOffDiagNnz;

        TIndexType* p_new_rows = new TIndexType[total_row_indices_size];
        TIndexType* p_new_cols = (total_values_size > 0) ? new TIndexType[total_values_size] : nullptr;
        TDataType* p_new_vals = (total_values_size > 0) ? new TDataType[total_values_size] : nullptr;

        // Copy diagonal row pointers, col indices, and values
        for (TIndexType i = 0; i < r_diag.index1_data().size(); ++i) {
            p_new_rows[i] = r_diag.index1_data()[i];
        }
        if (r_diag.index1_data().empty()) {
            p_new_rows[0] = 0;
        }
        for (TIndexType i = 0; i < r_offdiag.index1_data().size(); ++i) {
            p_new_rows[n_rows_diag + 1 + i] = r_offdiag.index1_data()[i];
        }
        if (r_offdiag.index1_data().empty()) {
            p_new_rows[n_rows_diag + 1] = 0;
        }
        p_new_rows[2 * (n_rows_diag + 1)] = 0;

        for (TIndexType i = 0; i < mDiagNnz; ++i) {
            p_new_cols[i] = r_diag.index2_data()[i];
            p_new_vals[i] = r_diag.value_data()[i];
        }
        for (TIndexType i = 0; i < mOffDiagNnz; ++i) {
            p_new_cols[mDiagNnz + i] = r_offdiag.index2_data()[i];
            p_new_vals[mDiagNnz + i] = r_offdiag.value_data()[i];
        }

        // Release old block-owned buffers and rebind as non-owning views
        ReleaseMasterBuffers();
        mIsOwnerOfData = true;
        mIsContiguousLayout = true;
        mpRowIndicesData = p_new_rows;
        mpColIndicesData = p_new_cols;
        mpValuesVectorData = p_new_vals;
        mRowIndices = Kratos::span<TIndexType>(mpRowIndicesData, total_row_indices_size);
        mColIndices = (total_values_size > 0)
            ? Kratos::span<TIndexType>(mpColIndicesData, total_values_size)
            : Kratos::span<TIndexType>();
        mValuesVector = (total_values_size > 0)
            ? Kratos::span<TDataType>(mpValuesVectorData, total_values_size)
            : Kratos::span<TDataType>();

        BindViews(n_rows_diag, n_cols_diag, n_rows_offdiag, n_cols_offdiag, 0);
    }

    inline bool IsContiguousLayout() const noexcept
    {
        return mIsContiguousLayout;
    }

    inline const DistributedNumbering<TIndexType>& GetRowNumbering() const
    {
        return *mpRowNumbering;
    }

    inline const DistributedNumbering<TIndexType>& GetColNumbering() const
    {
        return *mpColNumbering;
    }

    inline typename DistributedNumbering<TIndexType>::UniquePointer& pGetRowNumbering()
    {
        return mpRowNumbering;
    }

    inline typename DistributedNumbering<TIndexType>::UniquePointer& pGetColNumbering()
    {
        return mpColNumbering;
    }

    inline typename DistributedVectorImporter<TDataType,TIndexType>::UniquePointer& pGetVectorImporter()
    {
        return mpVectorImporter;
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

    const DataCommunicator& GetComm() const
    {
        return *mpComm;
    }

    const DataCommunicator* pGetComm() const
    {
        return mpComm;
    }

    inline typename CsrMatrix<TDataType,TIndexType>::UniquePointer& pGetDiagonalBlock()
    {
        return mpDiagonalBlock;
    }

    inline typename CsrMatrix<TDataType,TIndexType>::UniquePointer& pGetOffDiagonalBlock()
    {
        return mpOffDiagonalBlock;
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

    const std::map<TIndexType, TIndexType>& GetOffDiagonalLocalIds() const
    {
        return mOffDiagonalLocalIds;
    }

    std::map<TIndexType, TIndexType>& GetOffDiagonalLocalIds()
    {
        return mOffDiagonalLocalIds;
    }

    const DenseVector<TIndexType>& GetOffDiagonalGlobalIds() const
    {
        return mOffDiagonalGlobalIds;
    }

    DenseVector<TIndexType>& GetOffDiagonalGlobalIds()
    {
        return mOffDiagonalGlobalIds;
    }

    TIndexType GetOffDiagonalBlockLocalId(TIndexType GlobalJ) const
    {
        if (mOffDiagonalGlobalIds.size() > 0) {
            const TIndexType pos = FindInSortedRange(
                &mOffDiagonalGlobalIds[0],
                &mOffDiagonalGlobalIds[0] + mOffDiagonalGlobalIds.size(),
                GlobalJ);
            if (pos != std::numeric_limits<TIndexType>::max()) {
                return pos;
            }
        }
        auto it = mOffDiagonalLocalIds.find(GlobalJ);
        KRATOS_DEBUG_ERROR_IF(it == mOffDiagonalLocalIds.end()) << "GlobalJ is not in the nonlocal list" << std::endl;
        return it->second;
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
        KRATOS_DEBUG_ERROR_IF(!mIsContiguousLayout)
            << "FindValueIndex requires contiguous master storage. Call RebuildContiguousLayout() first." << std::endl;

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
        if (mIsContiguousLayout) {
            return FindValueIndex(GlobalI, GlobalJ) != std::numeric_limits<TIndexType>::max();
        }
        if (GetRowNumbering().IsLocal(GlobalI)) {
            const TIndexType local_i = GetRowNumbering().LocalId(GlobalI);
            if (GetColNumbering().IsLocal(GlobalJ)) {
                return GetDiagonalBlock().Has(local_i, GetColNumbering().LocalId(GlobalJ));
            }
            const auto it = mOffDiagonalLocalIds.find(GlobalJ);
            if (it == mOffDiagonalLocalIds.end()) return false;
            return GetOffDiagonalBlock().Has(local_i, it->second);
        }
        return false;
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

        std::vector<TDataType> send_data;
        std::vector<TDataType> recv_data;

        for (auto color : mfem_assemble_colors) {
            if (color >= 0) {
                const auto& r_send_slice = mSendValueSlices.at(static_cast<unsigned int>(color));
                const auto& r_recv_indices = mRecvValueIndices.at(static_cast<unsigned int>(color));

                const TIndexType send_offset = r_send_slice.first;
                const TIndexType send_count = r_send_slice.second;

                // Contiguous block copy directly from the master values buffer
                send_data.assign(
                    mValuesVector.begin() + send_offset,
                    mValuesVector.begin() + send_offset + send_count);
                recv_data.resize(r_recv_indices.size());

                rComm.SendRecv(send_data, color, 0, recv_data, color, 0);

                // All (I, J) entries received within a single color are pairwise distinct, allowing parallel scatter-add
                IndexPartition<TIndexType>(recv_data.size()).for_each([&](TIndexType i) {
                    mValuesVector[r_recv_indices[i]] += recv_data[i];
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

        if (mIsContiguousLayout) {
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
        } else {
            for (unsigned int i = 0; i < EquationId.size(); ++i) {
                const TIndexType global_i = EquationId[i];
                for (unsigned int j = 0; j < EquationId.size(); ++j) {
                    TDataType& value = GetLocalDataByGlobalId(global_i, EquationId[j]);
                    AtomicAdd(value, rMatrixInput(i, j));
                }
            }
        }
    }

    void AssembleEntry(const TDataType Value, const TIndexType GlobalI, const TIndexType GlobalJ)
    {
        if (mIsContiguousLayout) {
            const TIndexType flat_idx = FindValueIndex(GlobalI, GlobalJ);
            KRATOS_DEBUG_ERROR_IF(flat_idx == std::numeric_limits<TIndexType>::max())
                << "Entry (" << GlobalI << ", " << GlobalJ << ") not found in DistributedCsrMatrix::AssembleEntry" << std::endl;
            AtomicAdd(mValuesVector[flat_idx], Value);
        } else {
            TDataType& v = GetLocalDataByGlobalId(GlobalI, GlobalJ);
            AtomicAdd(v, Value);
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

        if (mIsContiguousLayout) {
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
        } else {
            for (unsigned int i = 0; i < RowEquationId.size(); ++i) {
                const TIndexType global_i = RowEquationId[i];
                for (unsigned int j = 0; j < ColEquationId.size(); ++j) {
                    TDataType& value = GetLocalDataByGlobalId(global_i, ColEquationId[j]);
                    AtomicAdd(value, rMatrixInput(i, j));
                }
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

    // Half-open binary search over [pBegin, pEnd). Returns relative offset in [0, pEnd - pBegin)
    // if Target is found, otherwise std::numeric_limits<TIndexType>::max().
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

    ///@}
    ///@name Protected Operations
    ///@{
    void PrepareNonLocalCommunications(
        const DistributedSparseGraph<TIndexType>& rSparseGraph,
        const std::vector<TIndexType>& rRankNlRowBegin,
        const std::vector<TIndexType>& rRankNlRowEnd,
        const std::vector<TIndexType>& rRankNlValOffset,
        const std::vector<TIndexType>& rRankNlValSize)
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

        for (auto color : mfem_assemble_colors) {
            if (color >= 0) {
                const unsigned int ucolor = static_cast<unsigned int>(color);
                const TIndexType send_offset = nl_base_offset + rRankNlValOffset[ucolor];
                const TIndexType send_count = rRankNlValSize[ucolor];
                mSendValueSlices[ucolor] = std::make_pair(send_offset, send_count);

                // Build (GlobalI, GlobalJ) pairs in the exact contiguous order of mValuesVector[send_offset .. send_offset + send_count)
                std::vector<TIndexType> send_ij;
                send_ij.reserve(2 * send_count);
                for (TIndexType nl_row = rRankNlRowBegin[ucolor]; nl_row < rRankNlRowEnd[ucolor]; ++nl_row) {
                    const TIndexType remote_global_I = mNonLocalRowGlobalIds[nl_row];
                    const TIndexType row_begin = mNonLocalRowIndices[nl_row];
                    const TIndexType row_end = mNonLocalRowIndices[nl_row + 1];
                    for (TIndexType k = row_begin; k < row_end; ++k) {
                        send_ij.push_back(remote_global_I);
                        send_ij.push_back(mNonLocalColIndices[k]);
                    }
                }

                const auto recv_ij = rComm.SendRecv(send_ij, color, color);

                auto& r_recv_indices = mRecvValueIndices[ucolor];
                r_recv_indices.resize(recv_ij.size() / 2);

                for (TIndexType k = 0; k < recv_ij.size(); k += 2) {
                    const TIndexType I = recv_ij[k];
                    const TIndexType J = recv_ij[k + 1];
                    const TIndexType target_idx = FindValueIndex(I, J);
                    KRATOS_ERROR_IF(target_idx == std::numeric_limits<TIndexType>::max())
                        << "Received non-local entry (" << I << ", " << J
                        << ") not found in local sparsity pattern. Ensure DistributedSparseGraph::Finalize() was called." << std::endl;
                    r_recv_indices[k / 2] = target_idx;
                }
            }
        }
    }

    ///@}

private:
    ///@name Member Variables
    ///@{
    const DataCommunicator* mpComm = nullptr;

    typename DistributedNumbering<TIndexType>::UniquePointer mpRowNumbering;
    typename DistributedNumbering<TIndexType>::UniquePointer mpColNumbering;

    // Master contiguous allocations backing DiagonalBlock, OffDiagonalBlock, and NonLocal send cache
    bool mIsOwnerOfData = true;
    bool mIsContiguousLayout = false;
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
    typename BlockMatrixType::UniquePointer mpDiagonalBlock = Kratos::make_unique<BlockMatrixType>();
    typename BlockMatrixType::UniquePointer mpOffDiagonalBlock = Kratos::make_unique<BlockMatrixType>();

    // Off-diagonal global <-> local column ID mapping
    std::map<TIndexType, TIndexType> mOffDiagonalLocalIds;
    DenseVector<TIndexType> mOffDiagonalGlobalIds;

    // MPI assembly communication schedule (contiguous send slices & flat target indices into mValuesVector)
    std::vector<int> mfem_assemble_colors;
    std::unordered_map<unsigned int, std::pair<TIndexType, TIndexType>> mSendValueSlices;
    std::unordered_map<unsigned int, std::vector<TIndexType>> mRecvValueIndices;

    std::unique_ptr<DistributedVectorImporter<TDataType,TIndexType>> mpVectorImporter;

    ///@}
    ///@name Private Operations
    ///@{

    void AllocateMasterBuffers(const TIndexType TotalRowIndicesSize, const TIndexType TotalValuesSize)
    {
        ReleaseMasterBuffers();
        mIsOwnerOfData = true;
        mIsContiguousLayout = true;

        if (TotalRowIndicesSize > 0) {
            mpRowIndicesData = new TIndexType[TotalRowIndicesSize];
            mRowIndices = Kratos::span<TIndexType>(mpRowIndicesData, TotalRowIndicesSize);
            IndexPartition<TIndexType>(TotalRowIndicesSize).for_each([&](TIndexType i) {
                mRowIndices[i] = 0;
            });
        }

        if (TotalValuesSize > 0) {
            mpColIndicesData = new TIndexType[TotalValuesSize];
            mpValuesVectorData = new TDataType[TotalValuesSize];
            mColIndices = Kratos::span<TIndexType>(mpColIndicesData, TotalValuesSize);
            mValuesVector = Kratos::span<TDataType>(mpValuesVectorData, TotalValuesSize);
            IndexPartition<TIndexType>(TotalValuesSize).for_each([&](TIndexType i) {
                mColIndices[i] = 0;
                mValuesVector[i] = TDataType();
            });
        }
    }

    void BindViews(
        const TIndexType DiagNRows,
        const TIndexType DiagNCols,
        const TIndexType OffDiagNRows,
        const TIndexType OffDiagNCols,
        const TIndexType NonLocalNRows)
    {
        if (mpDiagonalBlock == nullptr) {
            mpDiagonalBlock = Kratos::make_unique<BlockMatrixType>();
        }
        if (mpOffDiagonalBlock == nullptr) {
            mpOffDiagonalBlock = Kratos::make_unique<BlockMatrixType>();
        }

        // Release any previously owned block memory before switching to non-owning view mode
        mpDiagonalBlock->Clear();
        mpDiagonalBlock->SetIsOwnerOfData(false);
        mpDiagonalBlock->AssignIndex1Data(mpRowIndicesData, DiagNRows + 1);
        mpDiagonalBlock->AssignIndex2Data(mDiagNnz > 0 ? mpColIndicesData : nullptr, mDiagNnz);
        mpDiagonalBlock->AssignValueData(mDiagNnz > 0 ? mpValuesVectorData : nullptr, mDiagNnz);
        mpDiagonalBlock->SetRowSize(DiagNRows);
        mpDiagonalBlock->SetColSize(DiagNCols);

        const TIndexType offdiag_row_offset = DiagNRows + 1;
        const TIndexType offdiag_val_offset = mDiagNnz;

        mpOffDiagonalBlock->Clear();
        mpOffDiagonalBlock->SetIsOwnerOfData(false);
        mpOffDiagonalBlock->AssignIndex1Data(mpRowIndicesData + offdiag_row_offset, OffDiagNRows + 1);
        mpOffDiagonalBlock->AssignIndex2Data(mOffDiagNnz > 0 ? (mpColIndicesData + offdiag_val_offset) : nullptr, mOffDiagNnz);
        mpOffDiagonalBlock->AssignValueData(mOffDiagNnz > 0 ? (mpValuesVectorData + offdiag_val_offset) : nullptr, mOffDiagNnz);
        mpOffDiagonalBlock->SetRowSize(OffDiagNRows);
        mpOffDiagonalBlock->SetColSize(OffDiagNCols);

        const TIndexType nl_row_offset = offdiag_row_offset + OffDiagNRows + 1;
        const TIndexType nl_val_offset = mDiagNnz + mOffDiagNnz;

        mNonLocalRowIndices = Kratos::span<TIndexType>(mpRowIndicesData + nl_row_offset, NonLocalNRows + 1);
        if (mNonLocalNnz > 0) {
            mNonLocalColIndices = Kratos::span<TIndexType>(mpColIndicesData + nl_val_offset, mNonLocalNnz);
            mNonLocalValues = Kratos::span<TDataType>(mpValuesVectorData + nl_val_offset, mNonLocalNnz);
        } else {
            mNonLocalColIndices = Kratos::span<TIndexType>();
            mNonLocalValues = Kratos::span<TDataType>();
        }
    }

    void ReleaseMasterBuffers() noexcept
    {
        if (mpDiagonalBlock != nullptr) {
            mpDiagonalBlock->Clear();
        }
        if (mpOffDiagonalBlock != nullptr) {
            mpOffDiagonalBlock->Clear();
        }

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
        mIsContiguousLayout = false;
    }

    void ResetMovedFromState()
    {
        mIsOwnerOfData = false;
        mIsContiguousLayout = false;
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
        mpDiagonalBlock = Kratos::make_unique<BlockMatrixType>();
        mpOffDiagonalBlock = Kratos::make_unique<BlockMatrixType>();
    }

    ///@}
    ///@name Private Operators
    ///@{
    friend class Serializer;

    void save(Serializer& rSerializer) const
    {
        rSerializer.save("CommunicatorName", ParallelEnvironment::RetrieveRegisteredName(*mpComm));
        rSerializer.save("RowNumbering", mpRowNumbering);
        rSerializer.save("ColNumbering", mpColNumbering);
        rSerializer.save("IsContiguousLayout", mIsContiguousLayout);

        rSerializer.save("DiagNnz", mDiagNnz);
        rSerializer.save("OffDiagNnz", mOffDiagNnz);
        rSerializer.save("NonLocalNnz", mNonLocalNnz);

        rSerializer.save("DiagNRows", GetDiagonalBlock().size1());
        rSerializer.save("DiagNCols", GetDiagonalBlock().size2());
        rSerializer.save("OffDiagNRows", GetOffDiagonalBlock().size1());
        rSerializer.save("OffDiagNCols", GetOffDiagonalBlock().size2());

        rSerializer.save("RowIndicesSize", mRowIndices.size());
        for (TIndexType i = 0; i < mRowIndices.size(); ++i) {
            rSerializer.save("ri", mRowIndices[i]);
        }

        rSerializer.save("ValuesSize", mValuesVector.size());
        for (TIndexType i = 0; i < mValuesVector.size(); ++i) {
            rSerializer.save("ci", mColIndices[i]);
            rSerializer.save("v", mValuesVector[i]);
        }

        rSerializer.save("mNonLocalRowGlobalIds", mNonLocalRowGlobalIds);
        rSerializer.save("mOffDiagonalLocalIds", mOffDiagonalLocalIds);
        rSerializer.save("mOffDiagonalGlobalIds", mOffDiagonalGlobalIds);
        rSerializer.save("mfem_assemble_colors", mfem_assemble_colors);
        rSerializer.save("mSendValueSlices", mSendValueSlices);
        rSerializer.save("mRecvValueIndices", mRecvValueIndices);
        rSerializer.save("mpVectorImporter", mpVectorImporter);

        if (!mIsContiguousLayout) {
            rSerializer.save("mpDiagonalBlock", mpDiagonalBlock);
            rSerializer.save("mpOffDiagonalBlock", mpOffDiagonalBlock);
        }
    }

    void load(Serializer& rSerializer)
    {
        std::string comm_name;
        rSerializer.load("CommunicatorName", comm_name);
        mpComm = &ParallelEnvironment::GetDataCommunicator(comm_name);
        rSerializer.load("RowNumbering", mpRowNumbering);
        rSerializer.load("ColNumbering", mpColNumbering);

        bool is_contiguous = false;
        rSerializer.load("IsContiguousLayout", is_contiguous);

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

        if (is_contiguous) {
            AllocateMasterBuffers(row_indices_size, values_size);
            for (TIndexType i = 0; i < row_indices_size; ++i) {
                rSerializer.load("ri", mRowIndices[i]);
            }
            for (TIndexType i = 0; i < values_size; ++i) {
                rSerializer.load("ci", mColIndices[i]);
                rSerializer.load("v", mValuesVector[i]);
            }
        }

        rSerializer.load("mNonLocalRowGlobalIds", mNonLocalRowGlobalIds);
        rSerializer.load("mOffDiagonalLocalIds", mOffDiagonalLocalIds);
        rSerializer.load("mOffDiagonalGlobalIds", mOffDiagonalGlobalIds);
        rSerializer.load("mfem_assemble_colors", mfem_assemble_colors);
        rSerializer.load("mSendValueSlices", mSendValueSlices);
        rSerializer.load("mRecvValueIndices", mRecvValueIndices);
        rSerializer.load("mpVectorImporter", mpVectorImporter);

        if (is_contiguous) {
            BindViews(diag_nrows, diag_ncols, offdiag_nrows, offdiag_ncols, mNonLocalRowGlobalIds.size());
        } else {
            rSerializer.load("mpDiagonalBlock", mpDiagonalBlock);
            rSerializer.load("mpOffDiagonalBlock", mpOffDiagonalBlock);
        }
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
