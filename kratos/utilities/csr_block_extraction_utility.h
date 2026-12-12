//
//   Project Name : Kratos Multiphysics
//
//   Description : Utility for extracting block submatrices from a CSR matrix.
//
//   Copyright (C) 2010,  on behalf of Kratos Multiphysics members, see
//   KRATOS_CORE / LICENSE.txt
//
#if !defined(KRATOS_CSR_BLOCK_EXTRACTION_UTILITY_H_)
#define KRATOS_CSR_BLOCK_EXTRACTION_UTILITY_H_

// System includes
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

// Project includes
#include "includes/define.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{

/**
 * @class CsrBlockExtractionUtility
 * @brief Utility to extract the blocks (submatrices selected by row and column
 *        index subsets) of a compressed-sparse-row matrix.
 *
 * @details The utility works directly on the raw CSR storage of the input matrix
 *          (index1/index2/value arrays) and never materializes the full matrix in
 *          any temporary format: the extraction is a counting pass over the rows
 *          (to size each block), followed by a fill pass. Both passes are
 *          parallelized with IndexPartition, and each extracted block is returned
 *          as CSR arrays (row pointers, local column indices and values) ready to
 *          be wrapped into a matrix of any type.
 *
 *          Two flavours are offered:
 *          - ExtractBlock(): a single submatrix defined by explicit
 *            global-to-output position maps (with a per column-group exclusion
 *            mask per output row, for non-rectangular selections).
 *          - ExtractBlocksByGroup(): many disjoint blocks of a row/column group
 *            partition (e.g. the K*x* blocks of a saddle-point system) computed
 *            in a single shared pair of passes over the original matrix, which is
 *            the efficient way of obtaining all the blocks of a block
 *            condensation.
 *
 * @note The column indices inside each extracted block are ordered as they are
 *       found in the original matrix (i.e. sorted per row for a sorted CSR
 *       input). The utility does not drop structural zeros: every entry of the
 *       original matrix whose row and column belong to the requested block is
 *       copied.
 */
class CsrBlockExtractionUtility
{
public:
    ///@name Type Definitions
    ///@{

    using SizeType = std::size_t;

    /// Sentinel used in the position maps to mark a global index as absent from the block
    static constexpr SizeType SkipIndex = std::numeric_limits<SizeType>::max();

    /// Maximum number of column groups supported (bounds the exclusion bit masks)
    static constexpr SizeType MaxColumnGroups = 64;

    /// The raw CSR storage of one extracted block
    struct BlockData
    {
        SizeType NumRows = 0;                                        /// Number of rows of the block
        SizeType NumColumns = 0;                                     /// Number of columns of the block
        std::vector<SizeType> RowPtr;                                /// Row pointers, size NumRows+1 (RowPtr[0]==0)
        std::vector<SizeType> ColumnIndices;                         /// Local column indices (size RowPtr[NumRows])
        std::vector<double> Values;                                  /// Values (size RowPtr[NumRows])

        /// Number of extracted nonzeros
        SizeType NonZeros() const { return RowPtr.empty() ? 0 : RowPtr[NumRows]; }
    };

    /// One block requested in a ExtractBlocksByGroup() call: the rows of group
    /// RowGroup crossed with the columns of group ColumnGroup.
    struct BlockRequest
    {
        SizeType RowGroup;
        SizeType ColumnGroup;
    };

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Extracts the submatrix A[rows, cols] selected by position maps.
     *
     * @tparam TMatrix Sparse matrix type with CSR storage (index1/index2/value arrays).
     * @param rA The original matrix.
     * @param NumRows Number of rows of the extracted block.
     * @param NumColumns Number of columns of the extracted block.
     * @param pRowPositions Map of size rA.size1(): global row -> local row, or SkipIndex.
     * @param pColumnPositions Map of size rA.size2(): global column -> local column, or SkipIndex.
     * @param NumColumnGroups Total number of column groups (0 if no exclusions are used).
     * @param pColumnGroups Optional map of size rA.size2(): group id of every global column.
     * @param pRowExclusions Optional map of size NumRows: for every output row, a bit mask of
     *        column groups whose entries must be dropped from that row (bit g set = group g
     *        dropped). Rows that keep every group get mask 0.
     * @return The block as raw CSR storage.
     */
    template <class TMatrix>
    static BlockData ExtractBlock(
        const TMatrix& rA,
        const SizeType NumRows,
        const SizeType NumColumns,
        const SizeType* pRowPositions,
        const SizeType* pColumnPositions,
        const SizeType NumColumnGroups = 0,
        const unsigned char* pColumnGroups = nullptr,
        const std::uint64_t* pRowExclusions = nullptr)
    {
        KRATOS_ERROR_IF(pRowPositions == nullptr || pColumnPositions == nullptr)
            << "CsrBlockExtractionUtility::ExtractBlock requires valid row and column position maps." << std::endl;
        KRATOS_ERROR_IF(NumColumnGroups > 64 || (pRowExclusions != nullptr && pColumnGroups == nullptr))
            << "CsrBlockExtractionUtility::ExtractBlock: invalid column group/exclusion configuration." << std::endl;

        BlockData block;
        block.NumRows = NumRows;
        block.NumColumns = NumColumns;
        block.RowPtr.assign(NumRows + 1, 0);

        using IndexType = typename TMatrix::index_array_type::value_type;
        const IndexType* index1 = rA.index1_data().begin();
        const IndexType* index2 = rA.index2_data().begin();
        const double* values = rA.value_data().begin();

        const SizeType num_matrix_rows = rA.size1();

        // 1st pass: count the nonzeros that fall in the block, row by row
        IndexPartition<SizeType>(num_matrix_rows).for_each([&](SizeType i) {
            const SizeType out_row = pRowPositions[i];
            if (out_row == SkipIndex)
                return;
            const std::uint64_t exclusion = pRowExclusions != nullptr ? pRowExclusions[out_row] : 0ull;
            SizeType count = 0;
            for (IndexType j = index1[i]; j < index1[i + 1]; ++j) {
                const IndexType global_column = index2[j];
                if (pColumnPositions[global_column] == SkipIndex)
                    continue;
                if (exclusion != 0ull && pColumnGroups != nullptr
                    && ((exclusion >> pColumnGroups[global_column]) & 1ull) != 0ull)
                    continue;
                ++count;
            }
            block.RowPtr[out_row + 1] = count;
        });

        // Turn the per-row counts into row pointers and allocate the payload
        std::partial_sum(block.RowPtr.begin(), block.RowPtr.end(), block.RowPtr.begin());
        KRATOS_DEBUG_ERROR_IF(block.RowPtr[0] != 0)
            << "CsrBlockExtractionUtility::ExtractBlock: the row pointer array must start at zero." << std::endl;
        const SizeType nnz = block.RowPtr[NumRows];
        block.ColumnIndices.resize(nnz);
        block.Values.resize(nnz);

        // 2nd pass: fill the block (entries arrive in increasing column order per row)
        IndexPartition<SizeType>(num_matrix_rows).for_each([&](SizeType i) {
            const SizeType out_row = pRowPositions[i];
            if (out_row == SkipIndex)
                return;
            const std::uint64_t exclusion = pRowExclusions != nullptr ? pRowExclusions[out_row] : 0ull;
            SizeType cursor = block.RowPtr[out_row];
            for (IndexType j = index1[i]; j < index1[i + 1]; ++j) {
                const IndexType global_column = static_cast<SizeType>(index2[j]);
                const SizeType out_column = pColumnPositions[global_column];
                if (out_column == SkipIndex)
                    continue;
                if (exclusion != 0ull && pColumnGroups != nullptr
                    && ((exclusion >> pColumnGroups[global_column]) & 1ull) != 0ull)
                    continue;
                KRATOS_DEBUG_ERROR_IF(cursor >= block.RowPtr[out_row + 1])
                    << "CsrBlockExtractionUtility::ExtractBlock: row overflow while filling (the position maps are inconsistent)." << std::endl;
                block.ColumnIndices[cursor] = out_column;
                block.Values[cursor] = values[j];
                ++cursor;
            }
            KRATOS_DEBUG_ERROR_IF(cursor != block.RowPtr[out_row + 1])
                << "CsrBlockExtractionUtility::ExtractBlock: row count mismatch while filling (the position maps are inconsistent)." << std::endl;
        });

        return block;
    }

    /**
     * @brief Extracts several disjoint blocks of a row/column group partition in a
     *        single shared pair of passes over the original matrix.
     *
     * @details Every global row and column is classified into one group (an id below
     *          the corresponding group count; larger ids are ignored) and mapped to a
     *          local position inside its group. Block k is then the submatrix formed
     *          by the rows of its row group and the columns of its column group. This
     *          is the operation needed by block condensations (e.g. the extraction of
     *          the K*x* blocks of a saddle-point system out of the global matrix), and
     *          scanning the original matrix once for all the blocks avoids the
     *          redundant passes a block-by-block extraction would require.
     *
     * @tparam TMatrix Sparse matrix type with CSR storage (index1/index2/value arrays).
     * @param rA The original matrix.
     * @param pRowGroups Map of size rA.size1(): group id of every global row.
     * @param pColumnGroups Map of size rA.size2(): group id of every global column.
     * @param pRowLocalPositions Map of size rA.size1(): local position of every global row in its group.
     * @param pColumnLocalPositions Map of size rA.size2(): local position of every global column in its group.
     * @param rRowGroupSizes Number of rows selected for every row group.
     * @param rColumnGroupSizes Number of columns selected for every column group.
     * @param rRequests The (row group, column group) blocks to extract. At most one block
     *        per (row group, column group) pair; repeated pairs are silently merged into the first one.
     * @return One BlockData per request, in the same order.
     */
    template <class TMatrix>
    static std::vector<BlockData> ExtractBlocksByGroup(
        const TMatrix& rA,
        const unsigned char* pRowGroups,
        const unsigned char* pColumnGroups,
        const SizeType* pRowLocalPositions,
        const SizeType* pColumnLocalPositions,
        const std::vector<SizeType>& rRowGroupSizes,
        const std::vector<SizeType>& rColumnGroupSizes,
        const std::vector<BlockRequest>& rRequests)
    {
        KRATOS_ERROR_IF(pRowGroups == nullptr || pColumnGroups == nullptr
                        || pRowLocalPositions == nullptr || pColumnLocalPositions == nullptr)
            << "CsrBlockExtractionUtility::ExtractBlocksByGroup requires valid group and position maps." << std::endl;

        const SizeType num_row_groups = rRowGroupSizes.size();
        const SizeType num_column_groups = rColumnGroupSizes.size();
        KRATOS_ERROR_IF(num_column_groups > MaxColumnGroups)
            << "CsrBlockExtractionUtility::ExtractBlocksByGroup: more than " << MaxColumnGroups
            << " column groups are not supported." << std::endl;

        std::vector<BlockData> blocks(rRequests.size());
        for (SizeType k = 0; k < rRequests.size(); ++k) {
            KRATOS_ERROR_IF(rRequests[k].RowGroup >= num_row_groups || rRequests[k].ColumnGroup >= num_column_groups)
                << "CsrBlockExtractionUtility::ExtractBlocksByGroup: request " << k
                << " references out-of-range group ids." << std::endl;
            blocks[k].NumRows = rRowGroupSizes[rRequests[k].RowGroup];
            blocks[k].NumColumns = rColumnGroupSizes[rRequests[k].ColumnGroup];
            blocks[k].RowPtr.assign(blocks[k].NumRows + 1, 0);
        }

        // Dispatch table: (row group, column group) -> request index (or -1).
        // The first request of every pair wins, so repeated pairs share one block.
        std::vector<int> dispatch(num_row_groups * num_column_groups, -1);
        for (SizeType k = 0; k < rRequests.size(); ++k) {
            auto& slot = dispatch[rRequests[k].RowGroup * num_column_groups + rRequests[k].ColumnGroup];
            if (slot < 0)
                slot = static_cast<int>(k);
        }

        using IndexType = typename TMatrix::index_array_type::value_type;
        const IndexType* index1 = rA.index1_data().begin();
        const IndexType* index2 = rA.index2_data().begin();
        const double* values = rA.value_data().begin();

        const SizeType num_matrix_rows = rA.size1();

        // 1st pass (parallel over the rows of the original matrix): count
        IndexPartition<SizeType>(num_matrix_rows).for_each([&](SizeType i) {
            const SizeType row_group = pRowGroups[i];
            if (row_group >= num_row_groups)
                return;
            const SizeType out_row = pRowLocalPositions[i];
            if (out_row >= rRowGroupSizes[row_group])
                return;
            const int* row_table = &dispatch[row_group * num_column_groups];
            for (IndexType j = index1[i]; j < index1[i + 1]; ++j) {
                const SizeType column_group = pColumnGroups[static_cast<SizeType>(index2[j])];
                if (column_group >= num_column_groups)
                    continue;
                const int request = row_table[column_group];
                if (request < 0)
                    continue;
                ++blocks[request].RowPtr[out_row + 1];
            }
        });

        // Prefix sums + payload allocation (sequential, negligible cost)
        for (auto& block : blocks) {
            std::partial_sum(block.RowPtr.begin(), block.RowPtr.end(), block.RowPtr.begin());
            const SizeType nnz = block.RowPtr[block.NumRows];
            block.ColumnIndices.resize(nnz);
            block.Values.resize(nnz);
        }

        // 2nd pass (parallel over the rows of the original matrix): fill. A matrix
        // row may feed several blocks at once (one per column group), so each
        // thread keeps cursors on the stack indexed by column group (at most
        // MaxColumnGroups of them; the cost is one cheap init per matrix row).
        IndexPartition<SizeType>(num_matrix_rows).for_each([&](SizeType i) {
            const SizeType row_group = pRowGroups[i];
            if (row_group >= num_row_groups)
                return;
            const SizeType out_row = pRowLocalPositions[i];
            if (out_row >= rRowGroupSizes[row_group])
                return;
            const int* row_table = &dispatch[row_group * num_column_groups];

            SizeType cursors[MaxColumnGroups];
            for (SizeType cg = 0; cg < num_column_groups; ++cg) {
                const int request = row_table[cg];
                cursors[cg] = request >= 0 ? blocks[request].RowPtr[out_row] : 0;
            }

            for (IndexType j = index1[i]; j < index1[i + 1]; ++j) {
                const SizeType global_column = static_cast<SizeType>(index2[j]);
                const SizeType column_group = pColumnGroups[global_column];
                if (column_group >= num_column_groups)
                    continue;
                const int request = row_table[column_group];
                if (request < 0)
                    continue;
                BlockData& block = blocks[request];
                const SizeType cursor = cursors[column_group];
                KRATOS_DEBUG_ERROR_IF(cursor >= block.RowPtr[out_row + 1])
                    << "CsrBlockExtractionUtility::ExtractBlocksByGroup: row overflow while filling (the group maps are inconsistent)." << std::endl;
                block.ColumnIndices[cursor] = pColumnLocalPositions[global_column];
                block.Values[cursor] = values[j];
                cursors[column_group] = cursor + 1;
            }
        });

        return blocks;
    }

    ///@}

private:
    /// Utility class: no instances.
    CsrBlockExtractionUtility() = delete;
};

} // namespace Kratos

#endif // KRATOS_CSR_BLOCK_EXTRACTION_UTILITY_H_
