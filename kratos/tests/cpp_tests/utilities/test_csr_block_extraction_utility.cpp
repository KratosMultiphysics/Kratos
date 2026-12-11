//
//   Project Name : Kratos Multiphysics
//
//   Description : Tests of the CSR block extraction utility.
//
//   Copyright (C) 2010,  on behalf of Kratos Multiphysics members, see
//   KRATOS_CORE / LICENSE.txt
//

// System includes
#include <vector>

// Project includes
#include "testing/testing.h"
#include "spaces/default_spaces.h"
#include "utilities/csr_block_extraction_utility.h"

namespace Kratos {
namespace Testing {

namespace {

using MatrixType = typename TDefaultSparseSpace<double>::MatrixType;
using Utility = CsrBlockExtractionUtility;
using SizeType = Utility::SizeType;

// A small 6x6 test matrix with two empty rows and a couple of empty columns
MatrixType BuildTestMatrix()
{
    MatrixType A(6, 6);
    A(0, 0) =  1.0;
    A(0, 2) =  2.0;
    A(0, 5) = -3.0;
    A(1, 1) =  4.0;
    A(1, 2) =  5.0;
    A(3, 3) =  6.0;
    A(3, 0) =  7.0;
    A(3, 5) =  8.0;
    A(4, 4) =  9.0;
    A(5, 5) = 10.0;
    A(5, 0) = 11.0;
    return A;
}

// Reference extraction by brute force: dense NumRows x NumColumns block with the
// entries of rA whose row/column are mapped by the position maps (SkipIndex drops),
// optionally dropping entries whose column group bit is set in the row mask.
std::vector<std::vector<double>> BruteForceBlock(
    const MatrixType& rA,
    const SizeType NumRows,
    const SizeType NumColumns,
    const std::vector<SizeType>& rRowPositions,
    const std::vector<SizeType>& rColumnPositions,
    const std::vector<unsigned char>* pColumnGroups = nullptr,
    const std::vector<std::uint64_t>* pRowExclusions = nullptr)
{
    std::vector<std::vector<double>> block(NumRows, std::vector<double>(NumColumns, 0.0));
    for (std::size_t i = 0; i < rA.size1(); ++i) {
        const SizeType out_row = rRowPositions[i];
        if (out_row == Utility::SkipIndex)
            continue;
        const std::uint64_t exclusion = pRowExclusions != nullptr ? (*pRowExclusions)[out_row] : 0ull;
        for (std::size_t j = 0; j < rA.size2(); ++j) {
            const SizeType out_col = rColumnPositions[j];
            if (out_col == Utility::SkipIndex)
                continue;
            if (exclusion != 0ull && pColumnGroups != nullptr
                && ((*pColumnGroups)[j] < 64) && ((exclusion >> (*pColumnGroups)[j]) & 1ull) != 0ull)
                continue;
            block[out_row][out_col] += rA(i, j);
        }
    }
    return block;
}

void CheckBlockAgainstReference(
    const Utility::BlockData& rBlock,
    const std::vector<std::vector<double>>& rReference)
{
    KRATOS_EXPECT_EQ(rBlock.NumRows, rReference.size());
    KRATOS_EXPECT_GE(rBlock.RowPtr.size(), rBlock.NumRows + 1);
    KRATOS_EXPECT_EQ(rBlock.RowPtr[0], 0u);
    KRATOS_EXPECT_EQ(rBlock.NonZeros(), rBlock.RowPtr[rBlock.NumRows]);
    KRATOS_EXPECT_EQ(rBlock.ColumnIndices.size(), rBlock.NonZeros());
    KRATOS_EXPECT_EQ(rBlock.Values.size(), rBlock.NonZeros());

    const SizeType num_cols = rReference.empty() ? 0 : rReference[0].size();
    for (SizeType i = 0; i < rBlock.NumRows; ++i) {
        std::vector<double> row(num_cols, 0.0);
        for (SizeType k = rBlock.RowPtr[i]; k < rBlock.RowPtr[i + 1]; ++k) {
            KRATOS_EXPECT_LT(rBlock.ColumnIndices[k], num_cols);
            row[rBlock.ColumnIndices[k]] += rBlock.Values[k];
        }
        for (SizeType j = 0; j < num_cols; ++j)
            KRATOS_EXPECT_NEAR(rReference[i][j], row[j], 1e-14);
    }
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(CsrBlockExtractionSingleBlock, KratosCoreFastSuite)
{
    const MatrixType A = BuildTestMatrix();

    // Rows {0,1} -> block rows {0,1}; rows {3,4,5} -> block rows {2,3,4}; rows {2} dropped.
    // Columns {0,3} -> {0,1}; columns {5,4} -> {2,3}; columns {1,2} dropped.
    const std::vector<SizeType> row_positions = {0, 1, Utility::SkipIndex, 2, 3, 4};
    const std::vector<SizeType> col_positions = {0, Utility::SkipIndex, Utility::SkipIndex, 1, 3, 2};

    const auto block = Utility::ExtractBlock(A, 5, 4, row_positions.data(), col_positions.data());
    CheckBlockAgainstReference(block, BruteForceBlock(A, 5, 4, row_positions, col_positions));

    // Same selection but dropping the "duplicated" column 5 (as a per-row exclusion of column group 1)
    const std::vector<unsigned char> column_groups = {0, 2, 2, 0, 1, 1};
    const std::vector<std::uint64_t> row_exclusions = {0, 0, 0, 0, 1ull << 1, 0}; // drop group 1 in block row 4 only
    const auto masked = Utility::ExtractBlock(A, 5, 4, row_positions.data(), col_positions.data(), 3, column_groups.data(), row_exclusions.data());

    std::vector<std::vector<double>> reference = BruteForceBlock(
        A, 5, 4, row_positions, col_positions, &column_groups, &row_exclusions);
    CheckBlockAgainstReference(masked, reference);

    // The masked block must have exactly one entry less than the unmasked one (A(4,5)=8 is not present, but A(4,4)=9 is group 1 -> dropped)
    KRATOS_EXPECT_EQ(masked.NonZeros(), block.NonZeros() - 1);
}

KRATOS_TEST_CASE_IN_SUITE(CsrBlockExtractionFullPartition, KratosCoreFastSuite)
{
    const MatrixType A = BuildTestMatrix();

    // Group partition: N = {0,1}, M = {3,4}, LM = {2}, none = {5} (row group id 3 >= num groups -> ignored)
    const std::vector<unsigned char> groups = {0, 0, 2, 0, 1, 3};
    // note: row 3 is in group 0 to fatten N with a row whose columns live in M and LM
    const std::vector<SizeType> local = {0, 1, 0, 2, 0, Utility::SkipIndex};
    const std::vector<SizeType> row_group_sizes = {3, 1, 1};   // N, M, LM (sizes must match the number of locals used below)
    const std::vector<SizeType> col_group_sizes = {3, 1, 1};

    // Fix the partition to be consistent with the local positions:
    // N rows: 0->0, 1->1, 3->2  (group 0, size 3)
    // M rows: 4->0               (group 1, size 1)
    // LM rows: 2->0              (group 2, size 1)
    // row 5: group 3 (unknown) -> ignored

    std::vector<Utility::BlockRequest> requests;
    for (SizeType rg = 0; rg < 3; ++rg)
        for (SizeType cg = 0; cg < 3; ++cg)
            requests.push_back({rg, cg});

    const auto blocks = Utility::ExtractBlocksByGroup(
        A, groups.data(), groups.data(), local.data(), local.data(),
        row_group_sizes, col_group_sizes, requests);

    KRATOS_EXPECT_EQ(blocks.size(), requests.size());

    for (SizeType k = 0; k < requests.size(); ++k) {
        const SizeType rg = requests[k].RowGroup;
        const SizeType cg = requests[k].ColumnGroup;
        std::vector<SizeType> row_positions(A.size1(), Utility::SkipIndex);
        std::vector<SizeType> col_positions(A.size2(), Utility::SkipIndex);
        for (std::size_t i = 0; i < A.size1(); ++i)
            if (groups[i] == rg)
                row_positions[i] = local[i];
        for (std::size_t j = 0; j < A.size2(); ++j)
            if (groups[j] == cg)
                col_positions[j] = local[j];
        CheckBlockAgainstReference(blocks[k], BruteForceBlock(A, row_group_sizes[rg], col_group_sizes[cg], row_positions, col_positions));
    }
}

KRATOS_TEST_CASE_IN_SUITE(CsrBlockExtractionEmptyBlocks, KratosCoreFastSuite)
{
    const MatrixType A = BuildTestMatrix();

    // A block that selects nothing
    const std::vector<SizeType> skip_all(A.size1(), Utility::SkipIndex);
    const auto empty = Utility::ExtractBlock(A, 0, 0, skip_all.data(), skip_all.data());
    KRATOS_EXPECT_EQ(empty.NumRows, 0u);
    KRATOS_EXPECT_EQ(empty.NumColumns, 0u);
    KRATOS_EXPECT_EQ(empty.NonZeros(), 0u);

    // A partition request for a group with rows but no columns matching
    const std::vector<unsigned char> row_groups = {0, 0, 0, 0, 0, 0};
    const std::vector<unsigned char> col_groups = {1, 1, 1, 1, 1, 1};
    const std::vector<SizeType> locals = {0, 1, 2, 3, 4, 5};
    std::vector<Utility::BlockRequest> requests = {{0, 0}}; // rows of group 0 x columns of group 0 (none exist)
    const auto blocks = Utility::ExtractBlocksByGroup(
        A, row_groups.data(), col_groups.data(), locals.data(), locals.data(),
        std::vector<SizeType>{6}, std::vector<SizeType>{0}, requests);
    KRATOS_EXPECT_EQ(blocks[0].NonZeros(), 0u);
    KRATOS_EXPECT_EQ(blocks[0].NumRows, 6u);
    KRATOS_EXPECT_EQ(blocks[0].RowPtr.size(), 7u);
}

} // namespace Testing.
} // namespace Kratos.
