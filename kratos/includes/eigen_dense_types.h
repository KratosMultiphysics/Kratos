//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//                   Riccardo Rossi
//

#pragma once

// System includes
#include <cstddef>
#include <istream>
#include <ostream>
#include <type_traits>
#include <utility>
#include <memory>

// External includes
#include <Eigen/Core>
#include <span/span.hpp>

// Project includes
#include "includes/define.h"

/**
 * @brief Allows the assignment between different arithmetic types, as uBLAS does
 * @details Eigen rejects it at compile time unless the expression is cast explicitly. ScalarBinaryOpTraits is its
 * extension point for the operations between different scalar types. This specialization only covers the assignment
 * (and the construction from an expression), where the entries are converted one by one to the type of the target:
 *     array_1d<std::size_t, 3> x = ZeroVector(3);
 * @tparam TLeft Arithmetic type of the entries of the target.
 * @tparam TRight Arithmetic type of the entries of the assigned expression, different from TLeft.
 */
template<class TLeft, class TRight>
requires (std::is_arithmetic_v<TLeft> && std::is_arithmetic_v<TRight> && !std::is_same_v<TLeft, TRight>)
struct Eigen::ScalarBinaryOpTraits<TLeft, TRight, Eigen::internal::assign_op<TLeft, TRight>> { using ReturnType = TLeft; };

namespace Kratos
{

///@name Kratos Classes
///@{

namespace Internals
{

/**
 * @brief Compile-time flag for a column-vector-shaped Eigen expression (N x 1)
 * @details True when the expression has one column and not one row at compile time, the shape uBLAS treats as a
 * vector type.
 * @tparam TDerived Eigen expression type whose shape is tested.
 */
template<class TDerived>
inline constexpr bool IsColumnShaped = TDerived::ColsAtCompileTime == 1 && TDerived::RowsAtCompileTime != 1;

/**
 * @brief Storage options for the Eigen-backed bounded matrix
 * @details Row-major to match the uBLAS bounded_matrix memory layout, except where Eigen mandates the orientation
 * (column vectors must be column-major, row vectors row-major): the result is Eigen::ColMajor when Size2 is 1 and
 * Size1 is not, Eigen::RowMajor otherwise, always combined with Eigen::DontAlign. DontAlign keeps the plain
 * T[N1*N2] layout without over-alignment. Size1 and Size2 are the static extents of the bounded matrix.
 * @param Size1 Static number of rows of the bounded matrix.
 * @param Size2 Static number of columns of the bounded matrix.
 * @return Eigen storage options: Eigen::ColMajor for a Size1 x 1 shape with Size1 != 1, Eigen::RowMajor otherwise,
 * combined with Eigen::DontAlign.
 */
constexpr int EigenBoundedMatrixOptions(const std::size_t Size1, const std::size_t Size2)
{
    return ((Size2 == 1 && Size1 != 1) ? Eigen::ColMajor : Eigen::RowMajor) | Eigen::DontAlign;
}

/// Dynamic Eigen matrix of the given storage order (Eigen::RowMajor or Eigen::ColMajor). The plain object behind the
/// Kratos dense matrix types. Row-major by default, matching uBLAS's own default (row_major) and the storage order of
/// the uBLAS dense matrices, so raw-buffer interoperability is preserved; an explicit Eigen::ColMajor is used where a
/// routine written against a foreign (Fortran/LAPACK-style) API needs column-major storage (see Kratos::column_major in
/// eigen_interface.h). T is the scalar type and TLayout the storage order.
template<class T, int TLayout = Eigen::RowMajor>
using DynamicMatrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, TLayout>;

/// Row-major dynamic Eigen matrix. Kept for code written against the previous (row-major only) name. T is the scalar
/// type.
template<class T>
using DynamicRowMajorMatrix = DynamicMatrix<T, Eigen::RowMajor>;

/// Dynamic Eigen column vector. The plain object behind the Kratos dense vectors. T is the scalar type.
template<class T>
using DynamicColumnVector = Eigen::Matrix<T, Eigen::Dynamic, 1>;

} // namespace Internals

// The dense types of the Eigen backend: EigenMatrix, EigenVector, EigenBoundedMatrix and EigenBoundedVector (and
// array_1d, in containers/eigen_array_1d.h). They are thin shells over the plain Eigen types:
// - The constructors, the operators, the element access and the iterators are those of Eigen.
// - size1(), size2(), clear(), empty() and assign() come from includes/eigen_matrixbase_plugin.h.
// - resize(..., Preserve), max_size1 and max_size2 come from includes/eigen_plainobjectbase_plugin.h.
// - The uBLAS free functions (prod, trans, noalias, row, column, ...) are in includes/eigen_operations.h.
// The shells only add:
// - The sizes as std::size_t template parameters, and as std::size_t return values in the vectors.
// - data() as a view with begin(), end() and size(), as in uBLAS (in Eigen it is a pointer).
// - The mandatory Preserve flag of resize().
// - The row iterators of uBLAS, only in EigenMatrix.
// Eigen checks the indices and the sizes with eigen_assert, only when NDEBUG is not defined.

/**
 * @brief Dense, dynamically sized Eigen matrix with the uBLAS member surface
 * @details Thin shell over a plain Eigen matrix, see the comment above for what comes from Eigen and what from Kratos.
 * Row-major by default, matching the storage order of the uBLAS dense matrices (so raw-buffer interoperability is
 * preserved); the second template parameter lets a handful of call sites request column-major storage instead (e.g. a
 * local buffer handed to a Fortran/LAPACK-style routine, matching uBLAS's own matrix<T, column_major>).
 * @note The entries m(i, j) must be read with integer indices. Eigen takes a pair of floating-point values as a
 * selection of rows and columns, and does not return the entry.
 * @note size() is the one of Eigen: the total number of entries, as a signed integer.
 * @tparam TDataType Scalar type stored in the matrix (e.g. double).
 * @tparam TLayout Eigen storage order: Eigen::RowMajor (the default) or Eigen::ColMajor.
 */
template<class TDataType, int TLayout = Eigen::RowMajor>
class EigenMatrix : public Internals::DynamicMatrix<TDataType, TLayout>
{
public:
    ///@name Type Definitions
    ///@{

    /// Plain Eigen matrix type this class derives from. Dynamic-extent Eigen matrix of TDataType with the storage order
    /// TLayout.
    using BaseType = Internals::DynamicMatrix<TDataType, TLayout>;

    /// Unsigned type used for sizes and indices. Alias of std::size_t, as in the uBLAS matrix.
    using size_type = std::size_t;

    /// Signed type used for differences between positions. Alias of std::ptrdiff_t.
    using difference_type = std::ptrdiff_t;

    /// Type of the contiguous storage array exposed by data(). Kratos::span of the entries (raw pointer plus
    /// length, its iterators are raw pointers). It plays the role of the uBLAS storage array.
    using array_type = Kratos::span<TDataType>;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     * @details Creates an empty (0 x 0) matrix.
     */
    EigenMatrix() = default;

    /**
     * @brief Constructors of the Eigen base class
     * @details The most used ones are:
     * - EigenMatrix(Size1, Size2): Size1 x Size2 entries, NOT initialized.
     * - EigenMatrix{{a00, a01}, {a10, a11}}: one inner list per row.
     * - EigenMatrix(rExpression): evaluates an Eigen expression, e.g. ZeroMatrix(Size1, Size2). The entries are
     *   converted when the arithmetic types are different. A vector gives a matrix with one column.
     *
     * There is no constructor with the sizes and a value: use ScalarMatrix(Size1, Size2, Value) instead.
     */
    using BaseType::BaseType;

    ///@}
    ///@name Operators
    ///@{

    /**
     * @brief Assignment operators of the Eigen base class
     * @details The matrix takes the size of the assigned expression. The entries are converted when the arithmetic
     * types are different. Only the matrix products are evaluated into a temporary, which noalias(A) = ... avoids.
     * @warning Any other expression is written directly on the target. If it reads the entries of the target in other
     * positions it must be evaluated into a temporary first, e.g. A = Matrix(trans(A)). Eigen detects A = trans(A) in
     * debug.
     */
    using BaseType::operator=;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Resize operations of the Eigen base class, with the mandatory Preserve flag
     * @details With Preserve equal to true the existing entries are kept and the new ones are not initialized; with
     * Preserve equal to false all the values are unspecified after the call. They are implemented in
     * includes/eigen_plainobjectbase_plugin.h.
     */
    using BaseType::resize;

    /**
     * @brief Deleted: resize of a vector without the Preserve flag
     * @details Without the flag uBLAS preserves the values and Eigen does not, so the same call would give different
     * results in each backend. Use resize(Size, Preserve).
     */
    void resize(Eigen::Index) = delete;

    /**
     * @brief Deleted: resize of a matrix without the Preserve flag
     * @details Same reason as above. It also rejects an integer given as the flag of a vector, as in resize(Size, 1).
     * Use resize(Size1, Size2, Preserve).
     */
    void resize(Eigen::Index, Eigen::Index) = delete;

    ///@}
    ///@name Access
    ///@{

    /**
     * @brief Contiguous storage view of the entries (in TLayout order)
     * @details Provides the uBLAS data() surface (begin()/end() are raw pointers, size(), operator[]). It hides the
     * data() of Eigen, which returns a raw pointer and is still available as BaseType::data().
     * @return Storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<TDataType> data() { return {BaseType::data(), static_cast<std::size_t>(BaseType::size())}; }

    /**
     * @brief Contiguous read-only storage view of the entries (in TLayout order)
     * @details Const version of data(): the view refers to const entries.
     * @return Read-only storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<const TDataType> data() const { return {BaseType::data(), static_cast<std::size_t>(BaseType::size())}; }

    ///@}
    ///@name Row iterators
    ///@{
    // Row-major traversal with the boost::numeric::ublas::matrix iterator
    // concept, so the ublas idiom compiles unchanged:
    //     for (auto i1 = m.begin1(); i1 != m.end1(); ++i1)
    //         for (auto i2 = i1.begin(); i2 != i1.end(); ++i2) ...
    //     std::copy(v.begin(), v.end(), (m.begin1() + i).begin());
    // A row of the (row-major) storage is contiguous, so the entry iterators
    // (iterator2) are plain pointers.

    /// Iterator over the entries of one row. Plain pointer, since a row of the row-major storage is contiguous.
    using iterator2 = TDataType*;

    /// Read-only iterator over the entries of one row. Plain pointer to const, since a row of the row-major storage is
    /// contiguous.
    using const_iterator2 = const TDataType*;

    /**
     * @brief Iterator over the rows of the matrix (ublas iterator1)
     * @details begin()/end() yield the entries of the current row.
     * @tparam TIsConst Selects the const flavour: when true the matrix is held through a pointer to const and the
     * entry iterators are read-only, otherwise they grant write access.
     */
    template<bool TIsConst>
    class RowIterator
    {
    public:
        /// Pointer type to the traversed matrix. Pointer to const EigenMatrix when TIsConst is true, pointer to
        /// EigenMatrix otherwise.
        using MatrixPointerType = std::conditional_t<TIsConst, const EigenMatrix*, EigenMatrix*>;

        /// Iterator type over the entries of a row. Pointer to const TDataType when TIsConst is true, pointer to
        /// TDataType otherwise.
        using EntryIteratorType = std::conditional_t<TIsConst, const TDataType*, TDataType*>;

        /**
         * @brief Constructor from a matrix and a row
         * @details Creates an iterator pointing at the row Row of the matrix pointed to by pMatrix.
         * @param pMatrix Pointer to the matrix to traverse (pointer to const for the const iterator).
         * @param Row Index of the row pointed at.
         */
        RowIterator(MatrixPointerType pMatrix, const std::size_t Row) : mpMatrix(pMatrix), mRow(Row) {}

        /**
         * @brief Conversion from the mutable to the const row iterator
         * @details Same conversion as in ublas: only the mutable-to-const direction is available, so it requires
         * TIsConst to be true and the source iterator to be the mutable one.
         * @tparam TOtherIsConst Constness of the source iterator; the constraint requires it to be false (mutable).
         * @param rOther Mutable row iterator to convert from.
         */
        template<bool TOtherIsConst>
        requires (TIsConst && !TOtherIsConst)
        RowIterator(const RowIterator<TOtherIsConst>& rOther) : mpMatrix(rOther.mpMatrix), mRow(rOther.mRow) {}

        /**
         * @brief Index of the row currently pointed at
         * @details Returns the row index held by the iterator.
         * @return Index of the row currently pointed at.
         */
        std::size_t index1() const { return mRow; }

        /**
         * @brief First entry of this row
         * @details Pointer to the first entry of the current row, computed on the contiguous row-major storage as the
         * row index times the number of columns.
         * @return Pointer to the first entry of the current row.
         */
        EntryIteratorType begin() const { return mpMatrix->BaseType::data() + mRow * mpMatrix->size2(); }

        /**
         * @brief Past-the-last entry of this row
         * @details Pointer one past the last entry of the current row, that is begin() plus the number of columns.
         * @return Pointer one past the last entry of the current row.
         */
        EntryIteratorType end() const { return begin() + mpMatrix->size2(); }

        /**
         * @brief Pre-increment operator
         * @details Moves to the next row and returns this iterator.
         * @return Reference to this iterator, moved to the next row.
         */
        RowIterator& operator++() { ++mRow; return *this; }

        /**
         * @brief Post-increment operator
         * @details Moves to the next row and returns a copy of the iterator as it was before the move.
         * @return Copy of the iterator as it was before the move.
         */
        RowIterator operator++(int) { RowIterator copy(*this); ++mRow; return copy; }

        /**
         * @brief Pre-decrement operator
         * @details Moves to the previous row and returns this iterator.
         * @return Reference to this iterator, moved to the previous row.
         */
        RowIterator& operator--() { --mRow; return *this; }

        /**
         * @brief Compound addition operator
         * @details Advances this iterator by Offset rows and returns it.
         * @param Offset Signed number of rows to advance by.
         * @return Reference to this iterator, advanced by Offset rows.
         */
        RowIterator& operator+=(const std::ptrdiff_t Offset) { mRow += Offset; return *this; }

        /**
         * @brief Addition operator
         * @details Returns a new iterator advanced by Offset rows; this iterator is left unchanged.
         * @param Offset Signed number of rows to advance by.
         * @return New iterator advanced by Offset rows.
         */
        RowIterator operator+(const std::ptrdiff_t Offset) const { return RowIterator(mpMatrix, mRow + Offset); }

        /**
         * @brief Difference between two row iterators
         * @details Returns the signed number of rows from rOther to this iterator (the difference of the row indices).
         * @param rOther Row iterator to subtract from this one.
         * @return Signed number of rows from rOther to this iterator.
         */
        std::ptrdiff_t operator-(const RowIterator& rOther) const { return static_cast<std::ptrdiff_t>(mRow) - static_cast<std::ptrdiff_t>(rOther.mRow); }

        /**
         * @brief Equality comparison
         * @details Two iterators are equal when they point at the same row index; the matrix is not compared.
         * @param rOther Row iterator to compare with.
         * @return True if both iterators point at the same row index.
         */
        bool operator==(const RowIterator& rOther) const { return mRow == rOther.mRow; }

        /**
         * @brief Inequality comparison
         * @details Negation of operator==.
         * @param rOther Row iterator to compare with.
         * @return True if the iterators point at different row indices.
         */
        bool operator!=(const RowIterator& rOther) const { return !(*this == rOther); }

    private:
        template<bool TOtherIsConst> friend class RowIterator;

        /**
         * @brief Pointer to the matrix being traversed
         * @details Pointer to const for the const row iterator.
         */
        MatrixPointerType mpMatrix;

        /**
         * @brief Index of the row currently pointed at
         * @details Updated by the increment, decrement and compound addition operators.
         */
        std::size_t mRow;
    };

    /// Mutable iterator over the rows of the matrix. RowIterator whose entry iterators grant write access (ublas
    /// iterator1).
    using iterator1 = RowIterator<false>;

    /// Read-only iterator over the rows of the matrix. RowIterator whose entry iterators are read-only (ublas
    /// const_iterator1).
    using const_iterator1 = RowIterator<true>;

    /**
     * @brief First row
     * @details Returns a mutable row iterator pointing at the first row. Row iterators require the row-major layout,
     * which is enforced with a static_assert.
     * @return Mutable row iterator pointing at the first row.
     */
    iterator1 begin1()
    {
        static_assert(TLayout == Eigen::RowMajor, "Row iterators require the row-major layout.");
        return iterator1(this, 0);
    }

    /**
     * @brief Past-the-last row
     * @details Returns a mutable row iterator pointing past the last row (row index size1()). Row iterators require
     * the row-major layout, which is enforced with a static_assert.
     * @return Mutable row iterator pointing past the last row.
     */
    iterator1 end1()
    {
        static_assert(TLayout == Eigen::RowMajor, "Row iterators require the row-major layout.");
        return iterator1(this, this->size1());
    }

    /**
     * @brief First row (const version)
     * @details Returns a read-only row iterator pointing at the first row. Row iterators require the row-major
     * layout, which is enforced with a static_assert.
     * @return Read-only row iterator pointing at the first row.
     */
    const_iterator1 begin1() const
    {
        static_assert(TLayout == Eigen::RowMajor, "Row iterators require the row-major layout.");
        return const_iterator1(this, 0);
    }

    /**
     * @brief Past-the-last row (const version)
     * @details Returns a read-only row iterator pointing past the last row (row index size1()). Row iterators
     * require the row-major layout, which is enforced with a static_assert.
     * @return Read-only row iterator pointing past the last row.
     */
    const_iterator1 end1() const
    {
        static_assert(TLayout == Eigen::RowMajor, "Row iterators require the row-major layout.");
        return const_iterator1(this, this->size1());
    }

    ///@}
};

/**
 * @brief Dense, dynamically sized Eigen column vector with the uBLAS member surface
 * @details Thin shell over a plain Eigen column vector, see the comment before EigenMatrix for what comes from Eigen
 * and what from Kratos. The shell adds the unsigned size(), the storage view data() and the mandatory flag of resize().
 * @tparam TDataType Scalar type stored in the vector (e.g. double).
 */
template<class TDataType>
class EigenVector : public Internals::DynamicColumnVector<TDataType>
{
public:
    ///@name Type Definitions
    ///@{

    /// Plain Eigen vector type this class derives from. Dynamic-extent Eigen column vector of TDataType.
    using BaseType = Internals::DynamicColumnVector<TDataType>;

    /// Unsigned type used for sizes and indices. Alias of std::size_t, as in the uBLAS vector.
    using size_type = std::size_t;

    /// Signed type used for differences between positions. Alias of std::ptrdiff_t.
    using difference_type = std::ptrdiff_t;

    /// Type of the contiguous storage array exposed by data(). Kratos::span of the entries (raw pointer plus
    /// length, its iterators are raw pointers). It plays the role of the uBLAS storage array.
    using array_type = Kratos::span<TDataType>;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     * @details Creates an empty vector.
     */
    EigenVector() = default;

    /**
     * @brief Constructors of the Eigen base class
     * @details The most used ones are:
     * - EigenVector(Size): Size entries, NOT initialized.
     * - EigenVector{{v0, v1, ...}}: one value per entry. The double braces are needed, as the size is dynamic.
     * - EigenVector(rExpression): evaluates an Eigen expression, e.g. ZeroVector(Size). The entries are converted when
     *   the arithmetic types are different.
     *
     * There is no constructor with a size and a value: use ScalarVector(Size, Value) instead.
     */
    using BaseType::BaseType;

    ///@}
    ///@name Operators
    ///@{

    /**
     * @brief Assignment operators of the Eigen base class
     * @details The vector takes the size of the assigned expression. The entries are converted when the arithmetic
     * types are different. Only the matrix products are evaluated into a temporary, which noalias(x) = ... avoids.
     * @warning Any other expression is written directly on the target. If it reads the entries of the target in other
     * positions, e.g. a shifted range of the same vector, it must be evaluated into a temporary first.
     */
    using BaseType::operator=;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Resize operations of the Eigen base class, with the mandatory Preserve flag
     * @details With Preserve equal to true the existing entries are kept and the new ones are not initialized; with
     * Preserve equal to false all the values are unspecified after the call. They are implemented in
     * includes/eigen_plainobjectbase_plugin.h.
     */
    using BaseType::resize;

    /**
     * @brief Deleted: resize of a vector without the Preserve flag
     * @details Without the flag uBLAS preserves the values and Eigen does not, so the same call would give different
     * results in each backend. Use resize(Size, Preserve).
     */
    void resize(Eigen::Index) = delete;

    /**
     * @brief Deleted: resize of a matrix without the Preserve flag
     * @details Same reason as above. It also rejects an integer given as the flag of a vector, as in resize(Size, 1).
     * Use resize(Size1, Size2, Preserve).
     */
    void resize(Eigen::Index, Eigen::Index) = delete;

    ///@}
    ///@name Access
    ///@{

    /**
     * @brief uBLAS-style size
     * @details Unsigned, so the pervasive comparisons and loops against std::size_t counters stay warning-free
     * (Eigen's own size() is signed).
     * @return Number of entries.
     */
    std::size_t size() const { return static_cast<std::size_t>(BaseType::size()); }

    /**
     * @brief Contiguous storage view of the entries
     * @details Provides the uBLAS data() surface (begin()/end() are raw pointers, size(), operator[]). It hides the
     * data() of Eigen, which returns a raw pointer and is still available as BaseType::data().
     * @return Storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<TDataType> data() { return {BaseType::data(), size()}; }

    /**
     * @brief Contiguous read-only storage view of the entries
     * @details Const version of data(): the view refers to const entries.
     * @return Read-only storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<const TDataType> data() const { return {BaseType::data(), size()}; }

    ///@}
};

/**
 * @brief Eigen-backed implementation of the Kratos fixed-size dense matrix (BoundedMatrix)
 * @details Thin shell over a plain Eigen matrix of fixed size, see the comment before EigenMatrix for what comes from
 * Eigen and what from Kratos. Row-major and without over-alignment, so the memory layout is a plain T[TSize1 * TSize2].
 * Unlike ublas::bounded_matrix the dimensions are strictly fixed: resizing to anything but (TSize1, TSize2) is an error
 * (use a dynamic Matrix where a variable size is needed).
 * @tparam T Scalar type stored in the matrix.
 * @tparam TSize1 Fixed number of rows.
 * @tparam TSize2 Fixed number of columns.
 */
template<class T, std::size_t TSize1, std::size_t TSize2>
class EigenBoundedMatrix : public Eigen::Matrix<T, static_cast<int>(TSize1), static_cast<int>(TSize2), Internals::EigenBoundedMatrixOptions(TSize1, TSize2)>
{
public:
    ///@name Type Definitions
    ///@{

    /// Plain Eigen matrix type this class derives from. Fixed-size TSize1 x TSize2 Eigen matrix of T whose storage
    /// options (layout and no over-alignment) come from Internals::EigenBoundedMatrixOptions.
    using BaseType = Eigen::Matrix<T, static_cast<int>(TSize1), static_cast<int>(TSize2), Internals::EigenBoundedMatrixOptions(TSize1, TSize2)>;

    /// Unsigned type used for sizes and indices. Alias of std::size_t, as in the uBLAS bounded matrix.
    using size_type = std::size_t;

    /// Signed type used for differences between positions. Alias of std::ptrdiff_t.
    using difference_type = std::ptrdiff_t;

    /// Type of the contiguous storage array exposed by data(). Kratos::span of the entries (raw pointer plus
    /// length, its iterators are raw pointers). It plays the role of the uBLAS storage array.
    using array_type = Kratos::span<T>;

    /**
     * @brief Static bound on the number of rows
     * @details Equal to TSize1. Part of the ublas::bounded_matrix interface, named by generic code (e.g. SVDUtils).
     */
    static constexpr size_type max_size1 = TSize1;

    /**
     * @brief Static bound on the number of columns
     * @details Equal to TSize2. Part of the ublas::bounded_matrix interface, named by generic code (e.g. SVDUtils).
     */
    static constexpr size_type max_size2 = TSize2;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     * @details Creates a matrix of the full (TSize1 x TSize2) size, values NOT initialized.
     */
    EigenBoundedMatrix() = default;

    /**
     * @brief Constructors of the Eigen base class
     * @details The most used ones are:
     * - EigenBoundedMatrix(TSize1, TSize2): values NOT initialized. The arguments must be the fixed sizes.
     * - EigenBoundedMatrix{{a00, a01}, {a10, a11}}: one inner list per row.
     * - EigenBoundedMatrix(rExpression): evaluates an Eigen expression of the same size, e.g. ZeroMatrix(TSize1,
     *   TSize2). The entries are converted when the arithmetic types are different.
     *
     * There is no constructor with the sizes and a value: use ScalarMatrix(TSize1, TSize2, Value) instead.
     * @warning In a matrix with two entries (2 x 1 or 1 x 2) Eigen takes two arguments as the values of the entries.
     */
    using BaseType::BaseType;

    ///@}
    ///@name Operators
    ///@{

    /**
     * @brief Assignment operators of the Eigen base class
     * @details The right-hand side is any Eigen expression of size TSize1 x TSize2. The entries are converted when the
     * arithmetic types are different. Only the matrix products are evaluated into a temporary, which noalias(A) = ...
     * avoids.
     * @warning Any other expression is written directly on the target. If it reads the entries of the target in other
     * positions it must be evaluated into a temporary first, e.g. the transpose of the matrix itself. Eigen detects
     * A = trans(A) in debug.
     */
    using BaseType::operator=;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Resize operations of the Eigen base class, with the mandatory Preserve flag
     * @details The size is fixed: the given one must be TSize1 x TSize2, which Eigen checks in debug, and the
     * call has no effect. They are implemented in includes/eigen_plainobjectbase_plugin.h and only exist so that the
     * same code works with dynamic and fixed sizes.
     * @warning The entries are kept also when Preserve is false. Set them to zero explicitly where it is needed.
     */
    using BaseType::resize;

    /**
     * @brief Deleted: resize of a vector without the Preserve flag
     * @details Without the flag uBLAS preserves the values and Eigen does not, so the same call would give different
     * results in each backend. Use resize(Size, Preserve).
     */
    void resize(Eigen::Index) = delete;

    /**
     * @brief Deleted: resize of a matrix without the Preserve flag
     * @details Same reason as above. It also rejects an integer given as the flag of a vector, as in resize(Size, 1).
     * Use resize(Size1, Size2, Preserve).
     */
    void resize(Eigen::Index, Eigen::Index) = delete;

    ///@}
    ///@name Access
    ///@{

    /**
     * @brief Contiguous storage view of the entries (row-major)
     * @details Provides the uBLAS data() surface (begin()/end() are raw pointers, size(), operator[]). It hides the
     * data() of Eigen, which returns a raw pointer and is still available as BaseType::data().
     * @return Storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<T> data() { return {BaseType::data(), TSize1 * TSize2}; }

    /**
     * @brief Contiguous read-only storage view of the entries (row-major)
     * @details Const version of data(): the view refers to const entries.
     * @return Read-only storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<const T> data() const { return {BaseType::data(), TSize1 * TSize2}; }

    ///@}
};

/**
 * @brief Eigen-backed implementation of the Kratos fixed-size dense vector alias (BoundedVector)
 * @details Thin shell over a plain Eigen column vector of fixed size, see the comment before EigenMatrix for what comes
 * from Eigen and what from Kratos. Same surface as the Eigen array_1d but a distinct type, since generic code (e.g. the
 * serializer) overloads on array_1d and BoundedVector simultaneously. Unlike ublas::bounded_vector the size is strictly
 * fixed: resizing to anything but TSize is an error.
 * @tparam T Scalar type stored in the vector.
 * @tparam TSize Fixed number of entries.
 */
template<class T, std::size_t TSize>
class EigenBoundedVector : public Eigen::Matrix<T, static_cast<int>(TSize), 1, Eigen::ColMajor | Eigen::DontAlign>
{
public:
    ///@name Type Definitions
    ///@{

    /// Plain Eigen vector type this class derives from. Fixed-size column vector of TSize entries of T, column-major
    /// and without over-alignment (DontAlign).
    using BaseType = Eigen::Matrix<T, static_cast<int>(TSize), 1, Eigen::ColMajor | Eigen::DontAlign>;

    /// Unsigned type used for sizes and indices. Alias of std::size_t, as in the uBLAS bounded vector.
    using size_type = std::size_t;

    /// Signed type used for differences between positions. Alias of std::ptrdiff_t.
    using difference_type = std::ptrdiff_t;

    /// Type of the contiguous storage array exposed by data(). Kratos::span of the entries (raw pointer plus
    /// length, its iterators are raw pointers). It plays the role of the uBLAS storage array.
    using array_type = Kratos::span<T>;

    /**
     * @brief Static bound on the number of entries
     * @details Equal to TSize. Part of the ublas::bounded_vector interface.
     */
    static constexpr size_type max_size = TSize;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     * @details Creates a vector of the full size (TSize), values NOT initialized.
     */
    EigenBoundedVector() = default;

    /**
     * @brief Constructors of the Eigen base class
     * @details The most used ones are:
     * - EigenBoundedVector(TSize): values NOT initialized. The argument must be the fixed size.
     * - EigenBoundedVector{v0, v1, ...}: one value per entry.
     * - EigenBoundedVector(rExpression): evaluates an Eigen expression with TSize entries, e.g. ZeroVector(TSize). The
     *   entries are converted when the arithmetic types are different.
     *
     * There is no constructor with a size and a value: use ScalarVector(TSize, Value) instead.
     * @warning Eigen takes the arguments as the values of the entries when there are as many arguments as entries:
     * EigenBoundedVector<T, 2>(2, v) contains (2, v), and EigenBoundedVector<T, 1>(n) contains (n).
     */
    using BaseType::BaseType;

    ///@}
    ///@name Operators
    ///@{

    /**
     * @brief Assignment operators of the Eigen base class
     * @details The right-hand side is any Eigen expression with TSize entries. The entries are converted when the
     * arithmetic types are different. Only the matrix products are evaluated into a temporary, which
     * noalias(x) = ... avoids.
     * @warning Any other expression is written directly on the target. If it reads the entries of the target in other
     * positions, e.g. a shifted range of the same vector, it must be evaluated into a temporary first.
     */
    using BaseType::operator=;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Resize operations of the Eigen base class, with the mandatory Preserve flag
     * @details The size is fixed: the given one must be TSize, which Eigen checks in debug, and the call has no
     * effect. They are implemented in includes/eigen_plainobjectbase_plugin.h and only exist so that the same code
     * works with dynamic and fixed sizes.
     * @warning The entries are kept also when Preserve is false. Set them to zero explicitly where it is needed.
     */
    using BaseType::resize;

    /**
     * @brief Deleted: resize of a vector without the Preserve flag
     * @details Without the flag uBLAS preserves the values and Eigen does not, so the same call would give different
     * results in each backend. Use resize(Size, Preserve).
     */
    void resize(Eigen::Index) = delete;

    /**
     * @brief Deleted: resize of a matrix without the Preserve flag
     * @details Same reason as above. It also rejects an integer given as the flag of a vector, as in resize(Size, 1).
     * Use resize(Size1, Size2, Preserve).
     */
    void resize(Eigen::Index, Eigen::Index) = delete;

    ///@}
    ///@name Access
    ///@{

    /**
     * @brief Number of entries
     * @details Always TSize, known at compile time. Unsigned, unlike Eigen's own size().
     * @return Number of entries, always TSize.
     */
    constexpr std::size_t size() const { return TSize; }

    /**
     * @brief Contiguous storage view of the entries
     * @details Provides the uBLAS data() surface (begin()/end() are raw pointers, size(), operator[]). It hides the
     * data() of Eigen, which returns a raw pointer and is still available as BaseType::data().
     * @return Storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<T> data() { return {BaseType::data(), TSize}; }

    /**
     * @brief Contiguous read-only storage view of the entries
     * @details Const version of data(): the view refers to const entries.
     * @return Read-only storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<const T> data() const { return {BaseType::data(), TSize}; }

    ///@}
};

///@}
///@name Lazy uBLAS-style factories
///@{
// zero_matrix, identity_matrix, scalar_matrix, zero_vector, scalar_vector and
// unit_vector are, as in uBLAS, lazy expressions: no storage is allocated and
// they can be assigned to (or combined with) any dense type of matching size:
//     Matrix A = ZeroMatrix(n, m);   noalias(A) = ZeroMatrix(n, m);
//     A += IdentityMatrix(n);        BoundedMatrix<double,3,3> B = ZeroMatrix(3, 3);
// They derive from Eigen's nullary expressions so the whole Eigen expression
// machinery applies to them; the classes only add the uBLAS constructors.

namespace Internals
{
/**
 * @brief Nullary functor of the unit vector e_i
 * @details Evaluates to one at the entry mIndex and to zero everywhere else. It is the functor of the Eigen nullary
 * expression behind unit_vector.
 * @tparam T Scalar type of the entries.
 */
template<class T>
struct UnitVectorOp
{
    /**
     * @brief Position of the unit entry
     * @details Index of the only entry of the vector that evaluates to one.
     */
    Eigen::Index mIndex;

    /**
     * @brief Value of the entry at the given index
     * @details Returns T(1) when Index equals mIndex and T(0) otherwise.
     * @param Index Position of the entry to evaluate.
     * @return One (T(1)) when Index equals mIndex, zero (T(0)) otherwise.
     */
    T operator()(const Eigen::Index Index) const { return Index == mIndex ? T(1) : T(0); }
};
} // namespace Internals

/**
 * @brief Lazy zero matrix (uBLAS zero_matrix)
 * @details zero_matrix(n) is n x n and zero_matrix(n, m) is n x m. No storage is allocated: it derives from an Eigen
 * nullary expression with the constant value zero, so it can be assigned to (or combined with) any dense type of
 * matching size.
 * @tparam T Scalar type of the entries (double by default).
 */
template<class T = double>
class zero_matrix : public Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicRowMajorMatrix<T>>
{
public:
    /// Eigen nullary expression type this class derives from. Constant-value expression (scalar_constant_op, set to
    /// zero) with the shape of a dynamic row-major matrix.
    using BaseType = Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicRowMajorMatrix<T>>;

    /// Scalar type of the entries. Alias of T.
    using value_type = T;

    /// Unsigned type used for sizes. Alias of std::size_t.
    using size_type = std::size_t;

    /**
     * @brief Copy constructor
     * @details Defaulted: copies the extents and the functor of rOther.
     * @param rOther Matrix to copy.
     */
    zero_matrix(const zero_matrix& rOther) = default;

    /**
     * @brief Copy assignment operator
     * @details Assignable like the uBLAS factories: the Eigen nullary base has const extents and functor, so the value
     * object is destroyed and rebuilt in place from rOther (self-assignment does nothing).
     * @param rOther Matrix to copy.
     * @return Reference to this matrix.
     */
    zero_matrix& operator=(const zero_matrix& rOther)
    {
        if (this != &rOther) {
            std::destroy_at(this);
            std::construct_at(this, rOther);
        }
        return *this;
    }

    /**
     * @brief Default constructor
     * @details Creates an empty (0 x 0) zero matrix.
     */
    zero_matrix() : BaseType(0, 0, Eigen::internal::scalar_constant_op<T>(T(0))) {}

    /**
     * @brief Square constructor
     * @details Creates a Size x Size zero matrix.
     * @param Size Number of rows and of columns.
     */
    explicit zero_matrix(const std::size_t Size) : BaseType(Size, Size, Eigen::internal::scalar_constant_op<T>(T(0))) {}

    /**
     * @brief Constructor with the extents
     * @details Creates a Size1 x Size2 zero matrix.
     * @param Size1 Number of rows.
     * @param Size2 Number of columns.
     */
    zero_matrix(const std::size_t Size1, const std::size_t Size2) : BaseType(Size1, Size2, Eigen::internal::scalar_constant_op<T>(T(0))) {}

    /**
     * @brief Number of rows
     * @details Returns the row count as an unsigned value.
     * @return Number of rows.
     */
    std::size_t size1() const { return static_cast<std::size_t>(this->rows()); }

    /**
     * @brief Number of columns
     * @details Returns the column count as an unsigned value.
     * @return Number of columns.
     */
    std::size_t size2() const { return static_cast<std::size_t>(this->cols()); }
};

/**
 * @brief Lazy identity matrix (uBLAS identity_matrix)
 * @details identity_matrix(n) is n x n and identity_matrix(n, m) is n x m, with ones on the main diagonal and zeros
 * elsewhere. No storage is allocated: it derives from an Eigen nullary expression (scalar_identity_op), so it can be
 * assigned to (or combined with) any dense type of matching size.
 * @tparam T Scalar type of the entries (double by default).
 */
template<class T = double>
class identity_matrix : public Eigen::CwiseNullaryOp<Eigen::internal::scalar_identity_op<T>, Internals::DynamicRowMajorMatrix<T>>
{
public:
    /// Eigen nullary expression type this class derives from. Identity expression (scalar_identity_op) with the shape
    /// of a dynamic row-major matrix.
    using BaseType = Eigen::CwiseNullaryOp<Eigen::internal::scalar_identity_op<T>, Internals::DynamicRowMajorMatrix<T>>;

    /// Scalar type of the entries. Alias of T.
    using value_type = T;

    /// Unsigned type used for sizes. Alias of std::size_t.
    using size_type = std::size_t;

    /**
     * @brief Copy constructor
     * @details Defaulted: copies the extents and the functor of rOther.
     * @param rOther Matrix to copy.
     */
    identity_matrix(const identity_matrix& rOther) = default;

    /**
     * @brief Copy assignment operator
     * @details Assignable like the uBLAS factories: the Eigen nullary base has const extents and functor, so the value
     * object is destroyed and rebuilt in place from rOther (self-assignment does nothing).
     * @param rOther Matrix to copy.
     * @return Reference to this matrix.
     */
    identity_matrix& operator=(const identity_matrix& rOther)
    {
        if (this != &rOther) {
            std::destroy_at(this);
            std::construct_at(this, rOther);
        }
        return *this;
    }

    /**
     * @brief Default constructor
     * @details Creates an empty (0 x 0) identity matrix.
     */
    identity_matrix() : BaseType(0, 0) {}

    /**
     * @brief Square constructor
     * @details Creates a Size x Size identity matrix.
     * @param Size Number of rows and of columns.
     */
    explicit identity_matrix(const std::size_t Size) : BaseType(Size, Size) {}

    /**
     * @brief Constructor with the extents
     * @details Creates a Size1 x Size2 identity matrix (ones on the main diagonal).
     * @param Size1 Number of rows.
     * @param Size2 Number of columns.
     */
    identity_matrix(const std::size_t Size1, const std::size_t Size2) : BaseType(Size1, Size2) {}

    /**
     * @brief Number of rows
     * @details Returns the row count as an unsigned value.
     * @return Number of rows.
     */
    std::size_t size1() const { return static_cast<std::size_t>(this->rows()); }

    /**
     * @brief Number of columns
     * @details Returns the column count as an unsigned value.
     * @return Number of columns.
     */
    std::size_t size2() const { return static_cast<std::size_t>(this->cols()); }
};

/**
 * @brief Lazy constant matrix (uBLAS scalar_matrix)
 * @details Every entry equals the given value (1 by default, as in uBLAS). No storage is allocated: it derives from an
 * Eigen nullary expression with a constant value, so it can be assigned to (or combined with) any dense type of
 * matching size.
 * @tparam T Scalar type of the entries (double by default).
 */
template<class T = double>
class scalar_matrix : public Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicRowMajorMatrix<T>>
{
public:
    /// Eigen nullary expression type this class derives from. Constant-value expression (scalar_constant_op) with the
    /// shape of a dynamic row-major matrix.
    using BaseType = Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicRowMajorMatrix<T>>;

    /// Scalar type of the entries. Alias of T.
    using value_type = T;

    /// Unsigned type used for sizes. Alias of std::size_t.
    using size_type = std::size_t;

    /**
     * @brief Copy constructor
     * @details Defaulted: copies the extents and the functor of rOther.
     * @param rOther Matrix to copy.
     */
    scalar_matrix(const scalar_matrix& rOther) = default;

    /**
     * @brief Copy assignment operator
     * @details Assignable like the uBLAS factories: the Eigen nullary base has const extents and functor, so the value
     * object is destroyed and rebuilt in place from rOther (self-assignment does nothing).
     * @param rOther Matrix to copy.
     * @return Reference to this matrix.
     */
    scalar_matrix& operator=(const scalar_matrix& rOther)
    {
        if (this != &rOther) {
            std::destroy_at(this);
            std::construct_at(this, rOther);
        }
        return *this;
    }

    /**
     * @brief Default constructor
     * @details Creates an empty (0 x 0) matrix whose value is 1.
     */
    scalar_matrix() : BaseType(0, 0, Eigen::internal::scalar_constant_op<T>(T(1))) {}

    /**
     * @brief Constructor with the extents and the value
     * @details Creates a Size1 x Size2 matrix whose entries all equal rValue (1 by default).
     * @param Size1 Number of rows.
     * @param Size2 Number of columns.
     * @param rValue Value of every entry (1 by default).
     */
    scalar_matrix(const std::size_t Size1, const std::size_t Size2, const T& rValue = T(1)) : BaseType(Size1, Size2, Eigen::internal::scalar_constant_op<T>(rValue)) {}

    /**
     * @brief Number of rows
     * @details Returns the row count as an unsigned value.
     * @return Number of rows.
     */
    std::size_t size1() const { return static_cast<std::size_t>(this->rows()); }

    /**
     * @brief Number of columns
     * @details Returns the column count as an unsigned value.
     * @return Number of columns.
     */
    std::size_t size2() const { return static_cast<std::size_t>(this->cols()); }
};

/**
 * @brief Lazy zero vector (uBLAS zero_vector)
 * @details zero_vector(n) is a column vector of n zeros. No storage is allocated: it derives from an Eigen nullary
 * expression with the constant value zero, so it can be assigned to (or combined with) any dense type of matching
 * size.
 * @tparam T Scalar type of the entries (double by default).
 */
template<class T = double>
class zero_vector : public Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicColumnVector<T>>
{
public:
    /// Eigen nullary expression type this class derives from. Constant-value expression (scalar_constant_op, set to
    /// zero) with the shape of a dynamic column vector.
    using BaseType = Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicColumnVector<T>>;

    /// Scalar type of the entries. Alias of T.
    using value_type = T;

    /// Unsigned type used for sizes. Alias of std::size_t.
    using size_type = std::size_t;

    /**
     * @brief Copy constructor
     * @details Defaulted: copies the extents and the functor of rOther.
     * @param rOther Vector to copy.
     */
    zero_vector(const zero_vector& rOther) = default;

    /**
     * @brief Copy assignment operator
     * @details Assignable like the uBLAS factories: the Eigen nullary base has const extents and functor, so the value
     * object is destroyed and rebuilt in place from rOther (self-assignment does nothing).
     * @param rOther Vector to copy.
     * @return Reference to this vector.
     */
    zero_vector& operator=(const zero_vector& rOther)
    {
        if (this != &rOther) {
            std::destroy_at(this);
            std::construct_at(this, rOther);
        }
        return *this;
    }

    /**
     * @brief Default constructor
     * @details Creates an empty (0-length) zero vector.
     */
    zero_vector() : BaseType(0, 1, Eigen::internal::scalar_constant_op<T>(T(0))) {}

    /**
     * @brief Constructor with the size
     * @details Creates a zero vector of Size entries.
     * @param Size Number of entries.
     */
    explicit zero_vector(const std::size_t Size) : BaseType(Size, 1, Eigen::internal::scalar_constant_op<T>(T(0))) {}

    /**
     * @brief Number of entries
     * @details Returns the length as an unsigned value.
     * @return Number of entries.
     */
    std::size_t size() const { return static_cast<std::size_t>(this->rows()); }
};

/**
 * @brief Lazy constant vector (uBLAS scalar_vector)
 * @details Every entry equals the given value (1 by default, as in uBLAS). No storage is allocated: it derives from an
 * Eigen nullary expression with a constant value, so it can be assigned to (or combined with) any dense type of
 * matching size.
 * @tparam T Scalar type of the entries (double by default).
 */
template<class T = double>
class scalar_vector : public Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicColumnVector<T>>
{
public:
    /// Eigen nullary expression type this class derives from. Constant-value expression (scalar_constant_op) with the
    /// shape of a dynamic column vector.
    using BaseType = Eigen::CwiseNullaryOp<Eigen::internal::scalar_constant_op<T>, Internals::DynamicColumnVector<T>>;

    /// Scalar type of the entries. Alias of T.
    using value_type = T;

    /// Unsigned type used for sizes. Alias of std::size_t.
    using size_type = std::size_t;

    /**
     * @brief Copy constructor
     * @details Defaulted: copies the extents and the functor of rOther.
     * @param rOther Vector to copy.
     */
    scalar_vector(const scalar_vector& rOther) = default;

    /**
     * @brief Copy assignment operator
     * @details Assignable like the uBLAS factories: the Eigen nullary base has const extents and functor, so the value
     * object is destroyed and rebuilt in place from rOther (self-assignment does nothing).
     * @param rOther Vector to copy.
     * @return Reference to this vector.
     */
    scalar_vector& operator=(const scalar_vector& rOther)
    {
        if (this != &rOther) {
            std::destroy_at(this);
            std::construct_at(this, rOther);
        }
        return *this;
    }

    /**
     * @brief Default constructor
     * @details Creates an empty (0-length) vector whose value is 1.
     */
    scalar_vector() : BaseType(0, 1, Eigen::internal::scalar_constant_op<T>(T(1))) {}

    /**
     * @brief Constructor with the size and the value
     * @details Creates a vector of Size entries that all equal rValue (1 by default).
     * @param Size Number of entries.
     * @param rValue Value of every entry (1 by default).
     */
    explicit scalar_vector(const std::size_t Size, const T& rValue = T(1)) : BaseType(Size, 1, Eigen::internal::scalar_constant_op<T>(rValue)) {}

    /**
     * @brief Number of entries
     * @details Returns the length as an unsigned value.
     * @return Number of entries.
     */
    std::size_t size() const { return static_cast<std::size_t>(this->rows()); }
};

/**
 * @brief Lazy unit vector e_i (uBLAS unit_vector)
 * @details A column vector whose entry at the position given at construction is one and whose other entries are zero.
 * No storage is allocated: it derives from an Eigen nullary expression driven by Internals::UnitVectorOp, so it can
 * be assigned to (or combined with) any dense type of matching size.
 * @tparam T Scalar type of the entries (double by default).
 */
template<class T = double>
class unit_vector : public Eigen::CwiseNullaryOp<Internals::UnitVectorOp<T>, Internals::DynamicColumnVector<T>>
{
public:
    /// Eigen nullary expression type this class derives from. Expression driven by Internals::UnitVectorOp with the
    /// shape of a dynamic column vector.
    using BaseType = Eigen::CwiseNullaryOp<Internals::UnitVectorOp<T>, Internals::DynamicColumnVector<T>>;

    /// Scalar type of the entries. Alias of T.
    using value_type = T;

    /// Unsigned type used for sizes. Alias of std::size_t.
    using size_type = std::size_t;

    /**
     * @brief Copy constructor
     * @details Defaulted: copies the extents and the functor of rOther.
     * @param rOther Vector to copy.
     */
    unit_vector(const unit_vector& rOther) = default;

    /**
     * @brief Copy assignment operator
     * @details Assignable like the uBLAS factories: the Eigen nullary base has const extents and functor, so the value
     * object is destroyed and rebuilt in place from rOther (self-assignment does nothing).
     * @param rOther Vector to copy.
     * @return Reference to this vector.
     */
    unit_vector& operator=(const unit_vector& rOther)
    {
        if (this != &rOther) {
            std::destroy_at(this);
            std::construct_at(this, rOther);
        }
        return *this;
    }

    /**
     * @brief Default constructor
     * @details Creates an empty (0-length) unit vector whose unit index is 0.
     */
    unit_vector() : BaseType(0, 1, Internals::UnitVectorOp<T>{0}) {}

    /**
     * @brief Constructor with the size and the position of the unit entry
     * @details Creates a vector of Size entries where the entry Index (0 by default) is one and the others are zero.
     * @param Size Number of entries.
     * @param Index Position of the entry equal to one (0 by default).
     */
    explicit unit_vector(const std::size_t Size, const std::size_t Index = 0) : BaseType(Size, 1, Internals::UnitVectorOp<T>{static_cast<Eigen::Index>(Index)}) {}

    /**
     * @brief Number of entries
     * @details Returns the length as an unsigned value.
     * @return Number of entries.
     */
    std::size_t size() const { return static_cast<std::size_t>(this->rows()); }

    /**
     * @brief Position of the unit entry
     * @details Returns the index stored in the nullary functor, that is the only entry equal to one.
     * @return Position of the entry equal to one.
     */
    std::size_t index() const { return static_cast<std::size_t>(this->functor().mIndex); }
};

///@}
///@name Input and output
///@{
// The Eigen-backed types print and parse in the boost::numeric::ublas text
// format ("[n](v0,v1,...)" and "[n1,n2]((a00,a01),(a10,a11))"): the format is
// part of the established Kratos IO surface (mdpa Matrix/Vector values, json
// checks, restart files, printed expectations in tests), so it must not
// change with the backend. These exact-type overloads win over Eigen's
// generic MatrixBase operator<<.

/**
 * @brief Writes an EigenVector in the uBLAS text format "[n](v0,v1,...)"
 * @details Prints the size in square brackets followed by the comma-separated entries in parentheses. The format is
 * part of the established Kratos IO surface (mdpa Matrix/Vector values, json checks, restart files, printed
 * expectations in tests), so it does not change with the backend. This exact-type overload wins over Eigen's generic
 * MatrixBase operator<<. Returns the output stream.
 * @tparam TDataType Scalar type stored in the vector.
 * @param rOStream Output stream to write to.
 * @param rV Vector to write.
 * @return Reference to the output stream rOStream.
 */
template<class TDataType>
inline std::ostream& operator<<(std::ostream& rOStream, const EigenVector<TDataType>& rV)
{
    rOStream << '[' << rV.size() << "](";
    for (std::size_t i = 0; i < rV.size(); ++i) {
        if (i != 0) rOStream << ',';
        rOStream << rV[i];
    }
    rOStream << ')';
    return rOStream;
}

/**
 * @brief Reads an EigenVector from the uBLAS text format "[n](v0,v1,...)"
 * @details The failbit is set on any mismatch, as boost's own operator>> does. The vector is only assigned once the
 * whole input has been parsed, so it is left unchanged on failure. Returns the input stream.
 * @tparam TDataType Scalar type stored in the vector.
 * @param rIStream Input stream to read from.
 * @param rV Vector that receives the parsed entries; left unchanged on failure.
 * @return Reference to the input stream rIStream.
 */
template<class TDataType>
inline std::istream& operator>>(std::istream& rIStream, EigenVector<TDataType>& rV)
{
    char c;
    std::size_t size = 0;
    if (!(rIStream >> c) || c != '[') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    if (!(rIStream >> size)) return rIStream;
    if (!(rIStream >> c) || c != ']') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    if (!(rIStream >> c) || c != '(') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    EigenVector<TDataType> result(size);
    for (std::size_t i = 0; i < size; ++i) {
        if (i != 0 && (!(rIStream >> c) || c != ',')) { rIStream.setstate(std::ios_base::failbit); return rIStream; }
        if (!(rIStream >> result[i])) return rIStream;
    }
    if (!(rIStream >> c) || c != ')') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    rV = std::move(result);
    return rIStream;
}

/**
 * @brief Writes an EigenMatrix in the uBLAS text format "[n1,n2]((a00,a01),(a10,a11))"
 * @details Prints the two sizes in square brackets followed by the comma-separated rows, each one a parenthesized
 * comma-separated list of entries. Like the vector one, this exact-type overload wins over Eigen's generic MatrixBase
 * operator<< and only covers the default row-major layout of EigenMatrix. Returns the output stream.
 * @tparam TDataType Scalar type stored in the matrix.
 * @param rOStream Output stream to write to.
 * @param rM Matrix to write.
 * @return Reference to the output stream rOStream.
 */
template<class TDataType>
inline std::ostream& operator<<(std::ostream& rOStream, const EigenMatrix<TDataType>& rM)
{
    rOStream << '[' << rM.size1() << ',' << rM.size2() << "](";
    for (std::size_t i = 0; i < rM.size1(); ++i) {
        if (i != 0) rOStream << ',';
        rOStream << '(';
        for (std::size_t j = 0; j < rM.size2(); ++j) {
            if (j != 0) rOStream << ',';
            rOStream << rM(i, j);
        }
        rOStream << ')';
    }
    rOStream << ')';
    return rOStream;
}

/**
 * @brief Reads an EigenMatrix from the uBLAS text format "[n1,n2]((a00,a01),(a10,a11))"
 * @details The failbit is set on any mismatch, as boost's own operator>> does. The matrix is only assigned once the
 * whole input has been parsed, so it is left unchanged on failure. Only the default row-major layout of EigenMatrix
 * is covered. Returns the input stream.
 * @tparam TDataType Scalar type stored in the matrix.
 * @param rIStream Input stream to read from.
 * @param rM Matrix that receives the parsed entries; left unchanged on failure.
 * @return Reference to the input stream rIStream.
 */
template<class TDataType>
inline std::istream& operator>>(std::istream& rIStream, EigenMatrix<TDataType>& rM)
{
    char c;
    std::size_t size1 = 0, size2 = 0;
    if (!(rIStream >> c) || c != '[') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    if (!(rIStream >> size1)) return rIStream;
    if (!(rIStream >> c) || c != ',') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    if (!(rIStream >> size2)) return rIStream;
    if (!(rIStream >> c) || c != ']') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    if (!(rIStream >> c) || c != '(') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    EigenMatrix<TDataType> result(size1, size2);
    for (std::size_t i = 0; i < size1; ++i) {
        if (i != 0 && (!(rIStream >> c) || c != ',')) { rIStream.setstate(std::ios_base::failbit); return rIStream; }
        if (!(rIStream >> c) || c != '(') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
        for (std::size_t j = 0; j < size2; ++j) {
            if (j != 0 && (!(rIStream >> c) || c != ',')) { rIStream.setstate(std::ios_base::failbit); return rIStream; }
            if (!(rIStream >> result(i, j))) return rIStream;
        }
        if (!(rIStream >> c) || c != ')') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    }
    if (!(rIStream >> c) || c != ')') { rIStream.setstate(std::ios_base::failbit); return rIStream; }
    rM = std::move(result);
    return rIStream;
}

/**
 * @brief Writes an EigenBoundedMatrix in the uBLAS text format "[N1,N2]((...),(...))"
 * @details Prints the static sizes in square brackets followed by the comma-separated rows, each one a parenthesized
 * comma-separated list of entries. Returns the output stream.
 * @tparam T Scalar type stored in the matrix.
 * @tparam TSize1 Fixed number of rows.
 * @tparam TSize2 Fixed number of columns.
 * @param rOStream Output stream to write to.
 * @param rMatrix Bounded matrix to write.
 * @return Reference to the output stream rOStream.
 */
template<class T, std::size_t TSize1, std::size_t TSize2>
inline std::ostream& operator<<(std::ostream& rOStream, const EigenBoundedMatrix<T, TSize1, TSize2>& rMatrix)
{
    rOStream << '[' << TSize1 << ',' << TSize2 << "](";
    for (std::size_t i = 0; i < TSize1; ++i) {
        if (i > 0) rOStream << ',';
        rOStream << '(';
        for (std::size_t j = 0; j < TSize2; ++j) {
            if (j > 0) rOStream << ',';
            rOStream << rMatrix(i, j);
        }
        rOStream << ')';
    }
    rOStream << ')';
    return rOStream;
}

/**
 * @brief Writes an EigenBoundedVector in the uBLAS text format "[N](v0,v1,...)"
 * @details Prints the static size in square brackets followed by the comma-separated entries in parentheses. Returns
 * the output stream.
 * @tparam T Scalar type stored in the vector.
 * @tparam TSize Fixed number of entries.
 * @param rOStream Output stream to write to.
 * @param rVector Bounded vector to write.
 * @return Reference to the output stream rOStream.
 */
template<class T, std::size_t TSize>
inline std::ostream& operator<<(std::ostream& rOStream, const EigenBoundedVector<T, TSize>& rVector)
{
    rOStream << '[' << TSize << "](";
    for (std::size_t i = 0; i < TSize; ++i) {
        if (i > 0) rOStream << ',';
        rOStream << rVector[i];
    }
    rOStream << ')';
    return rOStream;
}

///@}

} // namespace Kratos
