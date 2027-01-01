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

// Kratos extension injected into Eigen::PlainObjectBase through the
// EIGEN_PLAINOBJECTBASE_PLUGIN mechanism (defined globally by the Kratos
// CMake when KRATOS_LINEAR_ALGEBRA_BACKEND is "eigen").
//
// This file is textually inserted INSIDE the Eigen::PlainObjectBase class
// body, so it must not have include guards, cannot include headers and must
// only rely on what Eigen itself has already made available at that point.
//
// It adds to every plain Eigen object (Eigen::Matrix, Eigen::Array, ...) the
// uBLAS-style static bounds max_size1 and max_size2, and the uBLAS-style
// resize overloads with an explicit "Preserve" flag:
//     A.resize(Rows, Cols, Preserve)   and   v.resize(Size, Preserve)
// The flag is constrained to a genuine bool so that the plain Eigen
// resize(Rows, Cols) never resolves to resize(Size, Preserve) with an
// integer-to-bool conversion.

/**
 * @brief uBLAS-style static bound on the number of rows
 * @details The number of rows when it is fixed at compile time. When it is dynamic there is no bound and the value is
 * the largest std::size_t.
 */
static constexpr std::size_t max_size1 = static_cast<std::size_t>(MaxRowsAtCompileTime);

/**
 * @brief uBLAS-style static bound on the number of columns
 * @details The number of columns when it is fixed at compile time. When it is dynamic there is no bound and the value
 * is the largest std::size_t.
 */
static constexpr std::size_t max_size2 = static_cast<std::size_t>(MaxColsAtCompileTime);

/**
 * @brief uBLAS-style resize of a matrix
 * @details With Preserve == true the existing entries are kept (Eigen's conservativeResize) and the new ones are not
 * initialized. With Preserve == false it is Eigen's resize, and all the values are unspecified after the call.
 * There are two cases where the entries can only be preserved if the size does not change, which is checked with
 * eigen_assert (only when NDEBUG is not defined):
 * - Fixed sizes: the given size must always be the fixed one, and the call has no effect.
 * - Move-only entries (e.g. a container of sparse graphs): Eigen's conservativeResize copies them.
 * @tparam TBool Deduced type of the flag, which must be a bool, see the file header.
 * @param Rows New number of rows.
 * @param Cols New number of columns.
 * @param Preserve True to keep the existing entries, false to discard them.
 */
template<class TBool, std::enable_if_t<std::is_same_v<TBool, bool>, int> = 0>
void resize(Index Rows, Index Cols, TBool Preserve)
{
    if constexpr (SizeAtCompileTime == Dynamic && std::is_copy_assignable_v<Scalar>) {
        if (Preserve) return conservativeResize(Rows, Cols);
    }
    eigen_assert((!Preserve || (Rows == rows() && Cols == cols())) && "move-only entries cannot be preserved");
    resize(Rows, Cols);
}

/**
 * @brief uBLAS-style resize of a vector
 * @details Calls the resize of a matrix with one column, or with one row in the types that are not column vectors, so
 * the same rules apply to the Preserve flag.
 * @tparam TBool Deduced type of the flag, which must be a bool, see the file header.
 * @param Size New size of the vector.
 * @param Preserve True to keep the existing entries, false to discard them.
 */
template<class TBool, std::enable_if_t<std::is_same_v<TBool, bool>, int> = 0>
void resize(Index Size, TBool Preserve)
{
    if constexpr (ColsAtCompileTime == 1) {
        resize(Size, Index(1), Preserve);
    } else {
        resize(Index(1), Size, Preserve);
    }
}
