//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Pooyan Dadvand
//                   Riccardo Rossi
//                   Vicente Mataix Ferrandiz
//

#pragma once

// The Eigen implementation of array_1d (KRATOS_LINEAR_ALGEBRA_BACKEND=eigen,
// i.e. KRATOS_USE_EIGEN_BACKEND). This header is the Eigen arm of
// containers/array_1d.h and is not meant to be included directly.

// System includes
#include <array>
#include <cstddef>
#include <ostream>

// External includes
#include <Eigen/Core>

// Project includes
#include "includes/define.h"
#include "includes/default_interface.h" // the Eigen-backed types and the uBLAS-style operations

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class array_1d
 * @brief Eigen-backed implementation of the Kratos fixed-size dense vector.
 * @details Selected by the Eigen linear-algebra backend (KRATOS_USE_EIGEN_BACKEND); the uBLAS backend uses the
 * historical boost::numeric::ublas vector_expression implementation instead (containers/ublas_array_1d.h).
 *
 * It is a thin shell over a fixed-size Eigen column vector, like the types of includes/eigen_dense_types.h. The
 * constructors, the operators, the element access and the iterators are those of Eigen, and every Eigen expression is
 * available on the type. size1(), size2(), clear(), empty(), assign() and resize(..., Preserve) come from the Kratos
 * plugins of Eigen (includes/eigen_*_plugin.h). The shell only adds:
 * - The size as a std::size_t template parameter and a constexpr size() that returns std::size_t.
 * - The storage view data(), which in Eigen is a raw pointer.
 * - The mandatory Preserve flag of resize().
 * - The uBLAS text format for streaming: [N](v0,v1,...).
 *
 * The memory layout is a plain T[N] starting at the object address (no vtable, no padding, no over-alignment). Variable
 * component access, DataTypeTraits contiguity and the MPI buffers rely on it, hence Eigen::DontAlign (pinned down by
 * DenseBackendArray1dLayout in test_dense_backend_contract.cpp).
 * @note The indices and the sizes are checked by Eigen (eigen_assert), only when NDEBUG is not defined.
 * @tparam T Scalar type stored in the vector.
 * @tparam N Fixed number of entries.
 */
template<class T, std::size_t N>
class array_1d : public Eigen::Matrix<T, static_cast<int>(N), 1, Eigen::ColMajor | Eigen::DontAlign>
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of array_1d
    KRATOS_CLASS_POINTER_DEFINITION(array_1d);

    /// Plain Eigen vector type this class derives from. Fixed-size column vector of N entries of T, column-major and
    /// without over-alignment (DontAlign).
    using BaseType = Eigen::Matrix<T, static_cast<int>(N), 1, Eigen::ColMajor | Eigen::DontAlign>;

    /// Unsigned type used for sizes and indices. Alias of std::size_t, as in the uBLAS implementation.
    using size_type = std::size_t;

    /// Signed type used for differences between positions. Alias of std::ptrdiff_t.
    using difference_type = std::ptrdiff_t;

    /// Plain array with the same type and number of entries. Alias of std::array<T, N>, as in the uBLAS implementation.
    using array_type = std::array<T, N>;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     * @details As in the uBLAS implementation the values are NOT initialized.
     */
    array_1d() = default;

    /**
     * @brief Constructors of the Eigen base class
     * @details The most used ones are:
     * - array_1d(N): N entries, NOT initialized. The argument must be the fixed size.
     * - array_1d{v0, v1, ...}: one value per entry.
     * - array_1d(rExpression): evaluates an Eigen expression with N entries, e.g. ZeroVector(N). The entries are
     *   converted when the arithmetic types are different.
     *
     * There is no constructor with a size and a value: use ScalarVector(N, Value) or ZeroVector(N) instead.
     * @warning Eigen takes the arguments as the values of the entries when there are as many arguments as entries:
     * array_1d<T, 2>(2, v) contains (2, v), and array_1d<T, 1>(n) contains (n).
     */
    using BaseType::BaseType;

    ///@}
    ///@name Operators
    ///@{

    /**
     * @brief Assignment operators of the Eigen base class
     * @details The right-hand side is any Eigen expression with N entries. The entries are converted when the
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
     * @details The size is fixed: the given one must be N, which Eigen checks in debug, and the call has no
     * effect. They are implemented in includes/eigen_plainobjectbase_plugin.h and only exist so that the same code
     * works with dynamic and fixed sizes.
     * @warning The entries are kept also when Preserve is false, whereas the uBLAS implementation sets them to zero.
     * Set them explicitly where it is needed.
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
     * @details Always N, known at compile time. Unsigned, so the comparisons and loops against std::size_t counters
     * stay warning-free (Eigen's own size() is signed).
     * @return Number of entries, always N.
     */
    constexpr std::size_t size() const { return N; }

    /**
     * @brief Contiguous storage view of the entries
     * @details Provides the uBLAS data() surface (begin()/end() are raw pointers, size(), operator[]). It hides the
     * data() of Eigen, which returns a raw pointer and is still available as BaseType::data().
     * @return Storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<T> data() { return {BaseType::data(), N}; }

    /**
     * @brief Contiguous read-only storage view of the entries
     * @details Const version of data(): the view refers to const entries.
     * @return Read-only storage view of the entries: pointer to the first one and number of entries.
     */
    Kratos::span<const T> data() const { return {BaseType::data(), N}; }

    ///@}
}; // Class array_1d

///@}
///@name Input and output
///@{

/**
 * @brief Output stream operator
 * @details Reproduces the uBLAS text format [N](v0,v1,...), which does not depend on the backend. This exact-type
 * overload wins over the one of Eigen, which prints one entry per line.
 * @tparam T Scalar type stored in the vector.
 * @tparam N Fixed number of entries.
 * @param rOStream Stream to write to.
 * @param rArray Vector to write.
 * @return Reference to the stream.
 */
template<class T, std::size_t N>
inline std::ostream& operator<<(std::ostream& rOStream, const array_1d<T, N>& rArray)
{
    rOStream << '[' << N << "](";
    for (std::size_t i = 0; i < N; ++i) {
        if (i > 0) {
            rOStream << ',';
        }
        rOStream << rArray[i];
    }
    rOStream << ')';
    return rOStream;
}

///@}

}  // namespace Kratos.
