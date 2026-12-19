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
//

#pragma once

// System includes
#include <algorithm>
#include <type_traits>

// External includes

// Project includes

// Backend-neutral fill helpers, shared by includes/ublas_interface.h and
// includes/eigen_interface.h. They replace the (size, value) constructors,
// which the Eigen backend does not provide.

namespace Kratos
{

///@name Kratos Internals
///@{

namespace Internals
{

/// True for two-index (matrix) containers. Eigen column vectors also expose size1(), so they are excluded explicitly.
template <class TContainerType>
inline constexpr bool IsFillMatrixType =
    requires(TContainerType rContainer) { rContainer.size1(); } &&
    !requires { requires TContainerType::ColsAtCompileTime == 1; };

} // namespace Internals

///@}
///@name Kratos Functions
///@{

/**
 * @brief Set every entry of a dense container to a given value.
 * @details Works for the dense vectors, matrices, bounded types and Kratos::array_1d of either backend. Intended to be
 *          called right after a size-only construction, e.g. Vector a(n); SetValues(a, 0.0);
 * @tparam TContainerType Dense container type.
 * @param rContainer Container whose entries are overwritten.
 * @param rValue Value assigned to every entry.
 */
template <class TContainerType>
void SetValues(
    TContainerType& rContainer,
    const typename TContainerType::value_type& rValue)
{
    if constexpr (requires { rContainer.setConstant(rValue); }) {
        rContainer.setConstant(rValue);
    } else {
        std::fill(rContainer.data().begin(), rContainer.data().end(), rValue);
    }
}

/**
 * @brief Construct a dense vector from its size and set every entry to a given value.
 * @details Intended for declarations which cannot be filled after construction:
 *          const Vector a = CreateFilled<Vector>(n, 1.0);
 *          The arguments follow the order of the constructor being replaced, i.e.
 *          sizes first and value last, so that the size cannot be swapped with the
 *          value by mistake. The size arguments are constrained to integers for the
 *          same reason.
 * @tparam TContainerType Dense vector type.
 * @param Size Size of the resulting vector.
 * @param rValue Value assigned to every entry.
 * @return The filled vector.
 */
template <class TContainerType, class TSize, class TValue,
          std::enable_if_t<std::is_integral_v<std::decay_t<TSize>>, int> = 0>
TContainerType CreateFilled(
    const TSize Size,
    const TValue& rValue)
{
    static_assert(
        !Internals::IsFillMatrixType<TContainerType>,
        "CreateFilled with two arguments expects a vector type. "
        "Matrices need CreateFilled<MatrixType>(size1, size2, value).");

    TContainerType container(Size);
    SetValues(container, rValue);
    return container;
}

/**
 * @brief Construct a dense matrix from its sizes and set every entry to a given value.
 * @details Intended for declarations which cannot be filled after construction:
 *          const Matrix a = CreateFilled<Matrix>(n, m, 1.0);
 * @tparam TContainerType Dense matrix type.
 * @param Size1 Number of rows.
 * @param Size2 Number of columns.
 * @param rValue Value assigned to every entry.
 * @return The filled matrix.
 */
template <class TContainerType, class TSize1, class TSize2, class TValue,
          std::enable_if_t<std::is_integral_v<std::decay_t<TSize1>> &&
                           std::is_integral_v<std::decay_t<TSize2>>, int> = 0>
TContainerType CreateFilled(
    const TSize1 Size1,
    const TSize2 Size2,
    const TValue& rValue)
{
    TContainerType container(Size1, Size2);
    SetValues(container, rValue);
    return container;
}

/**
 * @brief Construct a fixed size container and set every entry to a given value.
 * @details Intended for Kratos::array_1d, whose size is part of its type and whose
 *          size constructor ignores the size argument:
 *          const array_1d<double, 3> a = CreateFilled<array_1d<double, 3>>(1.0);
 *          No size argument is accepted on purpose.
 * @tparam TContainerType Fixed size dense container type.
 * @param rValue Value assigned to every entry.
 * @return The filled container.
 */
template <class TContainerType, class TValue>
TContainerType CreateFilled(const TValue& rValue)
{
    TContainerType container;
    SetValues(container, rValue);
    return container;
}

///@}

} // namespace Kratos
