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
//

#pragma once

// System includes
#include <algorithm>
#include <limits>

namespace Kratos
{

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name Global functions
///@{

/// Half-open binary search over the ascending-sorted range [pBegin, pEnd).
/// Returns the relative offset in [0, pEnd - pBegin) if Target is found,
/// otherwise std::numeric_limits<TIndexType>::max().
template<class TIndexType>
inline TIndexType FindInSortedRange(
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

} // namespace Kratos