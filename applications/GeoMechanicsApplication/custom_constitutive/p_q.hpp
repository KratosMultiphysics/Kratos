// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Anne van de Graaf
//

#pragma once

#include "includes/default_interface.h"
#include "includes/exception.h"
#include "includes/kratos_export_api.h"

#include <algorithm>

namespace Kratos::Geo
{

class PQ
{
public:
    static constexpr std::size_t msVectorSize = 2;
    using InternalVectorType                  = BoundedVector<double, msVectorSize>;

    PQ() = default;

    PQ(double P, double Q)
    {
        mValues[0] = P;
        mValues[1] = Q;
    }

    template <typename VectorType>
    explicit PQ(const VectorType& rValues)
    {
        // For some reason, the `std::ranges` versions of the below algorithms don't play nicely
        // with UBlas vector expressions. Therefore, we're using the iterator-style algorithms.
        auto first = std::begin(rValues);
        auto last  = std::end(rValues);
        KRATOS_DEBUG_ERROR_IF(std::distance(first, last) != msVectorSize)
            << "Cannot construct a PQ instance: expected " << msVectorSize << " values, but got "
            << std::distance(first, last) << " value(s)\n";

        std::copy(first, last, mValues.begin());
    }

    [[nodiscard]] const InternalVectorType& Values() const noexcept { return mValues; }

    [[nodiscard]] double P() const noexcept { return mValues[0]; }

    double& P() noexcept { return mValues[0]; }

    [[nodiscard]] double Q() const noexcept { return mValues[1]; }

    double& Q() noexcept { return mValues[1]; }

    template <typename VectorType>
    VectorType CopyTo() const
    {
        auto result = VectorType(msVectorSize);
        std::ranges::copy(mValues, result.begin());
        return result;
    }

    PQ& operator+=(const PQ& rRhs)
    {
        std::ranges::transform(mValues, rRhs.mValues, mValues.begin(), std::plus{});
        return *this;
    }

    friend PQ operator+(PQ Lhs, const PQ& rRhs)
    {
        Lhs += rRhs;
        return Lhs;
    }

private:
    InternalVectorType mValues = ZeroVector{msVectorSize};
};

} // namespace Kratos::Geo