// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Richard Faasse
//

#pragma once

#include "includes/default_interface.h"
#include "includes/exception.h"
#include "includes/kratos_export_api.h"

#include <algorithm>

namespace Kratos::Geo
{
class PrincipalStresses
{
public:
    enum class AveragingType {
        NO_AVERAGING,
        LOWEST_PRINCIPAL_STRESSES,
        HIGHEST_PRINCIPAL_STRESSES
    };

    static constexpr std::size_t msVectorSize = 3;
    using InternalVectorType                  = BoundedVector<double, msVectorSize>;

    PrincipalStresses() = default;

    PrincipalStresses(double Sigma1, double Sigma2, double Sigma3)
    {
        mValues[0] = Sigma1;
        mValues[1] = Sigma2;
        mValues[2] = Sigma3;
    }

    template <typename VectorType>
    explicit PrincipalStresses(const VectorType& rValues)
    {
        // For some reason, the `std::ranges` versions of the below algorithms don't play nicely
        // with UBlas vector expressions. Therefore, we're using the iterator-style algorithms.
        auto first = std::begin(rValues);
        auto last  = std::end(rValues);
        KRATOS_DEBUG_ERROR_IF(std::distance(first, last) != msVectorSize)
            << "Cannot construct a PrincipalStresses instance: expected " << msVectorSize
            << " values, but got " << std::distance(first, last) << " value(s)\n";

        std::copy(first, last, mValues.begin());
    }

    [[nodiscard]] const InternalVectorType& Values() const noexcept { return mValues; }

    [[nodiscard]] InternalVectorType& Values() noexcept { return mValues; }

    template <typename VectorType>
    VectorType CopyTo() const
    {
        VectorType result(msVectorSize);
        std::ranges::copy(mValues, result.begin());
        return result;
    }

    PrincipalStresses& operator+=(const PrincipalStresses& rRhs)
    {
        std::ranges::transform(mValues, rRhs.mValues, mValues.begin(), std::plus{});
        return *this;
    }

    friend PrincipalStresses operator+(PrincipalStresses Lhs, const PrincipalStresses& rRhs)
    {
        Lhs += rRhs;
        return Lhs;
    }

private:
    InternalVectorType mValues = ZeroVector{msVectorSize};
};
} // namespace Kratos::Geo