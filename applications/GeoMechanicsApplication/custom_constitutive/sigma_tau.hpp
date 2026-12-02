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

class SigmaTau
{
public:
    static constexpr std::size_t msVectorSize = 2;
    using InternalVectorType                  = BoundedVector<double, msVectorSize>;

    SigmaTau() = default;

    SigmaTau(double Sigma, double Tau)
    {
        mValues[0] = Sigma;
        mValues[1] = Tau;
    }

    template <typename VectorType>
    explicit SigmaTau(const VectorType& rValues)
    {
        // For some reason, the `std::ranges` versions of the below algorithms don't play nicely
        // with UBlas vector expressions. Therefore, we're using the iterator-style algorithms.
        auto first = std::begin(rValues);
        auto last  = std::end(rValues);
        KRATOS_DEBUG_ERROR_IF(std::distance(first, last) != msVectorSize)
            << "Cannot construct a SigmaTau instance: expected " << msVectorSize
            << " values, but got " << std::distance(first, last) << " value(s)\n";

        std::copy(first, last, mValues.begin());
    }

    [[nodiscard]] const InternalVectorType& Values() const noexcept { return mValues; }

    [[nodiscard]] double Sigma() const noexcept { return mValues[0]; }

    double& Sigma() noexcept { return mValues[0]; }

    [[nodiscard]] double Tau() const noexcept { return mValues[1]; }

    double& Tau() noexcept { return mValues[1]; }

    template <typename VectorType>
    VectorType CopyTo() const
    {
        auto result = VectorType(msVectorSize);
        std::ranges::copy(mValues, result.begin());
        return result;
    }

    SigmaTau& operator+=(const SigmaTau& rRhs)
    {
        std::ranges::transform(mValues, rRhs.mValues, mValues.begin(), std::plus{});
        return *this;
    }

    friend SigmaTau operator+(SigmaTau Lhs, const SigmaTau& rRhs)
    {
        Lhs += rRhs;
        return Lhs;
    }

private:
    InternalVectorType mValues = ZeroVector{msVectorSize};
};

} // namespace Kratos::Geo
