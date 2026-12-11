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
//                   Wijtze Pieter Kikstra
//

#include <algorithm> // for std::find_if
#include <cmath>     // for std::abs
#include <numbers>

#include "custom_constitutive/p_q_theta.hpp"

namespace Kratos::Geo
{

PQTheta::PQTheta(double P, double Q, double Theta) : PQTheta{MakeVector(P, Q, Theta)} {}

PQTheta::PQTheta(const InternalVectorType& rValues) : mValues{rValues} { CheckValues(); }

const PQTheta::InternalVectorType& PQTheta::Values() const noexcept { return mValues; }

double PQTheta::P() const noexcept { return mValues[0]; }

double PQTheta::Q() const noexcept { return mValues[1]; }

double PQTheta::Theta() const noexcept { return mValues[2]; }

PQTheta::InternalVectorType PQTheta::MakeVector(double P, double Q, double Theta)
{
    InternalVectorType result;
    result[0] = P;
    result[1] = Q;
    result[2] = Theta;
    return result;
}

void PQTheta::CheckValues() const
{
    KRATOS_ERROR_IF(mValues[1] < 0.0) << "Invalid PQTheta: Q = " << mValues[1] << " is negative.\n";
    KRATOS_ERROR_IF(std::abs(mValues[2]) > std::numbers::pi / 6.0)
        << "Invalid PQTheta: Theta = " << mValues[2] << " is out of the range [-pi/6, pi/6].\n";
    auto first_non_finite =
        std::find_if(mValues.begin(), mValues.end(), [](auto value) { return !std::isfinite(value); });
    KRATOS_ERROR_IF(first_non_finite != mValues.end())
        << "Invalid PQTheta: at least one value is non-finite: " << *first_non_finite << std::endl;
    KRATOS_ERROR_IF(mValues[1] < 0.0) << "Invalid PQTheta: Q = " << mValues[1] << " is negative." << std::endl;
    constexpr auto relative_tolerance = 1.0e-12;
    KRATOS_ERROR_IF(std::abs(mValues[2]) > (1.0 + relative_tolerance) * std::numbers::pi / 6.0)
        << "Invalid PQTheta: Theta = " << mValues[2] << " is out of the range [-pi/6, pi/6]." << std::endl;
}

} // namespace Kratos::Geo