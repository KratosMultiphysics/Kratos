// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Gennady Markelov
//                   Anne van de Graaf
//

#include "integration_coefficients_calculator.hpp"
#include "includes/node.h"
#include "includes/serializer.h"

namespace Kratos
{

IntegrationCoefficientsCalculator::IntegrationCoefficientsCalculator(std::unique_ptr<IntegrationCoefficientModifier> CoefficientModifier)
    : mCoefficientModifier{std::move(CoefficientModifier)}
{
}

void IntegrationCoefficientsCalculator::save(Serializer& rSerializer) const
{
    rSerializer.save("CoefficientModifier", mCoefficientModifier);
}

void IntegrationCoefficientsCalculator::load(Serializer& rSerializer)
{
    // A full load must recreate the saved modifier type, even when loading into an existing calculator.
    if (!rSerializer.IsDataOnly()) mCoefficientModifier.reset();
    rSerializer.load("CoefficientModifier", mCoefficientModifier);
}

std::unique_ptr<IntegrationCoefficientModifier> IntegrationCoefficientsCalculator::CloneModifier() const
{
    return mCoefficientModifier ? mCoefficientModifier->Clone() : nullptr;
};

} // namespace Kratos