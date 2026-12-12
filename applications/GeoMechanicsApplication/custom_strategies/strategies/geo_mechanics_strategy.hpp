// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License: geo_mechanics_application/license.txt
//

#pragma once

#include "geo_mechanics_application_variables.h"
#include "includes/model_part.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{

template <class TStrategy>
class GeoMechanicsStrategy : public TStrategy
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(GeoMechanicsStrategy);
    using TStrategy::TStrategy;

    void MoveMesh() override
    {
        auto& r_model_part = this->GetModelPart();
        if (!r_model_part.HasNodalSolutionStepVariable(TOTAL_DISPLACEMENT)) {
            TStrategy::MoveMesh();
            return;
        }

        // Totals are committed only after convergence. Add just the trial increment
        // since the last accepted step, even when the stage displacement was reset.
        block_for_each(r_model_part.Nodes(), [](Node& rNode) {
            const array_1d<double, 3> increment = rNode.FastGetSolutionStepValue(DISPLACEMENT) -
                                                  rNode.FastGetSolutionStepValue(DISPLACEMENT, 1);
            noalias(rNode.Coordinates()) = rNode.GetInitialPosition().Coordinates() +
                                           (rNode.FastGetSolutionStepValue(TOTAL_DISPLACEMENT, 1) + increment);
        });
    }
};

} // namespace Kratos
