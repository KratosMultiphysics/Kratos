// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt

#pragma once

#include <array>
#include <optional>

#include "includes/model_part.h"
#include "processes/process.h"
#include "utilities/function_parser_utility.h"
#include "utilities/interval_utility.h"

namespace Kratos
{

/**
 * @brief Samples a traction field at the integration points of each line load condition.
 * @details Each component can be a number or an expression in the current coordinates
 * (x,y,z), initial coordinates (X,Y,Z) and time t. The samples are stored on each
 * condition so adjacent edges can prescribe different tractions at a shared node.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) AssignLineLoadToConditionsProcess : public Process
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(AssignLineLoadToConditionsProcess);

    AssignLineLoadToConditionsProcess(ModelPart& rModelPart, Parameters Settings);

    void ExecuteInitializeSolutionStep() override;

private:
    ModelPart& mrModelPart;
    IntervalUtility mInterval;
    array_1d<double, 3> mConstantLoad = ZeroVector(3);
    std::array<std::optional<GenericFunctionUtility>, 3> mFunctions;
};

} // namespace Kratos
