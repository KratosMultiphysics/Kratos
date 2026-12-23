// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt

#include "custom_processes/assign_line_load_to_conditions_process.h"
#include "custom_conditions/line_load_condition.h"
#include "structural_mechanics_application_variables.h"
#include "utilities/integration_utilities.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{

AssignLineLoadToConditionsProcess::AssignLineLoadToConditionsProcess(
    ModelPart& rModelPart,
    Parameters Settings)
    : mrModelPart(rModelPart), mInterval(Settings)
{
    KRATOS_TRY

    const Parameters defaults(R"({
        "model_part_name" : "",
        "variable_name"   : "LINE_LOAD",
        "interval"        : [0.0, 1e30],
        "value"           : [],
        "local_axes"      : {}
    })");
    Settings.ValidateAndAssignDefaults(defaults);
    KRATOS_ERROR_IF(Settings["variable_name"].GetString() != "LINE_LOAD")
        << "AssignLineLoadToConditionsProcess only supports LINE_LOAD." << std::endl;

    const auto values = Settings["value"];
    KRATOS_ERROR_IF(values.size() != 3) << "Expected three components for LINE_LOAD." << std::endl;
    for (IndexType i = 0; i < 3; ++i) {
        if (values[i].IsNumber()) {
            mConstantLoad[i] = values[i].GetDouble();
        } else if (values[i].IsString()) {
            mFunctions[i].emplace(values[i].GetString(), Settings["local_axes"]);
        } else {
            KRATOS_ERROR << "Expected a number or an expression for LINE_LOAD component " << i << std::endl;
        }
    }

    KRATOS_CATCH("")
}

void AssignLineLoadToConditionsProcess::ExecuteInitializeSolutionStep()
{
    KRATOS_TRY

    const double time = mrModelPart.GetProcessInfo()[TIME];
    if (!mInterval.IsInInterval(time)) {
        return;
    }

    // Expression evaluation updates the parser's arguments, so each thread needs its own copy.
    block_for_each(mrModelPart.Conditions(), mFunctions, [&](Condition& rCondition, auto& rFunctions) {
        KRATOS_ERROR_IF_NOT(dynamic_cast<LineLoadCondition<2>*>(&rCondition) ||
                            dynamic_cast<LineLoadCondition<3>*>(&rCondition))
            << "Expected a line load condition, got " << rCondition.Info() << std::endl;

        const auto& r_geometry = rCondition.GetGeometry();
        // Match the quadrature used by LineLoadCondition::CalculateAll.
        const auto method = IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(r_geometry);
        const auto& r_shape_functions = r_geometry.ShapeFunctionsValues(method);
        const auto number_of_points = r_shape_functions.size1();
        auto& r_loads = rCondition.Emplace(LINE_LOADS_VECTOR);
        if (r_loads.size() != 3 * number_of_points) {
            r_loads.resize(3 * number_of_points, false);
        }
        for (IndexType g = 0; g < number_of_points; ++g) {
            array_1d<double, 3> x = ZeroVector(3);
            array_1d<double, 3> x0 = ZeroVector(3);
            for (IndexType i = 0; i < r_geometry.size(); ++i) {
                noalias(x) += r_shape_functions(g, i) * r_geometry[i].Coordinates();
                noalias(x0) += r_shape_functions(g, i) * r_geometry[i].GetInitialPosition().Coordinates();
            }
            for (IndexType d = 0; d < 3; ++d) {
                double value = mConstantLoad[d];
                if (rFunctions[d]) {
                    auto& r_function = *rFunctions[d];
                    value = r_function.UseLocalSystem()
                        ? r_function.RotateAndCallFunction(x[0], x[1], x[2], time, x0[0], x0[1], x0[2])
                        : r_function.CallFunction(x[0], x[1], x[2], time, x0[0], x0[1], x0[2]);
                }
                r_loads[3 * g + d] = value;
            }
        }
    });

    KRATOS_CATCH("")
}

} // namespace Kratos
