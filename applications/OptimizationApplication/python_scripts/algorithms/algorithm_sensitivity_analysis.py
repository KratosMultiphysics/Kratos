from dataclasses import dataclass, field

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.algorithms.algorithm import Algorithm
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import time_decorator
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import OptimizationAlgorithmTimeLogger
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.opt_scaling import CreateScaling, Scaling

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
    return AlgorithmSensitivityAnalysis(model, parameters, optimization_problem)

@dataclass
class DesignVariable:
    variable_name: str
    interval_control_variable: str
    interval_utility: Kratos.IntervalUtility
    model_part: Kratos.ModelPart
    container_type: str
    scaling: Scaling

@dataclass
class Sensitivity:
    response_function: ResponseFunction
    design_variables: list[DesignVariable] = field(default_factory=list)

class AlgorithmSensitivityAnalysis(Algorithm):
    @classmethod
    def GetDefaultParameters(cls):
        return Kratos.Parameters("""{
            "module"            : "KratosMultiphysics.OptimizationApplication.algorithms",
            "type"              : "PLEASE_PROVIDE_AN_ALGORITHM_CLASS_NAME",
            "settings"          : {
                "total_steps"         : 1,
                "sensitivity_settings": [
                    {
                        "response_name"   : "strain_energy",
                        "design_variables": [
                            {
                                "variable_name"        : "SHAPE",
                                "model_part_name"      : "",
                                "container_type"       : "",
                                "interval_control_type": "step",
                                "interval"             : [0, "End"],
                                "scaling"              : {
                                    "type" : "constant",
                                    "value": 1.0
                                }
                            }
                        ]
                    }
                ]
            }
        }""")

    def __init__(self, model:Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        self.model = model
        self.parameters = parameters
        self._optimization_problem = optimization_problem

        parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())

        settings = parameters["settings"]
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters()["settings"])
        self.total_steps = settings["total_steps"].GetInt()

        self.list_of_sensitivities: 'list[Sensitivity]' = []
        for sensitivity_settings in settings["sensitivity_settings"].values():
            sensitivity_settings.ValidateAndAssignDefaults(self.GetDefaultParameters()["settings"]["sensitivity_settings"].values()[0])
            response_function = self._optimization_problem.GetResponse(sensitivity_settings["response_name"].GetString())

            list_of_design_variables: list[DesignVariable] = []
            for design_variable_settings in sensitivity_settings["design_variables"].values():
                design_variable_settings.ValidateAndAssignDefaults(self.GetDefaultParameters()["settings"]["sensitivity_settings"].values()[0]["design_variables"].values()[0])
                design_variable_name = design_variable_settings["variable_name"].GetString()
                interval_control_variable_name = design_variable_settings["interval_control_type"].GetString()
                interval_utility = Kratos.IntervalUtility(design_variable_settings)
                model_part = self.model[design_variable_settings["model_part_name"].GetString()]
                container_type = design_variable_settings["container_type"].GetString()
                scaling = CreateScaling(model_part, design_variable_settings["scaling"], optimization_problem)
                list_of_design_variables.append(DesignVariable(design_variable_name, interval_control_variable_name, interval_utility, model_part, container_type, scaling))

            self.list_of_sensitivities.append(Sensitivity(response_function, list_of_design_variables))

    def GetMinimumBufferSize(self) -> int:
        return 1

    def Check(self) -> None:
        for sensitivity in self.list_of_sensitivities:
            sensitivity.response_function.Check()

    @time_decorator()
    def Initialize(self) -> None:
        for sensitivity in self.list_of_sensitivities:
            sensitivity.response_function.Initialize()

    def Finalize(self) -> None:
        for sensitivity in self.list_of_sensitivities:
            sensitivity.response_function.Finalize()

    @time_decorator()
    def Output(self) -> None:
        for process in self._optimization_problem.GetListOfProcesses("output_processes"):
            if process.IsOutputStep():
                process.PrintOutput()

    @time_decorator()
    def Solve(self) -> bool:
        for _ in range(self.total_steps):
            with OptimizationAlgorithmTimeLogger("AlgorithmSensitivityAnalysis",self._optimization_problem.GetStep()):
                self._InitializeIteration()

                for sensitivity in self.list_of_sensitivities:
                    # get the variables which are in the intervals
                    sensitivity_dict: dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor] = {}
                    scaling_dict: dict[SupportedSensitivityFieldVariableTypes, Scaling] = {}
                    for design_variable in sensitivity.design_variables:
                        if design_variable.interval_control_variable == "time":
                            interval_control_variable_value = sensitivity.response_function.GetInfluencingModelPart().ProcessInfo[Kratos.TIME]
                        elif design_variable.interval_control_variable == "step":
                            interval_control_variable_value = sensitivity.response_function.GetInfluencingModelPart().ProcessInfo[Kratos.STEP]
                        else:
                            raise RuntimeError(f"Unsupported interval control type = \"{design_variable.interval_control_variable}\". Followings are supported:\n\ttime\n\tstep")

                        if design_variable.interval_utility.IsInInterval(interval_control_variable_value):
                            variable = Kratos.KratosGlobals.GetVariable(design_variable.variable_name)
                            if design_variable.container_type == "nodal_historical":
                                ta = Kratos.TensorAdaptors.HistoricalVariableTensorAdaptor(design_variable.model_part.Nodes, variable)
                            elif design_variable.container_type == "nodal_non_historical":
                                ta = Kratos.TensorAdaptors.VariableTensorAdaptor(design_variable.model_part.Nodes, variable)
                            elif design_variable.container_type == "element":
                                ta = Kratos.TensorAdaptors.VariableTensorAdaptor(design_variable.model_part.Elements, variable)
                            elif design_variable.container_type == "condition":
                                ta = Kratos.TensorAdaptors.VariableTensorAdaptor(design_variable.model_part.Conditions, variable)
                            elif design_variable.container_type == "element_properties":
                                if not KratosOA.OptAppModelPartUtils.CheckModelPartStatus(design_variable.model_part, "element_specific_properties_created"):
                                    KratosOA.OptimizationUtils.CreateEntitySpecificPropertiesForContainer(design_variable.model_part, design_variable.model_part.Elements, False)
                                    KratosOA.OptAppModelPartUtils.LogModelPartStatus(design_variable.model_part, "element_specific_properties_created")
                                ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(design_variable.model_part.Elements, variable)
                            elif design_variable.container_type == "condition_properties":
                                if not KratosOA.OptAppModelPartUtils.CheckModelPartStatus(design_variable.model_part, "condition_specific_properties_created"):
                                    KratosOA.OptimizationUtils.CreateEntitySpecificPropertiesForContainer(design_variable.model_part, design_variable.model_part.Elements, False)
                                    KratosOA.OptAppModelPartUtils.LogModelPartStatus(design_variable.model_part, "condition_specific_properties_created")
                                ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(design_variable.model_part.Conditions, variable)
                            else:
                                raise RuntimeError("Unsupported container type.")

                            sensitivity_dict[variable] = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
                            scaling_dict[variable] = design_variable.scaling

                    sensitivity.response_function.CalculateValue()
                    sensitivity.response_function.CalculateGradient(sensitivity_dict)

                    for variable, combined_ta in sensitivity_dict.items():
                        unbuffered_data = ComponentDataView(sensitivity.response_function, self._optimization_problem).GetUnBufferedData()
                        unbuffered_data.SetValue(f"d{sensitivity.response_function.GetName()}_d{variable.Name()}", combined_ta.GetTensorAdaptors()[0], overwrite=True)
                        unbuffered_data.SetValue(f"scaled_d{sensitivity.response_function.GetName()}_d{variable.Name()}", scaling_dict[variable].Scale(combined_ta.GetTensorAdaptors()[0]), overwrite=True)


                self._FinalizeIteration()

                self.Output()

                self._optimization_problem.AdvanceStep()