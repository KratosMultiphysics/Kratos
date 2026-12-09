from typing import Optional
import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.response_function import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem_utilities import OptimizationComponentFactory
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import ResolveMaskNames
from KratosMultiphysics.SystemIdentificationApplication.utilities.spatial_random_field_utilities import EvaluateSAAConvergence


def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ResponseFunction:
    if not parameters.Has("name"):
        raise RuntimeError(f"MaskAggregationResponse instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"MaskAggregationResponse instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return MaskAggregationResponse(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)


class MaskAggregationResponse(ResponseFunction):
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "sensor_group_name" : "",
            "sensor_mask_names" : [],
            "scenario_weights"  : [],
            "aggregation_method": "weighted_sum",
            "boltzmann_beta"    : 10.0,
            "echo_level"        : 0,
            "response_template" : {
                "type"    : "",
                "module"  : "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {}
            }
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)
        parameters["response_template"].ValidateAndAssignDefaults(default_settings["response_template"])

        self.model = model
        self.optimization_problem = optimization_problem
        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.sensor_mask_names = list(parameters["sensor_mask_names"].GetStringArray())
        self.raw_scenario_weights = list(parameters["scenario_weights"].GetVector())
        self.aggregation_method = parameters["aggregation_method"].GetString()
        self.boltzmann_beta = parameters["boltzmann_beta"].GetDouble()
        self.echo_level = parameters["echo_level"].GetInt()
        self.response_template = parameters["response_template"]

        if self.aggregation_method not in ["weighted_sum", "boltzmann"]:
            raise RuntimeError(
                f"Unsupported aggregation_method = \"{self.aggregation_method}\". "
                f"Supported: \"weighted_sum\", \"boltzmann\"."
            )
        if self.response_template["type"].GetString() == "":
            raise RuntimeError("MaskAggregationResponse requires a non-empty \"type\" inside \"response_template\".")

        self.boltzmann_operator = (
            KratosOA.BoltzmannOperator(self.boltzmann_beta)
            if self.aggregation_method == "boltzmann"
            else None
        )

        self.sub_responses: 'list[ResponseFunction]' = []
        self.resolved_mask_names: 'list[str]' = []
        self.scenario_weights = numpy.array([1.0], dtype=numpy.float64)
        self.model_part: Optional[Kratos.ModelPart] = None
        self._last_scenario_values = numpy.empty(0, dtype=numpy.float64)
        self._saa_diagnostics: 'dict[str, float]' = {}

    def GetImplementedPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        if len(self.sub_responses) == 0:
            return [KratosSI.SENSOR_STATUS]
        variables_list: 'list[SupportedSensitivityFieldVariableTypes]' = []
        for sub_response in self.sub_responses:
            for var in sub_response.GetImplementedPhysicalKratosVariables():
                if var not in variables_list:
                    variables_list.append(var)
        return variables_list

    def GetSAADiagnostics(self) -> 'dict[str, float]':
        return dict(self._saa_diagnostics)

    def Initialize(self) -> None:
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        self.resolved_mask_names = ResolveMaskNames(sensor_group_data, self.sensor_mask_names)
        n_scenarios = len(self.resolved_mask_names)
        if len(self.raw_scenario_weights) > 0:
            if len(self.raw_scenario_weights) != n_scenarios:
                raise RuntimeError(
                    f"\"scenario_weights\" size ({len(self.raw_scenario_weights)}) does not match scenario count ({n_scenarios})."
                )
            weights = numpy.asarray(self.raw_scenario_weights, dtype=numpy.float64)
            weight_sum = float(numpy.sum(weights))
            if weight_sum <= 0.0:
                raise RuntimeError("Sum of \"scenario_weights\" must be positive.")
            self.scenario_weights = weights / weight_sum
        else:
            self.scenario_weights = numpy.full(n_scenarios, 1.0 / n_scenarios, dtype=numpy.float64)

        self.sub_responses = []
        for mask_name in self.resolved_mask_names:
            child_params = self.response_template.Clone()
            child_name = f"{self.GetName()}_{mask_name}"
            if child_params.Has("name"):
                child_params["name"].SetString(child_name)
            else:
                child_params.AddString("name", child_name)

            child_settings = child_params["settings"]
            if not child_settings.Has("sensor_group_name") or child_settings["sensor_group_name"].GetString() == "":
                if child_settings.Has("sensor_group_name"):
                    child_settings["sensor_group_name"].SetString(self.sensor_group_name)
                else:
                    child_settings.AddString("sensor_group_name", self.sensor_group_name)

            if child_settings.Has("sensor_mask_name"):
                child_settings["sensor_mask_name"].SetString(mask_name)
            else:
                child_settings.AddString("sensor_mask_name", mask_name)

            sub_response: ResponseFunction = OptimizationComponentFactory(self.model, child_params, self.optimization_problem)
            sub_response.Initialize()
            self.sub_responses.append(sub_response)

        influencing_model_part_names = [r.GetInfluencingModelPart().FullName() for r in self.sub_responses]
        model_part_operation = ModelPartOperation(
            self.model, ModelPartOperation.OperationType.UNION, f"response_{self.GetName()}", influencing_model_part_names, False
        )
        self.model_part = model_part_operation.GetModelPart()

    def Check(self) -> None:
        for sub_response in self.sub_responses:
            sub_response.Check()

    def Finalize(self) -> None:
        for sub_response in self.sub_responses:
            sub_response.Finalize()

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        if self.model_part is None:
            raise RuntimeError("Please call MaskAggregationResponse::Initialize first.")
        return self.model_part

    def CalculateValue(self) -> float:
        self._last_scenario_values = numpy.array(
            [sub_response.CalculateValue() for sub_response in self.sub_responses],
            dtype=numpy.float64
        )
        self._saa_diagnostics = EvaluateSAAConvergence(
            self._last_scenario_values,
            scenario_weights=self.scenario_weights
        )

        if self.aggregation_method == "weighted_sum":
            value = self._saa_diagnostics["saa_mean"]
        else:
            self.boltzmann_operator.Update(Kratos.DoubleNDData(self._last_scenario_values, copy=False))
            value = self.boltzmann_operator.CalculateValue()

        self._RecordSAADiagnostics()
        return float(value)

    def CalculateGradient(self, physical_variable_combined_tensor_adaptor: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        if self.aggregation_method == "weighted_sum":
            agg_weights = self.scenario_weights
        else:
            agg_weights = self.boltzmann_operator.CalculateGradient().to_numpy()

        # Zero out target gradients before accumulating weighted child contributions.
        for combined_ta in physical_variable_combined_tensor_adaptor.values():
            combined_ta.data[:] = 0.0
            Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(combined_ta, perform_store_data_recursively=False, copy=False).StoreData()

        sensor_status_grads: 'list[numpy.ndarray]' = []
        for weight, sub_response in zip(agg_weights, self.sub_responses):
            sub_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]' = {}
            sub_vars = sub_response.GetImplementedPhysicalKratosVariables()
            for physical_variable, combined_ta in physical_variable_combined_tensor_adaptor.items():
                if physical_variable in sub_vars:
                    sub_map[physical_variable] = combined_ta.Clone()

            sub_response.CalculateGradient(sub_map)

            for physical_variable, sub_combined_ta in sub_map.items():
                # Child responses may populate sub-adaptors directly without calling CollectData on the combined buffer.
                Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(sub_combined_ta, perform_collect_data_recursively=False, copy=False).CollectData()
                physical_variable_combined_tensor_adaptor[physical_variable].data[:] += float(weight) * sub_combined_ta.data[:]
                if physical_variable == KratosSI.SENSOR_STATUS:
                    sensor_status_grads.append(numpy.array(sub_combined_ta.data[:], dtype=numpy.float64))

        for combined_ta in physical_variable_combined_tensor_adaptor.values():
            Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(combined_ta, perform_store_data_recursively=False, copy=False).StoreData()

        if self._last_scenario_values.size == len(self.sub_responses) and len(sensor_status_grads) == len(self.sub_responses):
            self._saa_diagnostics = EvaluateSAAConvergence(
                self._last_scenario_values,
                scenario_gradients=numpy.array(sensor_status_grads, dtype=numpy.float64),
                scenario_weights=self.scenario_weights
            )
            self._RecordSAADiagnostics()

    def _RecordSAADiagnostics(self) -> None:
        if self in self.optimization_problem.GetListOfResponses():
            data_view = ComponentDataView(self, self.optimization_problem)
            if not data_view.HasDataBuffer():
                data_view.SetDataBuffer(1)
            buffered = data_view.GetBufferedData()
            for key, val in self._saa_diagnostics.items():
                buffered.SetValue(key, float(val), overwrite=True)

    def __str__(self) -> str:
        return f"Response [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName()}]"
