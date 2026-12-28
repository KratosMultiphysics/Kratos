from typing import Optional
import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.controls.cvar_control import CVaRControl
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.response_function import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem_utilities import OptimizationComponentFactory
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.cvar_utilities import (
    NormalizeScenarioWeights,
    ComputeExactSampleVaRAndCVaR,
    EvaluateCVaRAndWeights,
    ComputeCVaRDiagnostics,
    AccumulateCVaRGradients,
)
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import ResolveMaskNames
from KratosMultiphysics.SystemIdentificationApplication.utilities.spatial_random_field_utilities import EvaluateSAAConvergence


def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ResponseFunction:
    """Create a MaskCVaRResponse instance from Kratos parameters."""
    if not parameters.Has("name"):
        raise RuntimeError(f"MaskCVaRResponse instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"MaskCVaRResponse instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return MaskCVaRResponse(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)


class MaskCVaRResponse(ResponseFunction):
    """Sensor-mask CVaR response instantiating child responses from a response_template."""

    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> None:
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "cvar_control_name"        : "",
            "confidence_level"         : 0.90,
            "smoothing_lambda"         : 0.01,
            "tail"                     : "upper",
            "auto_initialize_threshold": true,
            "sensor_group_name"        : "",
            "sensor_mask_names"        : [],
            "scenario_weights"         : [],
            "echo_level"               : 0,
            "response_template"        : {
                "type"    : "",
                "module"  : "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {}
            }
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)
        parameters["response_template"].ValidateAndAssignDefaults(default_settings["response_template"])

        self.model = model
        self.optimization_problem = optimization_problem
        self.cvar_control_name = parameters["cvar_control_name"].GetString()
        self.confidence_level = parameters["confidence_level"].GetDouble()
        self.smoothing_lambda = parameters["smoothing_lambda"].GetDouble()
        self.tail = parameters["tail"].GetString()
        self.auto_initialize_threshold = parameters["auto_initialize_threshold"].GetBool()
        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.sensor_mask_names = list(parameters["sensor_mask_names"].GetStringArray())
        self.raw_scenario_weights = list(parameters["scenario_weights"].GetVector())
        self.echo_level = parameters["echo_level"].GetInt()
        self.response_template = parameters["response_template"]

        if self.cvar_control_name == "":
            raise RuntimeError("MaskCVaRResponse requires a non-empty \"cvar_control_name\".")
        if not (0.0 < self.confidence_level < 1.0):
            raise RuntimeError(f"\"confidence_level\" must be strictly between 0 and 1 [ confidence_level = {self.confidence_level} ].")
        if self.smoothing_lambda < 0.0:
            raise RuntimeError(f"\"smoothing_lambda\" must be non-negative [ smoothing_lambda = {self.smoothing_lambda} ].")
        if self.tail not in ["upper", "lower"]:
            raise RuntimeError(f"Unsupported \"tail\" = \"{self.tail}\". Supported: \"upper\", \"lower\".")
        if self.response_template["type"].GetString() == "":
            raise RuntimeError("MaskCVaRResponse requires a non-empty \"type\" inside \"response_template\".")

        self.cvar_control: CVaRControl = self.optimization_problem.GetControl(self.cvar_control_name)
        if not isinstance(self.cvar_control, CVaRControl):
            raise RuntimeError(f"Control \"{self.cvar_control_name}\" must be an instance of CVaRControl.")

        self.sub_responses: 'list[ResponseFunction]' = []
        self.resolved_mask_names: 'list[str]' = []
        self.scenario_weights = numpy.array([1.0], dtype=numpy.float64)
        self.model_part: Optional[Kratos.ModelPart] = None
        self.cvar_variable: Optional[SupportedSensitivityFieldVariableTypes] = None
        self.cvar_container = None
        self._last_scenario_values = numpy.empty(0, dtype=numpy.float64)
        self._last_gamma = numpy.empty(0, dtype=numpy.float64)
        self._last_dF_dalpha = 0.0
        self._cvar_diagnostics: 'dict[str, float]' = {}
        self._saa_diagnostics: 'dict[str, float]' = {}

    def GetCVaRDiagnostics(self) -> 'dict[str, float]':
        return dict(self._cvar_diagnostics)

    def GetSAADiagnostics(self) -> 'dict[str, float]':
        return dict(self._saa_diagnostics)

    def GetImplementedPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        variables_list: 'list[SupportedSensitivityFieldVariableTypes]' = []
        if len(self.sub_responses) == 0:
            variables_list.append(KratosSI.SENSOR_STATUS)
        else:
            for sub_response in self.sub_responses:
                for phys_var in sub_response.GetImplementedPhysicalKratosVariables():
                    if phys_var not in variables_list:
                        variables_list.append(phys_var)
        for cvar_var in self.cvar_control.GetPhysicalKratosVariables():
            if cvar_var not in variables_list:
                variables_list.append(cvar_var)
        return variables_list

    def GetChildResponses(self) -> 'list[ResponseFunction]':
        return list(self.sub_responses)

    def Initialize(self) -> None:
        cvar_vars = self.cvar_control.GetPhysicalKratosVariables()
        if len(cvar_vars) != 1:
            raise RuntimeError(f"CVaRControl \"{self.cvar_control_name}\" must expose exactly 1 physical variable.")
        self.cvar_variable = cvar_vars[0]
        self.cvar_container = self.cvar_control.GetEmptyField().GetContainer()
        if len(self.cvar_container) != 1:
            raise RuntimeError(f"CVaRControl \"{self.cvar_control_name}\" container must have size 1.")

        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        self.resolved_mask_names = ResolveMaskNames(sensor_group_data, self.sensor_mask_names)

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

        self.scenario_weights = NormalizeScenarioWeights(self.raw_scenario_weights, len(self.sub_responses))

        influencing_model_part_names = [sub_resp.GetInfluencingModelPart().FullName() for sub_resp in self.sub_responses]
        model_part_operation = ModelPartOperation(
            self.model, ModelPartOperation.OperationType.UNION, f"response_{self.GetName()}", influencing_model_part_names, False
        )
        self.model_part = model_part_operation.GetModelPart()

        if self.auto_initialize_threshold:
            init_values = numpy.array([sub_resp.CalculateValue() for sub_resp in self.sub_responses], dtype=numpy.float64)
            init_var, _ = ComputeExactSampleVaRAndCVaR(init_values, self.scenario_weights, self.confidence_level, self.tail)
            init_field = self.cvar_control.GetEmptyField()
            init_field.data[0] = init_var
            self.cvar_control.Update(init_field)

    def Check(self) -> None:
        for sub_response in self.sub_responses:
            sub_response.Check()

    def Finalize(self) -> None:
        for sub_response in self.sub_responses:
            sub_response.Finalize()

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        if self.model_part is None:
            raise RuntimeError("Please call MaskCVaRResponse::Initialize first.")
        return self.model_part

    def CalculateValue(self) -> float:
        self._last_scenario_values = numpy.array(
            [sub_response.CalculateValue() for sub_response in self.sub_responses],
            dtype=numpy.float64
        )
        alpha = float(self.cvar_control.GetControlField().data[0])
        value, gamma, dF_dalpha, tail_mass = EvaluateCVaRAndWeights(
            self._last_scenario_values, self.scenario_weights, alpha, self.confidence_level, self.smoothing_lambda, self.tail
        )

        self._last_gamma = gamma
        self._last_dF_dalpha = dF_dalpha

        self._cvar_diagnostics = ComputeCVaRDiagnostics(
            self._last_scenario_values, self.scenario_weights, alpha, self.confidence_level, dF_dalpha, tail_mass, self.tail
        )
        self._saa_diagnostics = EvaluateSAAConvergence(
            self._last_scenario_values, scenario_weights=self.scenario_weights
        )
        self._RecordDiagnostics(self._cvar_diagnostics)
        self._RecordDiagnostics(self._saa_diagnostics)
        return float(value)

    def CalculateGradient(self, physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        sensor_status_grads = AccumulateCVaRGradients(
            self.sub_responses,
            self._last_gamma,
            self._last_dF_dalpha,
            self.cvar_variable,
            self.cvar_container,
            physical_variable_gradient_map,
            self.optimization_problem,
            extra_capture_variable=KratosSI.SENSOR_STATUS,
        )

        if self._last_scenario_values.size == len(self.sub_responses) and len(sensor_status_grads) == len(self.sub_responses):
            self._saa_diagnostics = EvaluateSAAConvergence(
                self._last_scenario_values,
                scenario_gradients=numpy.array(sensor_status_grads, dtype=numpy.float64),
                scenario_weights=self.scenario_weights
            )
            self._RecordDiagnostics(self._saa_diagnostics)

    def _RecordDiagnostics(self, diagnostics: 'dict[str, float]') -> None:
        if self in self.optimization_problem.GetListOfResponses():
            data_view = ComponentDataView(self, self.optimization_problem)
            if not data_view.HasDataBuffer():
                data_view.SetDataBuffer(1)
            buffered = data_view.GetBufferedData()
            for key, val in diagnostics.items():
                buffered.SetValue(key, float(val), overwrite=True)

    def __str__(self) -> str:
        return f"Response [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName()}]"
