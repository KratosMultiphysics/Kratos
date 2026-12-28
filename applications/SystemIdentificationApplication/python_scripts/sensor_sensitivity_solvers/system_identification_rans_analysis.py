import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
import KratosMultiphysics.RANSApplication as KratosRANS

from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.helper_utilities import WorkFolderScope
from KratosMultiphysics.RANSApplication.adjoint_rans_solver import AdjointRANSSolver
from KratosMultiphysics.RANSApplication.adjoint_rans_analysis import AdjointRANSAnalysis
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import CreateSensors
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.SystemIdentificationApplication.sensor_sensitivity_solvers.response_sensitivity_analysis import ResponseSensitivityAnalysis

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
    return SystemIdentificationRANSAnalysis(model, parameters["settings"], optimization_problem)

class SensorSensitivityAdjointRANSSolver(AdjointRANSSolver):
    def __init__(self, model, custom_settings, sensor_group_name: str, p_coefficient: float, list_of_sensors: 'list[KratosSI.Sensors.Sensor]'):
        self.sensor_group_name = sensor_group_name
        self.p_coefficient = p_coefficient
        self.list_of_sensors = list_of_sensors
        super().__init__(model, custom_settings)

    def Initialize(self):
        measurement_residual = self.GetResponseFunction()
        domain_model_part = self.GetComputingModelPart()
        sensor_model_part = self.model.CreateModelPart(self.sensor_group_name)
        temp_list_of_sensors = CreateSensors(sensor_model_part, domain_model_part, [sensor.GetSensorParameters() for sensor in self.list_of_sensors])

        for i, sensor in enumerate(temp_list_of_sensors):
            sensor.GetNode().SetValue(KratosSI.SENSOR_MEASURED_VALUE, self.list_of_sensors[i].GetNode().GetValue(KratosSI.SENSOR_MEASURED_VALUE))
            sensor.GetNode().SetValue(KratosSI.SENSOR_NORMALIZATION_FACTOR, self.list_of_sensors[i].GetNode().GetValue(KratosSI.SENSOR_NORMALIZATION_FACTOR))
            measurement_residual.AddSensor(sensor)

        super().Initialize()
        measurement_residual.CalculateValue(domain_model_part)

    def _CreateResponseFunction(self) -> Kratos.AdjointResponseFunction:
        return KratosSI.Responses.MeasurementResidualResponseFunction(self.p_coefficient)

    def SolveSolutionStep(self):
        super().SolveSolutionStep()

class SensorSensitivityAdjointRansAnalysis(AdjointRANSAnalysis):
    def __init__(self, model, parameters, sensor_group_name: str, p_coefficient: float, list_of_sensors: 'list[KratosSI.Sensors.Sensor]'):
        self.sensor_group_name = sensor_group_name
        self.p_coefficient = p_coefficient
        self.list_of_sensors = list_of_sensors
        super().__init__(model, parameters)

    def _CreateSolver(self):
        return SensorSensitivityAdjointRANSSolver(self.model, self.project_parameters["solver_settings"], self.sensor_group_name, self.p_coefficient, self.list_of_sensors)

class SystemIdentificationRANSAnalysis(ResponseSensitivityAnalysis):
    def __init__(self, model: Kratos.Model, settings: Kratos.Parameters, optimization_problem: OptimizationProblem, p_coefficient: float):
        default_settings = Kratos.Parameters("""{
            "execution_policy_name"               : "",
            "adjoint_project_parameters_file_name": "",
            "add_inlet_k_omega_chain_rule"        : false
        }""")

        self.model = model
        self.optimization_problem = optimization_problem
        self.p_coefficient = p_coefficient

        settings.ValidateAndAssignDefaults(default_settings)

        self.execution_policy = self.optimization_problem.GetExecutionPolicy(settings["execution_policy_name"].GetString())
        self.adjoint_project_parameters_file_name = settings["adjoint_project_parameters_file_name"].GetString()
        self.add_inlet_k_omega_chain_rule = settings["add_inlet_k_omega_chain_rule"].GetBool()

        self.analysis = None
        self.sensor_group_name = ""
        self.list_of_sensors: 'list[KratosSI.Sensors.Sensor]' = []

    def Initialize(self):
        pass

    def Finalize(self):
        pass

    def SetSensors(self, sensor_group_name: str, list_of_sensors: 'list[KratosSI.Sensors.Sensor]') -> None:
        self.sensor_group_name = sensor_group_name
        self.list_of_sensors = list_of_sensors

    def CalculateGradient(self, _: Kratos.AdjointResponseFunction) -> None:
        with WorkFolderScope(self.execution_policy.GetPath()):
            model = Kratos.Model()
            with open(self.adjoint_project_parameters_file_name, "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())

            if self.add_inlet_k_omega_chain_rule:
                # the chain rule needs dJ/dk and dJ/domega on the inlet
                sensitivity_variables = parameters["solver_settings"]["sensitivity_settings"]["nodal_solution_step_sensitivity_variables"]
                names = sensitivity_variables.GetStringArray()
                for name in ["TURBULENT_KINETIC_ENERGY_SENSITIVITY", "TURBULENT_SPECIFIC_ENERGY_DISSIPATION_RATE_SENSITIVITY"]:
                    if name not in names:
                        names.append(name)
                sensitivity_variables.SetStringArray(names)

            self.analysis = SensorSensitivityAdjointRansAnalysis(model, parameters, self.sensor_group_name, self.p_coefficient, self.list_of_sensors)
            self.analysis.Run()

            if self.add_inlet_k_omega_chain_rule:
                self.__AddInletKOmegaChainRule()

    def __GetSensitivityModelPart(self) -> Kratos.ModelPart:
        sub_model_part_name = self.analysis.project_parameters["solver_settings"]["sensitivity_settings"]["sensitivity_model_part_name"].GetString()
        return self.analysis._GetSolver().main_model_part.GetSubModelPart(sub_model_part_name)

    def __AddInletKOmegaChainRule(self) -> None:
        """Adds the effect of the inlet k and omega to VELOCITY_SENSITIVITY on the sensitivity (inlet) model part.

        In the primal, the inlet k and omega follow the inlet velocity u
        (KTurbulentIntensityInletProcess, OmegaTurbulentMixingLengthInletProcess):
            k = 1.5 (I |u|)^2,        omega = sqrt(k) / (C_mu^0.25 L)
        The adjoint holds k and omega fixed on the inlet, so VELOCITY_SENSITIVITY misses the chain term:
            dJ/du = dJ/du|_(k, omega fixed) + dJ/dk dk/du + dJ/domega domega/du
        with
            dk/du     = 3 I^2 u                = 2 k u / |u|^2
            domega/du = omega / (2 k) dk/du    = omega u / |u|^2
        so that
            dJ/du += u (2 k dJ/dk + omega dJ/domega) / |u|^2
        The right-hand forms need only the nodal values, not I, L or C_mu.
        Assumes that both processes act on the sensitivity model part and that k, omega are above the processes' min values.
        """
        for node in self.__GetSensitivityModelPart().Nodes:
            u = node.GetSolutionStepValue(Kratos.VELOCITY)
            u_squared = u[0] ** 2 + u[1] ** 2 + u[2] ** 2
            if u_squared == 0.0:
                continue
            k = node.GetSolutionStepValue(KratosRANS.TURBULENT_KINETIC_ENERGY)
            omega = node.GetSolutionStepValue(KratosRANS.TURBULENT_SPECIFIC_ENERGY_DISSIPATION_RATE)
            dJ_dk = node.GetSolutionStepValue(KratosRANS.TURBULENT_KINETIC_ENERGY_SENSITIVITY)
            dJ_domega = node.GetSolutionStepValue(KratosRANS.TURBULENT_SPECIFIC_ENERGY_DISSIPATION_RATE_SENSITIVITY)

            factor = (2.0 * k * dJ_dk + omega * dJ_domega) / u_squared
            dJ_du = node.GetSolutionStepValue(KratosRANS.VELOCITY_SENSITIVITY)
            node.SetSolutionStepValue(KratosRANS.VELOCITY_SENSITIVITY, dJ_du + u * factor)

    def GetGradient(self, sensitivity_variable: SupportedSensitivityFieldVariableTypes, gradient_tensor_adaptor: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> None:
        model_part = self.__GetSensitivityModelPart()

        if isinstance(gradient_tensor_adaptor.GetContainer(), Kratos.NodesArray):
            temp_ta = Kratos.TensorAdaptors.HistoricalVariableTensorAdaptor(model_part.Nodes, sensitivity_variable)
            temp_ta.CollectData()
            gradient_tensor_adaptor.data[:] = temp_ta.data
        elif isinstance(gradient_tensor_adaptor.GetContainer(), Kratos.ConditionsArray):
            temp_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(model_part.Conditions, sensitivity_variable)
            temp_ta.CollectData()
            gradient_tensor_adaptor.data[:] = temp_ta.data
        elif isinstance(gradient_tensor_adaptor.GetContainer(), Kratos.ElementsArray):
            temp_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(model_part.Elements, sensitivity_variable)
            temp_ta.CollectData()
            gradient_tensor_adaptor.data[:] = temp_ta.data
        else:
            raise RuntimeError(f"Unsupported container type in the tensor adaptor [ tensor adaptor = {gradient_tensor_adaptor} ].")

