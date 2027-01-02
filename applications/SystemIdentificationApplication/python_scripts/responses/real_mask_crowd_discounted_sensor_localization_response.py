from typing import Optional
import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.response_function import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_localization_response import AlphaMethod
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_localization_response import ConstantAlphaMethod
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_localization_response import LinearRampAlphaMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import CrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import CreateCrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetMaskStatusControllers


def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ResponseFunction:
    """Create a RealMaskCrowdDiscountedSensorLocalizationResponse instance from Kratos parameters."""
    if not parameters.Has("name"):
        raise RuntimeError(f"RealMaskCrowdDiscountedSensorLocalizationResponse instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"RealMaskCrowdDiscountedSensorLocalizationResponse instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return RealMaskCrowdDiscountedSensorLocalizationResponse(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)


class RealMaskCrowdDiscountedSensorLocalizationResponse(ResponseFunction):
    """Real-valued-mask sensor localization response with crowd-discounted sensor weighting.

    Discounts each sensor status by nearby active neighbors (D_i = 1 + gamma * sum_{l!=i} K_{il} phi_l,
    tilde_phi_i = phi_i / D_i) before evaluating Boltzmann-aggregated cluster size ratios over real-valued masks.

    Supported JSON settings:
        sensor_group_name, sensor_mask_name, boltzmann_beta, required_number_of_sensors,
        epsilon, alpha_settings, crowding_radius_settings, crowding_factor, kernel_function_type, echo_level.
    """

    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> None:
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "sensor_group_name"          : "",
            "sensor_mask_name"           : "",
            "echo_level"                 : 0,
            "boltzmann_beta"             : 1.0,
            "required_number_of_sensors" : 1.0,
            "epsilon"                    : 0.02,
            "alpha_settings"             : {},
            "crowding_radius_settings"   : {},
            "crowding_factor"            : 1.0,
            "kernel_function_type"       : "linear"
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)

        self.model = model
        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.sensor_mask_name = parameters["sensor_mask_name"].GetString()
        self.echo_level = parameters["echo_level"].GetInt()
        self.boltzmann_beta = parameters["boltzmann_beta"].GetDouble()
        self.required_number_of_sensors = parameters["required_number_of_sensors"].GetDouble()
        self.epsilon = parameters["epsilon"].GetDouble()
        self.crowding_factor = parameters["crowding_factor"].GetDouble()
        self.kernel_function_type = parameters["kernel_function_type"].GetString()

        if self.required_number_of_sensors <= 0.0:
            raise RuntimeError(f"\"required_number_of_sensors\" must be positive [ required_number_of_sensors = {self.required_number_of_sensors} ].")
        if self.epsilon <= 0.0:
            raise RuntimeError(f"\"epsilon\" must be positive [ epsilon = {self.epsilon} ].")
        if self.crowding_factor < 0.0:
            raise RuntimeError(f"\"crowding_factor\" must be non-negative [ crowding_factor = {self.crowding_factor} ].")

        candidate_method = CreateCrowdingRadiusMethod(parameters["crowding_radius_settings"])
        candidate_method.Check(self.crowding_factor)

        unbuffered = ComponentDataView(self.sensor_group_name, optimization_problem).GetUnBufferedData()
        if not unbuffered.HasValue("crowding_radius_method"):
            unbuffered.SetValue("crowding_radius_method", candidate_method)
            self.crowding_radius_method: CrowdingRadiusMethod = candidate_method
        else:
            existing_method = unbuffered.GetValue("crowding_radius_method")
            if existing_method != candidate_method:
                raise RuntimeError(f"Conflicting crowding_radius_settings for sensor_group_name = \"{self.sensor_group_name}\". Only one crowding radius method is allowed per sensor group.")
            self.crowding_radius_method: CrowdingRadiusMethod = existing_method

        alpha_method_dict = {
            "constant": ConstantAlphaMethod,
            "linear_ramp": LinearRampAlphaMethod
        }
        alpha_settings = parameters["alpha_settings"]
        alpha_type = alpha_settings["type"].GetString() if alpha_settings.Has("type") else "constant"
        if alpha_type in alpha_method_dict:
            self.alpha_method: AlphaMethod = alpha_method_dict[alpha_type](model, alpha_settings, optimization_problem)
        else:
            raise RuntimeError(f"Unsupported alpha_settings type = \"{alpha_type}\" provided. Followings are supported:\n\t" + "\n\t".join(list(alpha_method_dict.keys())))

        self.model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"response_{self.GetName()}", [self.sensor_group_name], False)
        self.model_part: Optional[Kratos.ModelPart] = None
        self.optimization_problem = optimization_problem
        self.mask_status: 'Optional[KratosSI.SensorMaskStatus]' = None
        self.distance_matrix: 'Optional[KratosSI.DistanceMatrix]' = None
        self.crowding_radius: 'Optional[Kratos.TensorAdaptors.DoubleTensorAdaptor]' = None
        self.spatial_crowding_kernel: 'Optional[KratosSI.SpatialCrowdingKernel]' = None
        self.utils: 'Optional[KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils]' = None

    def GetImplementedPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [KratosSI.SENSOR_STATUS]

    def Initialize(self) -> None:
        """Bind mask status controller, share/build sensor distance matrix, and initialize C++ utils."""
        self.model_part = self.model_part_operation.GetModelPart()
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)

        for controller in GetMaskStatusControllers(sensor_group_data, self.sensor_mask_name):
            if isinstance(controller, KratosSI.SensorMaskStatus):
                self.mask_status = controller

        if self.mask_status is None:
            raise RuntimeError(f"SensorMaskStatus controller not found for sensor_mask_name = \"{self.sensor_mask_name}\" in sensor_group = \"{self.sensor_group_name}\".")

        if self.mask_status.GetSensorModelPart().NumberOfNodes() == 0:
            raise RuntimeError(f"No sensors found in the sensor group \"{self.sensor_group_name}\".")

        # Reuse shared distance matrix on the sensor group when already computed.
        unbuffered = sensor_group_data.GetUnBufferedData()
        if not unbuffered.HasValue("distance_matrix"):
            self.distance_matrix = KratosSI.DistanceMatrix()
            nodal_positions = Kratos.TensorAdaptors.NodePositionTensorAdaptor(
                self.mask_status.GetSensorModelPart().Nodes,
                Kratos.Configuration.Current
            )
            nodal_positions.CollectData()
            self.distance_matrix.Update(nodal_positions)
            unbuffered.SetValue("distance_matrix", self.distance_matrix)
        else:
            self.distance_matrix = unbuffered.GetValue("distance_matrix")

        # Compute or reuse per-sensor crowding radii on the sensor group.
        if not unbuffered.HasValue("crowding_radius"):
            self.crowding_radius = self.crowding_radius_method.ComputeCrowdingRadius(
                self.mask_status.GetSensorModelPart(),
                self.distance_matrix,
                sensor_group_data
            )
            unbuffered.SetValue("crowding_radius", self.crowding_radius)
            if self.echo_level > 0:
                radii_arr = self.crowding_radius.data
                Kratos.Logger.PrintInfo(
                    "RealMaskCrowdDiscountedSensorLocalizationResponse",
                    f"Computed crowding_radius ({type(self.crowding_radius_method).__name__}): min = {float(np.min(radii_arr))}, max = {float(np.max(radii_arr))}.\n"
                )
        else:
            self.crowding_radius = unbuffered.GetValue("crowding_radius")

        if self.crowding_factor > 0.0 and float(np.max(self.crowding_radius.data)) <= 0.0:
            raise RuntimeError("At least one per-sensor \"crowding_radius\" entry must be positive when \"crowding_factor\" > 0.")

        # Reuse shared spatial crowding kernel on the sensor group when already computed.
        kernel_key = f"spatial_crowding_kernels/{self.kernel_function_type}"
        if not unbuffered.HasValue(kernel_key):
            self.spatial_crowding_kernel = KratosSI.SpatialCrowdingKernel(
                self.distance_matrix,
                self.crowding_radius,
                self.kernel_function_type
            )
            unbuffered.SetValue(kernel_key, self.spatial_crowding_kernel)
        else:
            self.spatial_crowding_kernel = unbuffered.GetValue(kernel_key)

        self.utils = KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils(
            self.mask_status,
            self.spatial_crowding_kernel,
            self.boltzmann_beta,
            self.required_number_of_sensors,
            self.crowding_factor,
            self.epsilon,
            self.echo_level
        )

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        if self.model_part is None:
            raise RuntimeError("Please call RealMaskCrowdDiscountedSensorLocalizationResponse::Initialize first.")
        return self.model_part

    def CalculateValue(self) -> float:
        """Evaluate the real-mask crowd-discounted localization response (also caches sensitivities)."""
        return self.utils.CalculateValue(self.alpha_method.ComputeAlpha())

    def CalculateGradient(self, physical_variable_combined_tensor_adaptor: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        """Populate cached SENSOR_STATUS sensitivities from the last CalculateValue call."""
        for physical_variable, combined_ta in physical_variable_combined_tensor_adaptor.items():
            if physical_variable != KratosSI.SENSOR_STATUS:
                raise RuntimeError(f"Unsupported variable = {physical_variable.Name()}.")

            if len(combined_ta.GetTensorAdaptors()) != 1:
                raise RuntimeError("Currently only supports sensitivities for one model part.")

            if combined_ta.GetTensorAdaptors()[0].GetContainer() != self.mask_status.GetSensorModelPart().Nodes:
                raise RuntimeError("Tensor adaptor container and mask status container mismatch.")

            combined_ta.GetTensorAdaptors()[0].data[:] = self.utils.CalculateGradient(self.alpha_method.ComputeAlpha()).data
            Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(combined_ta, perform_collect_data_recursively=False, copy=False).CollectData()

    def __str__(self) -> str:
        return f"Response [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName()}]"
