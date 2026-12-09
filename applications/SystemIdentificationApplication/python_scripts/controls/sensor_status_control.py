import typing, numpy
import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.controls.control import Control
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import TimeLogger
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.opt_projection import CreateProjection
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetMaskStatusControllers
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import ResolveMaskNames
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetSensors

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> Control:
    if not parameters.Has("name"):
        raise RuntimeError(f"SensorStatusControl instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"SensorStatusControl instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return SensorStatusControl(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)

class SensorStatusControl(Control):
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> None:
        super().__init__(name)

        self.parameters = parameters
        self.model = model
        self.optimization_problem = optimization_problem

        default_settings = Kratos.Parameters("""{
            "sensor_group_name"                  : "",
            "sensor_mask_names"                  : [],
            "output_all_fields"                  : false,
            "control_variable_bounds"            : [-10.0, 10.0],
            "projection_settings"                : {},
            "update_domain_model_parts_with_step": true
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)

        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.sensor_mask_names = list(parameters["sensor_mask_names"].GetStringArray())
        self.output_all_fields = parameters["output_all_fields"].GetBool()
        self.control_variable_bounds = parameters["control_variable_bounds"].GetVector()
        self.update_domain_model_parts_with_step = parameters["update_domain_model_parts_with_step"].GetBool()

        if len(self.control_variable_bounds) != 2:
            raise RuntimeError(f"\"control_variable_bounds\" should only have two values representing (min, max).")

        if self.control_variable_bounds[0] > self.control_variable_bounds[1]:
            raise RuntimeError(f"\"control_variable_bounds\" should be sorted representing (min, max).")

        self.model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"control_{self.GetName()}", [self.sensor_group_name], False)
        self.model_part: 'typing.Optional[Kratos.ModelPart]' = None

        self.domain_model_parts: 'list[Kratos.ModelPart]' = []
        self._resolved_mask_names: 'list[str]' = []

        self.projection = CreateProjection(parameters["projection_settings"], optimization_problem)

    def _ResolveActiveMaskNames(self) -> 'list[str]':
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        return ResolveMaskNames(sensor_group_data, self.sensor_mask_names)

    def Initialize(self) -> None:
        self.model_part = self.model_part_operation.GetModelPart()
        self._resolved_mask_names = self._ResolveActiveMaskNames()

        ComponentDataView(self, self.optimization_problem).SetDataBuffer(1)
        self.un_buffered_data = ComponentDataView(self, self.optimization_problem).GetUnBufferedData()

        self.projection.SetProjectionSpaces(self.control_variable_bounds, [0, 1])

        sensor_status = Kratos.TensorAdaptors.VariableTensorAdaptor(self.model_part.Nodes, KratosSI.SENSOR_STATUS)
        sensor_status.CollectData()

        # project backward the uniform physical control field and assign it to the control field
        self.physical_phi_field = self.projection.ProjectBackward(sensor_status)

        if self.update_domain_model_parts_with_step:
            for sensor in GetSensors(ComponentDataView(self.sensor_group_name, self.optimization_problem)):
                tensor_adaptors_map = sensor.GetTensorAdaptorsMap()
                for mask_name in self._resolved_mask_names:
                    if mask_name in tensor_adaptors_map:
                        current_domain_model_part = Kratos.ModelPartUtils.GetModelPart(self.model, tensor_adaptors_map[mask_name].GetContainer())
                        if current_domain_model_part is not None and current_domain_model_part not in self.domain_model_parts:
                            self.domain_model_parts.append(current_domain_model_part)

        for domain_model_part in self.domain_model_parts:
            domain_model_part.ProcessInfo[Kratos.STEP] = self.optimization_problem.GetStep()

        # now update the physical thickness field
        self._UpdateAndOutputFields(self.GetEmptyField())

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [KratosSI.SENSOR_STATUS]

    def GetEmptyField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        field = Kratos.TensorAdaptors.VariableTensorAdaptor(self.model_part.Nodes, KratosSI.SENSOR_STATUS)
        field.data[:] = 0.0
        return field

    def GetControlField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        return self.physical_phi_field

    def MapGradient(self, physical_gradient_variable_container_tensor_adaptor_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleTensorAdaptor]') -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        keys = physical_gradient_variable_container_tensor_adaptor_map.keys()
        if len(keys) != 1:
            raise RuntimeError(f"Not provided required gradient fields for control \"{self.GetName()}\". Following are the variables:\n\t" + "\n\t".join([k.Name() for k in keys]))
        if KratosSI.SENSOR_STATUS not in keys:
            raise RuntimeError(f"The required gradient for control \"{self.GetName()}\" w.r.t. SENSOR_STATUS not found. Followings are the variables:\n\t" + "\n\t".join([k.Name() for k in keys]))

        # first calculate the sensor status partial sensitivity of the response function
        physical_gradient = physical_gradient_variable_container_tensor_adaptor_map[KratosSI.SENSOR_STATUS]

        # multiply the physical sensitivity field with projection derivatives
        result = physical_gradient.Clone()
        result.data[:] *= self.projection_derivative_field.data[:]
        return result

    def Update(self, new_control_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> bool:
        if new_control_field.GetContainer() != self.GetEmptyField().GetContainer():
            raise RuntimeError(f"Updates for the required element container not found for control \"{self.GetName()}\". [ required model part name: {self.model_part.FullName()} ]")

        update = new_control_field.Clone()
        update.data[:] = new_control_field.data[:] - self.physical_phi_field.data[:]
        if numpy.linalg.norm(update.data) > 1e-15:
            with TimeLogger(self.__class__.__name__, f"Updating {self.GetName()}...", f"Finished updating of {self.GetName()}.", False):
                # now update the physical field
                self._UpdateAndOutputFields(update)

                self.projection.Update()
                return True

        for domain_model_part in self.domain_model_parts:
            domain_model_part.ProcessInfo[Kratos.STEP] = self.optimization_problem.GetStep()

        self.projection.Update()
        return False

    def _UpdateAndOutputFields(self, physical_phi_update: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> None:
        self.physical_phi_field.data[:] += physical_phi_update.data[:]

        # project forward the filtered thickness field
        projected_sensor_field = self.projection.ProjectForward(self.physical_phi_field)

        # now update physical field
        Kratos.TensorAdaptors.VariableTensorAdaptor(projected_sensor_field, KratosSI.SENSOR_STATUS, copy=False).StoreData()

        # now update the sensor status control updaters
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        for mask_name in self._resolved_mask_names:
            for controller in GetMaskStatusControllers(sensor_group_data, mask_name):
                controller.Update()

        # compute and stroe projection derivatives for consistent filtering of the sensitivities
        self.projection_derivative_field = self.projection.ForwardProjectionGradient(self.physical_phi_field)

        # now output the fields
        un_buffered_data = ComponentDataView(self, self.optimization_problem).GetUnBufferedData()
        un_buffered_data.SetValue("sensor_status", projected_sensor_field.Clone(), overwrite=True)
        if self.output_all_fields:
            un_buffered_data.SetValue("sensor_status_physical_phi", self.physical_phi_field.Clone(), overwrite=True)
            un_buffered_data.SetValue("sensor_status_physical_phi_update", physical_phi_update.Clone(), overwrite=True)
            un_buffered_data.SetValue("sensor_status_projection_derivative", self.projection_derivative_field.Clone(), overwrite=True)
