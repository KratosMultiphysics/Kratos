import KratosMultiphysics as Kratos
from KratosMultiphysics.OptimizationApplication.controls.control import Control
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView


def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> Control:
    """Create a CVaRControl instance from Kratos parameters."""
    if not parameters.Has("name"):
        raise RuntimeError(f"CVaRControl instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"CVaRControl instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return CVaRControl(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)


class CVaRControl(Control):
    """Scalar wrapper control for the auxiliary CVaR threshold (VaR) variable."""

    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> None:
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "design_variable": "CVAR_THRESHOLD",
            "initial_value"  : 0.0
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)

        self.model = model
        self.optimization_problem = optimization_problem

        design_variable_name = parameters["design_variable"].GetString()
        if Kratos.KratosGlobals.GetVariableType(design_variable_name) != "Double":
            raise RuntimeError(f"Unsupported variable \"{design_variable_name}\". Only Double variables are supported.")
        self.design_variable: SupportedSensitivityFieldVariableTypes = Kratos.KratosGlobals.GetVariable(design_variable_name)

        self.cvar_value = parameters["initial_value"].GetDouble()
        self.nodes = Kratos.NodesArray()

    def Initialize(self) -> None:
        """Create the 1-node NodesArray and initialize the threshold field."""
        self.node = Kratos.Node(1, 0.0, 0.0, 0.0)
        self.nodes.append(self.node)

        data_view = ComponentDataView(self, self.optimization_problem)
        if not data_view.HasDataBuffer():
            data_view.SetDataBuffer(1)

        self._UpdateAndOutputFields(0.0)

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [self.design_variable]

    def GetEmptyField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        field = Kratos.TensorAdaptors.VariableTensorAdaptor(self.nodes, self.design_variable)
        field.data[:] = 0.0
        return field

    def GetControlField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        field = self.GetEmptyField()
        field.data[:] = self.cvar_value
        return field

    def MapGradient(self, physical_gradient_variable_container_tensor_adaptor_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleTensorAdaptor]') -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        keys = physical_gradient_variable_container_tensor_adaptor_map.keys()
        if len(keys) != 1 or self.design_variable not in keys:
            raise RuntimeError(f"Required gradient for control \"{self.GetName()}\" w.r.t. {self.design_variable.Name()} not found.")

        physical_gradient = physical_gradient_variable_container_tensor_adaptor_map[self.design_variable]
        if physical_gradient.GetContainer() != self.nodes:
            raise RuntimeError(f"Gradient container mismatch for control \"{self.GetName()}\".")

        return physical_gradient.Clone()

    def Update(self, new_control_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> bool:
        if new_control_field.GetContainer() != self.nodes:
            raise RuntimeError(f"Update container mismatch for control \"{self.GetName()}\".")

        if abs(new_control_field.data[0] - self.cvar_value) > 1e-15:
            self._UpdateAndOutputFields(new_control_field.data[0] - self.cvar_value)
            return True

        return False

    def _UpdateAndOutputFields(self, update: float) -> None:
        self.cvar_value += update
        buffered_data = ComponentDataView(self, self.optimization_problem).GetBufferedData()
        buffered_data.SetValue(f"{self.GetName()}_cvar_threshold", float(self.cvar_value), overwrite=True)

    def __str__(self) -> str:
        return f"Control [type = {self.__class__.__name__}, name = {self.GetName()}, design variable = {self.design_variable.Name()}]"
