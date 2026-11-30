from typing import Optional

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, _) -> ResponseFunction:
    if not parameters.Has("name"):
        raise RuntimeError(f"DummyXYZResponseFunction instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"DummyXYZResponseFunction instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")

    return DummyXYZResponseFunction(parameters["name"].GetString(), model, parameters["settings"])

class DummyXYZResponseFunction(ResponseFunction):
    """Dummy shape response for investigating shape controls.

    With d = direction / |direction| (normalized to norm 1) and s = scaling:

    value    : f(x) = s * sum_i d . x_i    (sum over all nodes i of the evaluated model part)
    gradient : df/dx_i = s * d             for every node i of the evaluated model part.

    So the sensitivity w.r.t. SHAPE is a uniform vector of length |s| pointing along d on the whole model part.
    A steepest-descent step of size t therefore moves the whole model part by -t * s * d
    (before the control maps/filters it onto the design variables and back).
    """
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters):
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "evaluated_model_part_names" : [
                "PLEASE_PROVIDE_A_MODEL_PART_NAME"
            ],
            "direction" : [0.0, 0.0, 1.0],
            "scaling"   : 1.0
        }""")
        parameters.ValidateAndAssignDefaults(default_settings)

        self.model = model

        evaluated_model_part_names = parameters["evaluated_model_part_names"].GetStringArray()
        if len(evaluated_model_part_names) == 0:
            raise RuntimeError(f"No model parts were provided for DummyXYZResponseFunction. [ response name = \"{self.GetName()}\"]")

        direction = parameters["direction"].GetVector()
        if len(direction) != 3:
            raise RuntimeError(f"\"direction\" must have exactly 3 components. [ provided direction = {direction} ]")
        norm = (direction[0] ** 2 + direction[1] ** 2 + direction[2] ** 2) ** 0.5
        if norm < 1e-16:
            raise RuntimeError(f"\"direction\" must be a non-zero vector. [ provided direction = {direction} ]")

        self.scaling = parameters["scaling"].GetDouble()

        # direction is normalized to norm 1, the scaling factor is applied on top of it.
        self.direction = Kratos.Array3([direction[0] / norm, direction[1] / norm, direction[2] / norm])
        self.scaled_direction = self.scaling * self.direction

        self.model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"response_{self.GetName()}", evaluated_model_part_names, False)
        self.model_part: Optional[Kratos.ModelPart] = None

    def GetImplementedPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [KratosOA.SHAPE]

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        if self.model_part is None:
            raise RuntimeError("Please call DummyXYZResponseFunction::Initialize first.")
        return self.model_part

    def Initialize(self) -> None:
        self.model_part = self.model_part_operation.GetModelPart()

        if self.model_part.GetCommunicator().GlobalNumberOfNodes() == 0:
            raise RuntimeError(f"The provided model part {self.model_part.FullName()} does not contain any nodes.")

    def Check(self) -> None:
        if self.model_part is None:
            raise RuntimeError("Please call DummyXYZResponseFunction::Initialize first.")

    def Finalize(self) -> None:
        pass

    def CalculateValue(self) -> float:
        local_sum = 0.0
        for node in self.model_part.Nodes:
            local_sum += node.X * self.direction[0] + node.Y * self.direction[1] + node.Z * self.direction[2]
        total = self.model_part.GetCommunicator().GetDataCommunicator().SumAll(local_sum)
        return self.scaling * total

    def CalculateGradient(self, physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        for physical_variable, sensitivity_ta in physical_variable_gradient_map.items():
            if physical_variable == KratosOA.SHAPE:
                Kratos.VariableUtils().SetNonHistoricalVariable(Kratos.SHAPE_SENSITIVITY, self.scaled_direction, self.model_part.Nodes)

                for sub_sensitivity_ta in sensitivity_ta.GetTensorAdaptors():
                    if isinstance(sub_sensitivity_ta.GetContainer(), Kratos.NodesArray):
                        Kratos.TensorAdaptors.VariableTensorAdaptor(sub_sensitivity_ta, Kratos.SHAPE_SENSITIVITY, copy=False).CollectData()
                    else:
                        raise RuntimeError(f"Requesting sensitivity w.r.t. SHAPE for a non nodal tensor adaptor. [ Requested container tensor adaptor = {sub_sensitivity_ta} ].")
                sensitivity_ta.CollectData()
            else:
                raise RuntimeError(f"Unsupported sensitivity w.r.t. {physical_variable.Name()} requested. Followings are supported sensitivity variables:\n\tSHAPE")

    def __str__(self) -> str:
        return f"Response [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName() if self.model_part else 'not initialized'}]"
