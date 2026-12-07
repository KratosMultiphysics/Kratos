import abc, typing
import KratosMultiphysics as Kratos
from KratosMultiphysics.analysis_stage import AnalysisStage

class SensitivityVariable:
    def __init__(self, variable: 'typing.Union[Kratos.DoubleVariable, Kratos.VectorVariable, Kratos.MatrixVariable]', location: Kratos.Globals.DataLocation, model_part: Kratos.ModelPart, row_index = 0, column_index = 0):
        self.variable = variable
        self.data_location = self.data_location
        self.row_index = row_index
        self.column_index = column_index

class AdjointAnalysisStage(AnalysisStage, abc.ABC):
    @abc.abstractmethod
    def CalculateGradients(self, response_function: Kratos.AdjointResponseFunction, list_of_sensitivity_variables: 'list[SensitivityVariable]') -> 'list[Kratos.TensorAdaptors.DoubleTensorAdaptor]':
        pass
