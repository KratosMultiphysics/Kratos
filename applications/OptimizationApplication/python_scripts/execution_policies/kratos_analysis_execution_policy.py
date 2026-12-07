from importlib import import_module
from typing import Any
from pathlib import Path

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.analysis_stage import AnalysisStage
from KratosMultiphysics.OptimizationApplication.execution_policies.execution_policy import ExecutionPolicy
from KratosMultiphysics.OptimizationApplication.utilities.helper_utilities import GetClassModuleFromKratos
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ExecutionPolicy:
    if not parameters.Has("name"):
        raise RuntimeError(f"KratosAnalysisExecutionPolicy instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"KratosAnalysisExecutionPolicy instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")

    return KratosAnalysisExecutionPolicy(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)

class KratosAnalysisExecutionPolicy(ExecutionPolicy):
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(name)

        default_settings = Kratos.Parameters("""{
            "model_part_names" : [],
            "analysis_module"  : "KratosMultiphysics",
            "analysis_type"    : "",
            "is_step_analysis" : false,
            "analysis_settings": {},
            "analysis_output_settings": {
                     "nodal_solution_step_data_variables"         : [],
                     "nodal_data_value_variables"                 : [],
                     "element_data_value_variables"               : [],
                     "element_properties_value_variables"         : [],
                     "element_integration_point_value_variables"  : [],
                     "condition_data_value_variables"             : [],
                     "condition_properties_value_variables"       : [],
                     "condition_integration_point_value_variables": []
            }
        }""")
        self.model = model
        self.parameters = parameters
        self.optimization_problem = optimization_problem
        self.parameters.ValidateAndAssignDefaults(default_settings)
        self.parameters["analysis_output_settings"].ValidateAndAssignDefaults(default_settings["analysis_output_settings"])

        analysis_module = parameters["analysis_module"].GetString()
        analysis_type = parameters["analysis_type"].GetString()
        analysis_settings = parameters["analysis_settings"]

        if analysis_module == "KratosMultiphysics":
            analysis_full_module, analysis_type = GetClassModuleFromKratos(analysis_type)
        else:
            analysis_full_module = f"{analysis_module}.{Kratos.StringUtilities.ConvertCamelCaseToSnakeCase(analysis_type)}"

        self.model_parts: 'list[Kratos.ModelPart]' = []
        self.analysis: AnalysisStage = getattr(import_module(analysis_full_module), analysis_type)(self.model, analysis_settings.Clone())
        self.is_step_analysis = parameters["is_step_analysis"].GetBool()

        analysis_output_settings = self.parameters["analysis_output_settings"]
        analysis_output_settings.ValidateAndAssignDefaults(default_settings["analysis_output_settings"])
        self.nodal_solution_step_data_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["nodal_solution_step_data_variables"].GetStringArray())
        self.nodal_data_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["nodal_data_value_variables"].GetStringArray())
        self.element_data_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["element_data_value_variables"].GetStringArray())
        self.element_properties_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["element_properties_value_variables"].GetStringArray())
        self.element_integration_point_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["element_integration_point_value_variables"].GetStringArray())
        self.condition_data_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["condition_data_value_variables"].GetStringArray())
        self.condition_properties_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["condition_properties_value_variables"].GetStringArray())
        self.condition_integration_point_value_variables = KratosAnalysisExecutionPolicy.__GetVariablesList(analysis_output_settings["condition_integration_point_value_variables"].GetStringArray())

    def GetAnalysisModelPart(self):
        return self.analysis._GetSolver().GetComputingModelPart()

    def Initialize(self):
        self.analysis.Initialize()

        # initialize model parts
        self.model_parts = [self.model[model_part_name] for model_part_name in self.parameters["model_part_names"].GetStringArray()]

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        self.analysis.Finalize()

    def Execute(self):
        # first check if the model part is run on a different step or not. If the step is different, then we for sure needs
        # to re-run the analysis.
        run_analysis = False

        current_step = self.optimization_problem.GetStep()
        current_sub_step_info = self.optimization_problem.GetSubStepInfo()
        list_of_steps, list_of_analyses, list_of_sub_step_info = self.__GetAnalysisInfo()

        list_of_restart_files_to_load: 'list[tuple[Kratos.ModelPart, str]]' = []
        for model_part, model_part_step, model_part_analysis, model_part_sub_step_info in zip(self.model_parts, list_of_steps, list_of_analyses, list_of_sub_step_info):
            if model_part_step < current_step:
                # the model part has a state from a previous step analysis run. discard it and run the new analysis
                # no need to save the state of the model part here, because the current state of the model part
                # should not be required in future.
                run_analysis = True
            elif model_part_step == current_step:
                # now we have to check if the model part state corresponds to a sub step
                if model_part_analysis == self.GetName() and model_part_sub_step_info == current_sub_step_info:
                    # the model part is in the required state, hence no need to load or save.
                    pass
                else:
                    if model_part_sub_step_info == "":
                        # the model part is having a state from a main step analysis.
                        # now we need to save the state of the model part, it may be required in the future.
                        Path("data").mkdir(exist_ok=True, parents=True)
                        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Saving state of \"{model_part.FullName()}\" for analysis \"{model_part_analysis}\" for step = {model_part_step}.")
                        Kratos.FileSerializer(f"data/execution_policy_{model_part_analysis}_model_part_{model_part.FullName()}_step_{current_step}", Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Save(model_part.FullName(), model_part)

                    if current_sub_step_info == "":
                        # the required state is also a main step. Look whether there is a file already saved with the required state.
                        # now we need to check if there is a file with the saved state.
                        # if any one of the model parts does not have a restart file to re-instate the model part status, then we have to run the analysis.
                        if Path(f"data/execution_policy_{self.GetName()}_model_part_{model_part.FullName()}_step_{current_step}").is_file():
                            list_of_restart_files_to_load.append((model_part, f"data/execution_policy_{self.GetName()}_model_part_{model_part.FullName()}_step_{current_step}.rst"))
                        else:
                            run_analysis = True
                    else:
                        # it is a sub step analysis. Always run these since, we don't save their states in files
                        run_analysis = True
            else:
                raise RuntimeError(f"Model part \"{model_part.FullName()}\" has a state run with an analysis for a future step. [ current step = {current_step}, current_analysis = \"{self.GetName()}\", model part state step = {model_part_step}, model part analysis = \"{model_part_analysis}\", model part sub step info = \"{model_part_sub_step_info}\" ].")

        if run_analysis:
            if not self.is_step_analysis:
                self.__RunAnalysis()
            else:
                self.__RunSteppingAnalysis()
        else:
            if len(list_of_restart_files_to_load) == 0:
                Kratos.Logger.PrintInfo(self.__class__.__name__, f"All the model parts are in the required state for analysis \"{self.GetName()}\" for step = {current_step}.")
            else:
                for model_part, file_name in list_of_restart_files_to_load:
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Loading state of \"{model_part.FullName()}\" for analysis \"{self.GetName()}\" for step = {current_step}.")
                    Kratos.FileSerializer(file_name, Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Load(model_part.FullName(), model_part)

    def _OutputAnalysisData(self):
        unbuffered_data = ComponentDataView(self, self.optimization_problem).GetUnBufferedData()
        for model_part in self.model_parts:
            for variable in self.nodal_solution_step_data_variables:
                nodal_field = Kratos.TensorAdaptors.HistoricalVariableTensorAdaptor(model_part.Nodes, variable)
                nodal_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), nodal_field, overwrite=True)
            for variable in self.nodal_data_value_variables:
                nodal_field = Kratos.TensorAdaptors.VariableTensorAdaptor(model_part.Nodes, variable)
                nodal_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), nodal_field, overwrite=True)

            for variable in self.element_data_value_variables:
                elem_field = Kratos.TensorAdaptors.VariableTensorAdaptor(model_part.Elements, variable)
                elem_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), elem_field, overwrite=True)
            for variable in self.element_properties_value_variables:
                elem_field = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(model_part.Elements, variable)
                elem_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), elem_field, overwrite=True)
            for variable in self.element_integration_point_value_variables:
                elem_field = Kratos.TensorAdaptors.GaussPointVariableTensorAdaptor(model_part.Elements, variable, model_part.ProcessInfo)
                elem_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), elem_field, overwrite=True)

            for variable in self.condition_data_value_variables:
                cond_field = Kratos.TensorAdaptors.VariableTensorAdaptor(model_part.Conditions, variable)
                cond_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), cond_field, overwrite=True)
            for variable in self.condition_properties_value_variables:
                cond_field = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(model_part.Conditions, variable)
                cond_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), cond_field, overwrite=True)
            for variable in self.condition_integration_point_value_variables:
                cond_field = Kratos.TensorAdaptors.GaussPointVariableTensorAdaptor(model_part.Conditions, variable, model_part.ProcessInfo)
                cond_field.CollectData()
                unbuffered_data.SetValue(variable.Name(), cond_field, overwrite=True)

    def __RunAnalysis(self):
        self.analysis.time = self.analysis.project_parameters["problem_data"]["start_time"].GetDouble()
        for model_part in self.model_parts:
            model_part.ProcessInfo.SetValue(Kratos.STEP, 0)
            model_part.ProcessInfo.SetValue(Kratos.TIME, 0)
            model_part.ProcessInfo.SetValue(Kratos.DELTA_TIME, 0)
        self.analysis.RunSolutionLoop()
        self._OutputAnalysisData()

        for model_part in self.model_parts:
            model_part.SetValue(KratosOA.ANALYSIS_INFO, f"{self.optimization_problem.GetStep()};{self.GetName()};{self.optimization_problem.GetSubStepInfo()}")
        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Executed analysis in execution policy \"{self.GetName()}\" for step = {self.optimization_problem.GetStep()} with sub-step info = \"{self.optimization_problem.GetSubStepInfo()}\".")

    def __RunSteppingAnalysis(self):
        self.analysis.time = self.analysis._AdvanceTime()
        self.analysis.InitializeSolutionStep()
        _ = self.analysis.SolveSolutionStep()
        self.analysis.FinalizeSolutionStep()
        self.analysis.OutputSolutionStep()
        self._OutputAnalysisData()

        for model_part in self.model_parts:
            model_part.SetValue(KratosOA.ANALYSIS_INFO, f"{self.optimization_problem.GetStep()};{self.GetName()};{self.optimization_problem.GetSubStepInfo()}")
        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Executed analysis in execution policy \"{self.GetName()}\" for step = {self.optimization_problem.GetStep()} with sub-step info = \"{self.optimization_problem.GetSubStepInfo()}\".")

    def __GetAnalysisInfo(self) -> 'tuple[list[int],list[str],list[str]]':
        list_of_steps: 'list[int]' = []
        list_of_analyses: 'list[str]' = []
        list_of_sub_step_info: 'list[str]' = []
        for model_part in self.model_parts:
            analysis_info = model_part.GetValue(KratosOA.ANALYSIS_INFO)
            if analysis_info == "":
                list_of_steps.append(-1)
                list_of_analyses.append("")
                list_of_sub_step_info.append("")
            else:
                data = analysis_info.split(";")
                if len(data) == 3:
                    list_of_steps.append(int(data[0]))
                    list_of_analyses.append(data[1])
                    list_of_sub_step_info.append(data[2])
                else:
                    raise RuntimeError(f"Corrupted \"ANALYSIS_INFO\" tag found in model part [ model part name = \"{model_part.FullName()}\", ANALYSIS_INFO = \"{model_part.GetValue(KratosOA.ANALYSIS_INFO)}\" ].")

        return (list_of_steps, list_of_analyses, list_of_sub_step_info)

    @staticmethod
    def __GetVariablesList(variable_names_list: 'list[str]') -> 'list[Any]':
        return [Kratos.KratosGlobals.GetVariable(variable_name) for variable_name in variable_names_list]



