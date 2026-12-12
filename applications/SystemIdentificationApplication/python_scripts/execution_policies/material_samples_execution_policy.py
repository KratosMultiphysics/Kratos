from importlib import import_module
from pathlib import Path
import re
from typing import Any, Optional
import h5py
import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI

from KratosMultiphysics.analysis_stage import AnalysisStage
from KratosMultiphysics.OptimizationApplication.execution_policies.execution_policy import ExecutionPolicy
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.helper_utilities import GetClassModuleFromKratos
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem

_ANALYSIS_INFO_VARIABLE = getattr(KratosOA, "ANALYSIS_INFO", Kratos.IDENTIFIER)


class _SharedMaterialSamplesState:
    """Shared primal analysis and HDF5 sample loader for per-sample execution policies."""

    def __init__(
        self,
        base_name: str,
        model: Kratos.Model,
        parameters: Kratos.Parameters,
        optimization_problem: OptimizationProblem,
        policy_weights: 'dict[str, float]',
    ) -> None:
        self.base_name = base_name
        self.model = model
        self.parameters = parameters
        self.optimization_problem = optimization_problem
        self.policy_weights = policy_weights

        self.model_part_names = list(parameters["model_part_names"].GetStringArray())
        if len(self.model_part_names) == 0:
            raise RuntimeError("MaterialSamplesExecutionPolicy requires at least one entry in \"model_part_names\".")

        primal_mp_name = parameters["primal_model_part_name"].GetString()
        self.primal_model_part_name = primal_mp_name if primal_mp_name != "" else self.model_part_names[0]
        self.adjoint_model_part_name = parameters["adjoint_model_part_name"].GetString()
        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.h5_file_name = parameters["h5_file_name"].GetString()
        self.dataset_template = parameters["dataset_template"].GetString()
        self.consider_recursive_property_update = parameters["consider_recursive_property_update"].GetBool()
        self.is_step_analysis = parameters["is_step_analysis"].GetBool()
        self.restart_file_directory = Path(parameters["restart_file_directory"].GetString())

        analysis_output_settings = parameters["analysis_output_settings"]
        self.nodal_solution_step_data_variables = self._GetVariablesList(analysis_output_settings["nodal_solution_step_data_variables"].GetStringArray())
        self.nodal_data_value_variables = self._GetVariablesList(analysis_output_settings["nodal_data_value_variables"].GetStringArray())
        self.element_data_value_variables = self._GetVariablesList(analysis_output_settings["element_data_value_variables"].GetStringArray())
        self.element_properties_value_variables = self._GetVariablesList(analysis_output_settings["element_properties_value_variables"].GetStringArray())
        self.element_integration_point_value_variables = self._GetVariablesList(analysis_output_settings["element_integration_point_value_variables"].GetStringArray())
        self.condition_data_value_variables = self._GetVariablesList(analysis_output_settings["condition_data_value_variables"].GetStringArray())
        self.condition_properties_value_variables = self._GetVariablesList(analysis_output_settings["condition_properties_value_variables"].GetStringArray())
        self.condition_integration_point_value_variables = self._GetVariablesList(analysis_output_settings["condition_integration_point_value_variables"].GetStringArray())

        prop_var_name = parameters["property_variable_name"].GetString()
        if Kratos.KratosGlobals.GetVariableType(prop_var_name) != "Double":
            raise RuntimeError(f"\"{prop_var_name}\" must be a Double variable.")
        self.property_variable: Kratos.DoubleVariable = Kratos.KratosGlobals.GetVariable(prop_var_name)

        analysis_module = parameters["analysis_module"].GetString()
        analysis_type = parameters["analysis_type"].GetString()
        analysis_settings = parameters["analysis_settings"]

        if analysis_module == "KratosMultiphysics":
            analysis_full_module, analysis_type = GetClassModuleFromKratos(analysis_type)
        elif analysis_module == "":
            analysis_full_module = Kratos.StringUtilities.ConvertCamelCaseToSnakeCase(analysis_type)
        else:
            analysis_full_module = f"{analysis_module}.{Kratos.StringUtilities.ConvertCamelCaseToSnakeCase(analysis_type)}"

        self.analysis: AnalysisStage = getattr(import_module(analysis_full_module), analysis_type)(
            self.model, analysis_settings.Clone()
        )
        self.model_parts: 'list[Kratos.ModelPart]' = []
        self._nominal_property_ta: Optional[Kratos.TensorAdaptors.DoubleTensorAdaptor] = None
        self._initialized = False
        self._finalized = False

    def GetAnalysisModelPart(self) -> Kratos.ModelPart:
        return self.analysis._GetSolver().GetComputingModelPart()

    def Initialize(self) -> None:
        if self._initialized:
            return

        self.analysis.Initialize()
        self.model_parts = [self.model[mp_name] for mp_name in self.model_part_names]

        primal_mp = self.model[self.primal_model_part_name]
        adjoint_mp = self.model[self.adjoint_model_part_name] if self.adjoint_model_part_name != "" else primal_mp

        if not KratosOA.OptAppModelPartUtils.CheckModelPartStatus(primal_mp, "element_specific_properties_created"):
            KratosOA.OptimizationUtils.CreateEntitySpecificPropertiesForContainer(
                primal_mp, primal_mp.Elements, self.consider_recursive_property_update
            )
            KratosOA.OptAppModelPartUtils.LogModelPartStatus(primal_mp, "element_specific_properties_created")

            if primal_mp != adjoint_mp:
                if KratosOA.OptAppModelPartUtils.CheckModelPartStatus(adjoint_mp, "element_specific_properties_created"):
                    raise RuntimeError(
                        f"Trying to create element specific properties for {adjoint_mp.FullName()} "
                        f"which already has element specific properties."
                    )
                KratosSI.ControlUtils.AssignEquivalentProperties(primal_mp.Elements, adjoint_mp.Elements)
                KratosOA.OptAppModelPartUtils.LogModelPartStatus(adjoint_mp, "element_specific_properties_created")

        # Re-initialize primal elements after splitting entity-specific properties.
        for element in primal_mp.Elements:
            element.Initialize(primal_mp.ProcessInfo)

        self._nominal_property_ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(
            primal_mp.Elements, self.property_variable
        )
        self._nominal_property_ta.CollectData()

        if self.sensor_group_name != "":
            unbuffered = ComponentDataView(self.sensor_group_name, self.optimization_problem).GetUnBufferedData()
            for policy_name, weight in self.policy_weights.items():
                unbuffered.SetValue(f"test_analysis_weights/{policy_name}", float(weight), overwrite=True)

        self._initialized = True

    @staticmethod
    def _GetVariablesList(variable_names_list: 'list[str]') -> 'list[Any]':
        return [Kratos.KratosGlobals.GetVariable(variable_name) for variable_name in variable_names_list]

    def _GetSubStepInfo(self) -> str:
        if hasattr(self.optimization_problem, "GetSubStepInfo"):
            return self.optimization_problem.GetSubStepInfo()
        return ""

    def _GetAnalysisInfo(self) -> 'tuple[list[int], list[str], list[str]]':
        list_of_steps: 'list[int]' = []
        list_of_analyses: 'list[str]' = []
        list_of_sub_step_info: 'list[str]' = []
        for model_part in self.model_parts:
            analysis_info = model_part.GetValue(_ANALYSIS_INFO_VARIABLE) if model_part.Has(_ANALYSIS_INFO_VARIABLE) else ""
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
                    raise RuntimeError(
                        f"Corrupted \"ANALYSIS_INFO\" tag found in model part "
                        f"[ model part name = \"{model_part.FullName()}\", ANALYSIS_INFO = \"{analysis_info}\" ]."
                    )
        return (list_of_steps, list_of_analyses, list_of_sub_step_info)

    def _GetRestartFilePrefix(self, policy_name: str, model_part: Kratos.ModelPart, step: int) -> Path:
        return self.restart_file_directory / f"execution_policy_{policy_name}_model_part_{model_part.FullName()}_step_{step}"

    def _ApplySampleProperties(self, sample_index: int) -> None:
        primal_mp = self.model[self.primal_model_part_name]
        ds_name = (
            self.dataset_template
            .replace("<SAMPLE_INDEX>", str(sample_index))
            .replace("<VARIABLE_NAME>", self.property_variable.Name())
        )
        with h5py.File(self.h5_file_name, "r") as h5_file:
            dataset = h5_file.get(ds_name)
            if not isinstance(dataset, h5py.Dataset):
                raise RuntimeError(
                    f"Material sample dataset \"{ds_name}\" not found in \"{self.h5_file_name}\"."
                )
            sample_values = np.asarray(dataset[:], dtype=np.float64)

        if sample_values.size != primal_mp.NumberOfElements():
            raise RuntimeError(
                f"Material sample size ({sample_values.size}) does not match element count ({primal_mp.NumberOfElements()})."
            )

        prop_ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(primal_mp.Elements, self.property_variable)
        prop_ta.data[:] = sample_values
        prop_ta.StoreData()
        if self.consider_recursive_property_update:
            KratosOA.OptimizationUtils.UpdatePropertiesVariableWithRootValueRecursively(
                primal_mp.Elements, self.property_variable
            )

    def _OutputAnalysisData(self, policy: ExecutionPolicy) -> None:
        def write_tensor_adaptors(unbuffered_data):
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

        unbuffered_data = ComponentDataView(self.base_name, self.optimization_problem).GetUnBufferedData()
        write_tensor_adaptors(unbuffered_data)

    def _RunAnalysis(self, policy: ExecutionPolicy, sample_index: int) -> None:
        self._ApplySampleProperties(sample_index)
        self.analysis.time = self.analysis.project_parameters["problem_data"]["start_time"].GetDouble()
        for model_part in self.model_parts:
            model_part.ProcessInfo.SetValue(Kratos.STEP, 0)
            model_part.ProcessInfo.SetValue(Kratos.TIME, 0)
            model_part.ProcessInfo.SetValue(Kratos.DELTA_TIME, 0)
        self.analysis.RunSolutionLoop()
        self._OutputAnalysisData(policy)

        sub_step_info = self._GetSubStepInfo()
        step = self.optimization_problem.GetStep()
        for model_part in self.model_parts:
            model_part.SetValue(_ANALYSIS_INFO_VARIABLE, f"{step};{policy.GetName()};{sub_step_info}")
        Kratos.Logger.PrintInfo(
            self.__class__.__name__,
            f"Executed analysis in execution policy \"{policy.GetName()}\" for step = {step} with sub-step info = \"{sub_step_info}\"."
        )

    def _RunSteppingAnalysis(self, policy: ExecutionPolicy, sample_index: int) -> None:
        self._ApplySampleProperties(sample_index)
        self.analysis.time = self.analysis._AdvanceTime()
        self.analysis.InitializeSolutionStep()
        _ = self.analysis.SolveSolutionStep()
        self.analysis.FinalizeSolutionStep()
        self.analysis.OutputSolutionStep()
        self._OutputAnalysisData(policy)

        sub_step_info = self._GetSubStepInfo()
        step = self.optimization_problem.GetStep()
        for model_part in self.model_parts:
            model_part.SetValue(_ANALYSIS_INFO_VARIABLE, f"{step};{policy.GetName()};{sub_step_info}")
        Kratos.Logger.PrintInfo(
            self.__class__.__name__,
            f"Executed analysis in execution policy \"{policy.GetName()}\" for step = {step} with sub-step info = \"{sub_step_info}\"."
        )

    def ExecuteSample(self, policy: ExecutionPolicy, sample_index: int) -> None:
        run_analysis = False
        current_step = self.optimization_problem.GetStep()
        current_sub_step_info = self._GetSubStepInfo()
        list_of_steps, list_of_analyses, list_of_sub_step_info = self._GetAnalysisInfo()

        list_of_restart_files_to_load: 'list[tuple[Kratos.ModelPart, str]]' = []
        for model_part, model_part_step, model_part_analysis, model_part_sub_step_info in zip(
            self.model_parts, list_of_steps, list_of_analyses, list_of_sub_step_info
        ):
            if model_part_step < current_step:
                run_analysis = True
            elif model_part_step == current_step:
                if model_part_analysis == policy.GetName() and model_part_sub_step_info == current_sub_step_info:
                    pass
                else:
                    if model_part_sub_step_info == "":
                        self.restart_file_directory.mkdir(exist_ok=True, parents=True)
                        save_prefix = self._GetRestartFilePrefix(model_part_analysis, model_part, current_step)
                        Kratos.Logger.PrintInfo(
                            self.__class__.__name__,
                            f"Saving state of \"{model_part.FullName()}\" for analysis \"{model_part_analysis}\" for step = {model_part_step}."
                        )
                        Kratos.FileSerializer(str(save_prefix), Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Save(
                            model_part.FullName(), model_part
                        )

                    if current_sub_step_info == "":
                        load_prefix = self._GetRestartFilePrefix(policy.GetName(), model_part, current_step)
                        if Path(f"{load_prefix}.rest").is_file():
                            list_of_restart_files_to_load.append((model_part, str(load_prefix)))
                        else:
                            run_analysis = True
                    else:
                        run_analysis = True
            else:
                raise RuntimeError(
                    f"Model part \"{model_part.FullName()}\" has a state run with an analysis for a future step. "
                    f"[ current step = {current_step}, current_analysis = \"{policy.GetName()}\", "
                    f"model part state step = {model_part_step}, model part analysis = \"{model_part_analysis}\", "
                    f"model part sub step info = \"{model_part_sub_step_info}\" ]."
                )

        if run_analysis:
            if not self.is_step_analysis:
                self._RunAnalysis(policy, sample_index)
            else:
                self._RunSteppingAnalysis(policy, sample_index)
        else:
            if len(list_of_restart_files_to_load) == 0:
                Kratos.Logger.PrintInfo(
                    self.__class__.__name__,
                    f"All the model parts are in the required state for analysis \"{policy.GetName()}\" for step = {current_step}."
                )
            else:
                for model_part, file_prefix in list_of_restart_files_to_load:
                    Kratos.Logger.PrintInfo(
                        self.__class__.__name__,
                        f"Loading state of \"{model_part.FullName()}\" for analysis \"{policy.GetName()}\" for step = {current_step}."
                    )
                    Kratos.FileSerializer(file_prefix, Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Load(
                        model_part.FullName(), model_part
                    )

    def Finalize(self) -> None:
        if self._finalized:
            return

        if self._nominal_property_ta is not None:
            self._nominal_property_ta.StoreData()
            if self.consider_recursive_property_update:
                KratosOA.OptimizationUtils.UpdatePropertiesVariableWithRootValueRecursively(
                    self.model[self.primal_model_part_name].Elements, self.property_variable
                )

        self.analysis.Finalize()
        self._finalized = True


class MaterialSamplesExecutionPolicy(ExecutionPolicy):
    """ExecutionPolicy executing a primal analysis for a single HDF5 material sample."""

    def __init__(self, name: str, sample_index: int, shared_state: _SharedMaterialSamplesState) -> None:
        super().__init__(name)
        self._sample_index = int(sample_index)
        self._shared = shared_state

    def Initialize(self) -> None:
        self._shared.Initialize()

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        self._shared.Finalize()

    def GetAnalysisModelPart(self) -> Kratos.ModelPart:
        return self._shared.GetAnalysisModelPart()

    def Execute(self) -> None:
        self._shared.ExecuteSample(self, self._sample_index)


def Factory(
    model: Kratos.Model,
    parameters: Kratos.Parameters,
    optimization_problem: OptimizationProblem,
) -> ExecutionPolicy:
    if not parameters.Has("name"):
        raise RuntimeError(f"MaterialSamplesExecutionPolicy instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"MaterialSamplesExecutionPolicy instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")

    base_name = parameters["name"].GetString()
    settings = parameters["settings"]

    default_settings = Kratos.Parameters("""{
        "model_part_names"                  : [],
        "primal_model_part_name"            : "",
        "adjoint_model_part_name"           : "",
        "sensor_group_name"                 : "",
        "property_variable_name"            : "YOUNG_MODULUS",
        "h5_file_name"                      : "",
        "dataset_template"                  : "/samples/sample_<SAMPLE_INDEX>/<VARIABLE_NAME>",
        "sample_indices"                    : [],
        "policy_name_template"              : "<NAME>_sample_<SAMPLE_INDEX>",
        "consider_recursive_property_update": false,
        "is_step_analysis"                  : false,
        "restart_file_directory"            : "data",
        "analysis_module"                   : "KratosMultiphysics",
        "analysis_type"                     : "",
        "analysis_settings"                 : {},
        "analysis_output_settings"          : {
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
    settings.ValidateAndAssignDefaults(default_settings)
    settings["analysis_output_settings"].ValidateAndAssignDefaults(default_settings["analysis_output_settings"])

    h5_file_name = settings["h5_file_name"].GetString()
    if h5_file_name == "":
        raise RuntimeError("MaterialSamplesExecutionPolicy requires a non-empty \"h5_file_name\".")

    dataset_template = settings["dataset_template"].GetString()
    prop_var_name = settings["property_variable_name"].GetString()
    requested_indices = [int(v) for v in settings["sample_indices"].GetVector()]
    with h5py.File(h5_file_name, "r") as h5_file:
        if len(requested_indices) > 0:
            sample_indices = requested_indices
        elif "metadata" in h5_file and "sample_indices" in h5_file["metadata"]:
            sample_indices = [int(v) for v in h5_file["metadata"]["sample_indices"][:]]
        else:
            pattern_str = (
                re.escape(dataset_template)
                .replace(re.escape("<VARIABLE_NAME>"), re.escape(prop_var_name))
                .replace(re.escape("<SAMPLE_INDEX>"), r"(\d+)")
                .lstrip("/")
            )
            compiled_pattern = re.compile(pattern_str)
            discovered: 'list[int]' = []
            def _CollectSampleIndex(name: str, obj: 'h5py.Group | h5py.Dataset') -> None:
                if isinstance(obj, h5py.Dataset):
                    match = compiled_pattern.fullmatch(name)
                    if match is not None:
                        discovered.append(int(match.group(1)))
            h5_file.visititems(_CollectSampleIndex)
            sample_indices = sorted(set(discovered))
            if len(sample_indices) == 0:
                raise RuntimeError(
                    f"No \"sample_indices\" provided and no datasets matched \"{dataset_template}\" in \"{h5_file_name}\"."
                )

        if len(sample_indices) == 0:
            raise RuntimeError("At least one material sample index is required.")

        if "metadata" in h5_file and "scenario_weights" in h5_file["metadata"]:
            all_weights = np.asarray(h5_file["metadata"]["scenario_weights"][:], dtype=np.float64)
            if "sample_indices" in h5_file["metadata"]:
                all_indices = [int(v) for v in h5_file["metadata"]["sample_indices"][:]]
                idx_map = {s_id: pos for pos, s_id in enumerate(all_indices)}
                raw_weights = np.array([all_weights[idx_map[s_id]] for s_id in sample_indices], dtype=np.float64)
                scenario_weights = raw_weights / float(np.sum(raw_weights))
            else:
                scenario_weights = np.full(len(sample_indices), 1.0 / len(sample_indices), dtype=np.float64)
        else:
            scenario_weights = np.full(len(sample_indices), 1.0 / len(sample_indices), dtype=np.float64)

    policy_name_template = settings["policy_name_template"].GetString()
    policy_names = [
        policy_name_template.replace("<NAME>", base_name).replace("<SAMPLE_INDEX>", str(s_idx))
        for s_idx in sample_indices
    ]
    policy_weights = {name: float(w) for name, w in zip(policy_names, scenario_weights)}

    shared_state = _SharedMaterialSamplesState(
        base_name=base_name,
        model=model,
        parameters=settings,
        optimization_problem=optimization_problem,
        policy_weights=policy_weights,
    )

    policies: 'list[MaterialSamplesExecutionPolicy]' = [
        MaterialSamplesExecutionPolicy(policy_name, s_idx, shared_state)
        for policy_name, s_idx in zip(policy_names, sample_indices)
    ]

    for policy in policies[:-1]:
        optimization_problem.AddComponent(policy)

    return policies[-1]
