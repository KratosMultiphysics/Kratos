from importlib import import_module
from typing import Optional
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


class _SharedMaterialSamplesState:
    """Shared primal analysis and HDF5 sample loader for per-sample execution policies."""

    def __init__(
        self,
        model: Kratos.Model,
        parameters: Kratos.Parameters,
        optimization_problem: OptimizationProblem,
        policy_weights: 'dict[str, float]',
    ) -> None:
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

    def ExecuteSample(self, sample_index: int) -> None:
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

        self.analysis.time = self.analysis.project_parameters["problem_data"]["start_time"].GetDouble()
        for model_part in self.model_parts:
            model_part.ProcessInfo.SetValue(Kratos.STEP, 0)
            model_part.ProcessInfo.SetValue(Kratos.TIME, 0)
            model_part.ProcessInfo.SetValue(Kratos.DELTA_TIME, 0)
        self.analysis.RunSolutionLoop()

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
        self._shared.ExecuteSample(self._sample_index)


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
        "analysis_module"                   : "KratosMultiphysics",
        "analysis_type"                     : "",
        "analysis_settings"                 : {}
    }""")
    settings.ValidateAndAssignDefaults(default_settings)

    h5_file_name = settings["h5_file_name"].GetString()
    if h5_file_name == "":
        raise RuntimeError("MaterialSamplesExecutionPolicy requires a non-empty \"h5_file_name\".")

    requested_indices = [int(v) for v in settings["sample_indices"].GetVector()]
    with h5py.File(h5_file_name, "r") as h5_file:
        if len(requested_indices) > 0:
            sample_indices = requested_indices
        elif "metadata" in h5_file and "sample_indices" in h5_file["metadata"]:
            sample_indices = [int(v) for v in h5_file["metadata"]["sample_indices"][:]]
        else:
            raise RuntimeError(
                f"No \"sample_indices\" provided and \"/metadata/sample_indices\" not found in \"{h5_file_name}\"."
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
