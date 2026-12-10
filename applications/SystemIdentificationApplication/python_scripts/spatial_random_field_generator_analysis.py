from typing import Optional
import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.OptimizationApplication.algorithms.algorithm import Algorithm
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.SystemIdentificationApplication.utilities.spatial_random_field_utilities import (
    ExtractEntityCentroidsAndWeights,
    ComputeElementCovarianceMatrix,
    ComputeTruncatedKLExpansion,
    SampleStandardNormalRealizations,
    EvaluateLognormalPropertySamples
)


class SpatialRandomFieldGeneratorAlgorithm(Algorithm):
    """Algorithm generating spatial random field samples and stepping through them."""

    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "model_part_name"       : "PLEASE_SPECIFY_MODEL_PART_NAME",
            "property_variable_name": "YOUNG_MODULUS",
            "container_type"        : "elements",
            "nominal_value"         : -1.0,
            "property_bounds"       : [],
            "echo_level"            : 0,
            "random_field_settings" : {
                "kernel"                  : "gaussian",
                "sigma_gamma"             : 0.25,
                "correlation_lengths"     : [0.03, 0.03, 0.03],
                "nugget"                  : 1e-6,
                "truncation_method"       : "variance_ratio",
                "target_variance_ratio"   : 0.95,
                "number_of_modes"         : 6,
                "max_modes"               : 20,
                "sampling_method"         : "sobol",
                "number_of_samples"       : 32,
                "include_nominal_baseline": true,
                "seed"                    : 42
            }
        }""")

    def __init__(self, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> None:
        super().__init__(optimization_problem)
        self.model = model
        self.parameters = parameters
        self.parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.parameters["random_field_settings"].ValidateAndAssignDefaults(
            self.GetDefaultParameters()["random_field_settings"]
        )

        self.model_part_name = self.parameters["model_part_name"].GetString()
        self.property_variable_name = self.parameters["property_variable_name"].GetString()
        self.container_type = self.parameters["container_type"].GetString()
        self.nominal_value = self.parameters["nominal_value"].GetDouble()
        self.echo_level = self.parameters["echo_level"].GetInt()

        if Kratos.KratosGlobals.GetVariableType(self.property_variable_name) != "Double":
            raise RuntimeError(
                f"Property variable \"{self.property_variable_name}\" must be a Double variable."
            )
        self.property_variable = Kratos.KratosGlobals.GetVariable(self.property_variable_name)

        bounds_vec = self.parameters["property_bounds"].GetVector()
        if len(bounds_vec) == 0:
            self.property_bounds: 'Optional[tuple[float, float]]' = None
        elif len(bounds_vec) == 2:
            self.property_bounds = (float(bounds_vec[0]), float(bounds_vec[1]))
        else:
            raise RuntimeError("\"property_bounds\" must be empty or contain [min_value, max_value].")

        self.model_part: Optional[Kratos.ModelPart] = None
        self.container = None
        self._algorithm_data: Optional[ComponentDataView] = None

    def Initialize(self) -> None:
        if not self.model.HasModelPart(self.model_part_name):
            raise RuntimeError(f"Model part \"{self.model_part_name}\" not found in Model.")
        self.model_part = self.model[self.model_part_name]
        self.container = self._GetContainer()

        self._algorithm_data = ComponentDataView("algorithm", self._optimization_problem)
        self._algorithm_data.SetDataBuffer(1)
        # Required by OptimizationProblemFieldOutputProcess when inspecting algorithm data.
        self._algorithm_data.GetUnBufferedData().SetValue("controls", "")

    def Check(self) -> None:
        if len(self.container) == 0:
            raise RuntimeError(
                f"Container \"{self.container_type}\" in \"{self.model_part_name}\" is empty."
            )

    def Finalize(self) -> None:
        pass

    def Solve(self) -> bool:
        nominal_values = self._GetNominalPropertyValues(self.container)
        rf_settings = self.parameters["random_field_settings"]
        centroids, weights = ExtractEntityCentroidsAndWeights(self.container)

        c_ee = ComputeElementCovarianceMatrix(
            centroids=centroids,
            sigma_gamma=rf_settings["sigma_gamma"].GetDouble(),
            correlation_lengths=list(rf_settings["correlation_lengths"].GetVector()),
            kernel=rf_settings["kernel"].GetString(),
            nugget=rf_settings["nugget"].GetDouble()
        )

        kl_result = ComputeTruncatedKLExpansion(
            covariance_matrix=c_ee,
            weights=weights,
            truncation_method=rf_settings["truncation_method"].GetString(),
            target_variance_ratio=rf_settings["target_variance_ratio"].GetDouble(),
            number_of_modes=rf_settings["number_of_modes"].GetInt(),
            max_modes=rf_settings["max_modes"].GetInt()
        )

        m_modes = int(kl_result["number_of_modes"])
        eigenvalues = np.asarray(kl_result["eigenvalues"], dtype=np.float64)
        kl_modes = np.asarray(kl_result["kl_modes"], dtype=np.float64)

        xi_samples, _ = SampleStandardNormalRealizations(
            number_of_modes=m_modes,
            number_of_samples=rf_settings["number_of_samples"].GetInt(),
            sampling_method=rf_settings["sampling_method"].GetString(),
            include_nominal_baseline=rf_settings["include_nominal_baseline"].GetBool(),
            seed=rf_settings["seed"].GetInt()
        )

        property_samples = EvaluateLognormalPropertySamples(
            nominal_values=nominal_values,
            eigenvalues=eigenvalues,
            kl_modes=kl_modes,
            xi_samples=xi_samples,
            property_bounds=self.property_bounds
        )

        total_samples = property_samples.shape[0]
        unbuffered = self._algorithm_data.GetUnBufferedData()
        unbuffered.SetValue("number_of_modes", m_modes, overwrite=True)
        unbuffered.SetValue("number_of_samples", int(total_samples), overwrite=True)
        unbuffered.SetValue("total_variance", float(kl_result["total_variance"]), overwrite=True)
        unbuffered.SetValue("captured_variance_ratio", float(kl_result["captured_variance_ratio"]), overwrite=True)

        if self.echo_level > 0:
            Kratos.Logger.PrintInfo(
                self.__class__.__name__,
                f"Generated {total_samples} samples using {m_modes} KL modes "
                f"(captured variance ratio = {kl_result['captured_variance_ratio']:.4f})."
            )

        for s_idx in range(total_samples):
            if s_idx > 0:
                self._optimization_problem.AdvanceStep()
            self.model_part.ProcessInfo[Kratos.STEP] = self._optimization_problem.GetStep()

            sample_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(
                self.container, Kratos.DoubleNDData(property_samples[s_idx].copy()), copy=False
            )
            self._algorithm_data.GetBufferedData().SetValue(self.property_variable_name, sample_ta, overwrite=True)

            self._InitializeIteration()
            self._FinalizeIteration()
            self.CallOnAllProcesses(self.GetProcessesOrder(), Kratos.Process.ExecuteBeforeOutputStep)
            for process in self._optimization_problem.GetListOfProcesses("output_processes"):
                if process.IsOutputStep():
                    process.PrintOutput()

        return True

    def _GetContainer(self):
        if self.container_type == "elements":
            return self.model_part.Elements
        if self.container_type == "conditions":
            return self.model_part.Conditions
        raise RuntimeError(
            f"Unsupported container_type = \"{self.container_type}\". Supported: \"elements\", \"conditions\"."
        )

    def _GetNominalPropertyValues(self, container) -> np.ndarray:
        if self.nominal_value > 0.0:
            return np.full(len(container), self.nominal_value, dtype=np.float64)

        prop_ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(container, self.property_variable)
        prop_ta.CollectData()
        values = np.array(prop_ta.data, dtype=np.float64)
        if np.any(values <= 0.0):
            raise RuntimeError(
                f"Nominal \"{self.property_variable_name}\" values must be positive. "
                f"Provide \"materials_filename\", set element properties, or set positive \"nominal_value\"."
            )
        return values


class SpatialRandomFieldGeneratorAnalysis(OptimizationAnalysis):
    """OptimizationAnalysis subclass that generates spatial random field samples via processes."""

    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "problem_data"      : {"echo_level": 0},
            "model_parts"       : [],
            "algorithm_settings": {},
            "processes"  : {
                "kratos_processes"           : {},
                "optimization_data_processes": {}
            }
        }""")

    def _CreateAnalyses(self):
        pass

    def _CreateResponses(self):
        pass

    def _CreateControls(self):
        pass

    def _CreateAlgorithm(self):
        self._algorithm = SpatialRandomFieldGeneratorAlgorithm(
            self.model, self.project_parameters["algorithm_settings"], self.optimization_problem
        )

    def GetAlgorithm(self) -> SpatialRandomFieldGeneratorAlgorithm:
        return self._algorithm


if __name__ == "__main__":
    from sys import argv

    if len(argv) > 2:
        raise RuntimeError("Usage: python3 spatial_random_field_generator_analysis.py [parameters.json]")

    param_file_name = argv[1] if len(argv) == 2 else "SpatialRandomFieldParameters.json"
    with open(param_file_name, "r") as param_file:
        params = Kratos.Parameters(param_file.read())

    model = Kratos.Model()
    SpatialRandomFieldGeneratorAnalysis(model, params).Run()
