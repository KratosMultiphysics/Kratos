import numpy as np
from typing import Optional
from scipy.stats import beta, norm

import KratosMultiphysics as Kratos
from KratosMultiphysics.OptimizationApplication.algorithms.algorithm import Algorithm
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.SystemIdentificationApplication.utilities.spatial_random_field_utilities import ExtractEntityCentroidsAndWeights, ComputeCentroidCovarianceMatrix, ComputeTruncatedKLExpansion, SampleStandardNormalRealizations

class SpatialRandomFieldGeneratorAlgorithm(Algorithm):
    """Algorithm generating spatial random field samples and stepping through them."""

    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "model_part_name"       : "PLEASE_SPECIFY_MODEL_PART_NAME",
            "property_variable_name": "YOUNG_MODULUS",
            "container_type"        : "elements",
            "property_bounds"       : [],
            "echo_level"            : 0,
            "add_upper_bound_field" : true,
            "add_lower_bound_field" : false,
            "random_field_settings" : {
                "epsilon"                           : 1e-6,
                "number_of_modes"                   : 6,
                "sampling_method"                   : "sobol",
                "number_of_samples"                 : 32,
                "seed"                              : 42,
                "alpha"                             : 1.0,
                "beta"                              : 1.0,
                "property_field_covariance_settings": {
                    "distribution_type"  : "gaussian",
                    "variation_amplitude": 0.25,
                    "correlation_lengths": [0.03, 0.03, 0.03]
                }
            }
        }""")

    def __init__(self, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> None:
        super().__init__(optimization_problem)
        self.model = model
        self.parameters = parameters
        self.parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.parameters["random_field_settings"].RecursivelyValidateAndAssignDefaults(
            self.GetDefaultParameters()["random_field_settings"]
        )

        self.model_part_name = self.parameters["model_part_name"].GetString()
        self.property_variable_name = self.parameters["property_variable_name"].GetString()
        self.container_type = self.parameters["container_type"].GetString()
        self.echo_level = self.parameters["echo_level"].GetInt()

        if Kratos.KratosGlobals.GetVariableType(self.property_variable_name) != "Double":
            raise RuntimeError(
                f"Property variable \"{self.property_variable_name}\" must be a Double variable."
            )
        self.property_variable = Kratos.KratosGlobals.GetVariable(self.property_variable_name)

        bounds_vec = self.parameters["property_bounds"].GetVector()
        if len(bounds_vec) == 2:
            self.property_bounds = (float(bounds_vec[0]), float(bounds_vec[1]))
        else:
            raise RuntimeError("\"property_bounds\" must be contain [min_value, max_value].")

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
        rf_settings = self.parameters["random_field_settings"]
        property_field_settings = rf_settings["property_field_covariance_settings"]

        Kratos.Logger.PrintInfo(self.__class__.__name__, "Computing centroids and weights...")
        centroids, weights = ExtractEntityCentroidsAndWeights(self.container)

        Kratos.Logger.PrintInfo(self.__class__.__name__, "Computing centroid based co-variance matrix...")
        c_ee = ComputeCentroidCovarianceMatrix(
            container=self.container,
            centroids=centroids,
            correlation_lengths=list(property_field_settings["correlation_lengths"].GetVector()),
            kernel=property_field_settings["distribution_type"].GetString()
        )

        Kratos.Logger.PrintInfo(self.__class__.__name__, "Computing KL modes...")
        eigenvalues, kl_modes, global_variance_coverage = ComputeTruncatedKLExpansion(
            covariance_matrix=c_ee,
            weights=weights,
            number_of_modes=rf_settings["number_of_modes"].GetInt(),
            epsilon=rf_settings["epsilon"].GetDouble()
        )

        m_modes = eigenvalues.shape[0]

        Kratos.Logger.PrintInfo(self.__class__.__name__, "Sampling lower dimensional vectors...")
        xi_samples = SampleStandardNormalRealizations(
            number_of_modes=m_modes,
            number_of_samples=rf_settings["number_of_samples"].GetInt(),
            sampling_method=rf_settings["sampling_method"].GetString(),
            seed=rf_settings["seed"].GetInt()
        )

        number_of_samples = xi_samples.shape[0]

        Kratos.Logger.PrintInfo(self.__class__.__name__, "Mapping samples to [0, 1]...")
        scaled_modes = kl_modes * np.sqrt(eigenvalues)[None, :]
        normalized_samples = xi_samples @ scaled_modes.T
        uniform_samples = np.clip(norm.cdf(normalized_samples), 1e-12, 1.0 - 1e-12)
        unit_samples = beta.ppf(uniform_samples, rf_settings["alpha"].GetDouble(), rf_settings["beta"].GetDouble())

        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Unit sample bounds : [{np.min(unit_samples)}, {np.max(unit_samples)}]")
        for mode_idx in range(eigenvalues.shape[0]):
            mode_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(
                self.container, Kratos.DoubleNDData(kl_modes[:, mode_idx], copy=False), copy=False
            )
            scaled_mode_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(
                self.container, Kratos.DoubleNDData(scaled_modes[:, mode_idx], copy=False), copy=False
            )
            self._algorithm_data.GetUnBufferedData().SetValue(f"{self.property_variable_name}_KL_MODE_{mode_idx}", mode_ta, overwrite=True)
            self._algorithm_data.GetUnBufferedData().SetValue(f"{self.property_variable_name}_KL_SCALED_MODE_{mode_idx}", scaled_mode_ta, overwrite=True)

        sample_idx = 0
        if self.parameters["add_lower_bound_field"].GetBool():
            values = np.zeros(unit_samples.shape[1])
            self.__AddSample(sample_idx, values, values)
            sample_idx += 1
        if self.parameters["add_upper_bound_field"].GetBool():
            values = np.zeros(unit_samples.shape[1])
            self.__AddSample(sample_idx, values, values + 1.0)
            sample_idx += 1

        for s_idx in range(number_of_samples):
            self.__AddSample(sample_idx, normalized_samples[s_idx], unit_samples[s_idx])
            sample_idx += 1

        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Generated {sample_idx} with truncated KL expansion having a variation coverage of {global_variance_coverage * 100:0.2f}% with following Eigen values:\n\t" + "\n\t".join(f"Mode {i} = {v:0.8e}, Mode norm = {np.linalg.norm(kl_modes[:, i]):0.6e}, Scaled mode norm = {np.linalg.norm(scaled_modes[:, i]):0.6e}" for i, v in enumerate(eigenvalues)))

        return True

    def _GetContainer(self):
        if self.container_type == "elements":
            return self.model_part.Elements
        if self.container_type == "conditions":
            return self.model_part.Conditions
        raise RuntimeError(
            f"Unsupported container_type = \"{self.container_type}\". Supported: \"elements\", \"conditions\"."
        )

    def __AddSample(self, sample_index: int, normalized_sample: np.ndarray, unit_normalized_sample: np.ndarray) -> None:
        self._optimization_problem.AdvanceStep()
        self.model_part.ProcessInfo[Kratos.STEP] = self._optimization_problem.GetStep()
        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Adding sample {sample_index}...")

        normalized_samples_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(
            self.container, Kratos.DoubleNDData(normalized_sample, copy=False), copy=False
        )

        abs_normalized_samples_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(
            self.container, Kratos.DoubleNDData(unit_normalized_sample), copy=False
        )

        property_samples_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(
            self.container, Kratos.DoubleNDData(unit_normalized_sample * (self.property_bounds[1] - self.property_bounds[0]) + self.property_bounds[0]), copy=False
        )

        self._algorithm_data.GetBufferedData().SetValue(f"{self.property_variable_name}_normalized", normalized_samples_ta, overwrite=True)
        self._algorithm_data.GetBufferedData().SetValue(f"{self.property_variable_name}_unit_normalized", abs_normalized_samples_ta, overwrite=True)
        self._algorithm_data.GetBufferedData().SetValue(f"{self.property_variable_name}", property_samples_ta, overwrite=True)

        self._InitializeIteration()
        self._FinalizeIteration()
        self.CallOnAllProcesses(self.GetProcessesOrder(), Kratos.Process.ExecuteBeforeOutputStep)
        for process in self._optimization_problem.GetListOfProcesses("output_processes"):
            if process.IsOutputStep():
                process.PrintOutput()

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
