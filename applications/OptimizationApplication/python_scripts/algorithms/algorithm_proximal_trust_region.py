import math
import numpy
import scipy.sparse

import KratosMultiphysics as Kratos
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.algorithms.standardized_objective import StandardizedObjective
from KratosMultiphysics.OptimizationApplication.controls.master_control import MasterControl
from KratosMultiphysics.OptimizationApplication.algorithms.algorithm import Algorithm
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import time_decorator
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import OptimizationAlgorithmTimeLogger
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import ListLogger
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import DictLogger
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.element_face_graph_utilities import BuildElementFaceGraph
from KratosMultiphysics.OptimizationApplication.utilities.point_graph_utilities import BuildPointConditionGraph
from KratosMultiphysics.OptimizationApplication.convergence_criteria.convergence_criterion import ConvergenceCriterion
from KratosMultiphysics.OptimizationApplication.convergence_criteria.combined_conv_criterion import CombinedConvCriterion
from KratosMultiphysics.OptimizationApplication.convergence_criteria.max_iter_conv_criterion import MaxIterConvCriterion
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem_utilities import OptimizationComponentFactory
import KratosMultiphysics.OptimizationApplication.algorithms.proximal_trust_region_math as ptr


def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
    return AlgorithmProximalTrustRegion(model, parameters, optimization_problem)


class AlgorithmProximalTrustRegion(Algorithm):
    """Proximal trust-region method for min f(w) + R(T w) with relative primal-dual gap certificates.

    H. Antil, "Relative Primal-Dual Gap Certificates for Operator-Composite Trust-Region Methods",
    arXiv:2609.27348 (Algorithms 3.7, 4.1 and 4.3). f is the standardized objective, R(T w) a total
    variation of element-wise control fields (two-point face jumps) or of point-condition fields
    (graph TV between neighbouring points). Each control can carry its own metric (euclidean,
    lumped_mass or h1) and regularizer in "control_settings"; controls without an entry use the
    euclidean metric and no regularizer.

    Notes:
        - One optimization step is one accepted iterate; rejected trials (one primal solve each) are
          an inner loop and are reported in the next step ("num_trials", "rho").
        - The TV weight, tau, the radii and the stationarity tolerance act on the standardized
          objective in W-norm units. Scale the objective so that its gradient is of order one.
        - TV acts on the control field, i.e. on the unfiltered field of filtered controls.
        - "control_scale" c makes a control dimensionless: the method works with w / c (metric / c^2,
          TV operator / c), so the TV weight and the radii do not depend on the control units.
        - Point conditions (control field of shape (n,) or (n,c) on 1-node conditions, e.g. POINT_LOAD):
          R = weight * sum_edges w_e sum_k |F_i^k - F_j^k| (anisotropic, per component) over the "graph"
          of the control ("mesh_edges": loaded nodes sharing an element edge of "graph.model_part_names",
          default the root model parts of the control; "radius": distance <= "graph.radius"); w_e = 1 ("unit") or 1/length
          ("inverse_distance"). Metrics: euclidean and h1 (I/c^2 + l^2 G^T Omega G); lumped_mass raises.
          Elements default to the "element_faces" graph, conditions to "mesh_edges".
        - The TV acts on the control field phi. With an identity filter and an identity projection phi is
          the physical field, so the TV is the TV of the physical values; with a nonlinear projection
          (e.g. clamping) jumps of phi are weighted by 1/s'(phi) in physical terms. Do not combine the
          graph TV with explicit-filter smoothing of the same control.
        - Model types: "zero" (B = 0, Cauchy steps only), "lbfgs", or "custom" with a model object
          given by SetModel before Initialize (interface in proximal_trust_region_math.py).
    """

    @classmethod
    def GetDefaultParameters(cls):
        return Kratos.Parameters("""{
            "module"            : "KratosMultiphysics.OptimizationApplication.algorithms",
            "type"              : "PLEASE_PROVIDE_AN_ALGORITHM_CLASS_NAME",
            "objective"         : {},
            "controls"          : [],
            "echo_level"        : 0,
            "settings"          : {
                "echo_level"            : 0,
                "control_settings"      : [],
                "stationarity_tolerance": 1e-6,
                "tau"                   : 1.0,
                "sigma"                 : 0.5,
                "zeta"                  : 0.5,
                "trust_region"          : {},
                "model"                 : {},
                "inner_solver"          : {},
                "conv_settings"         : {}
            }
        }""")

    @classmethod
    def GetDefaultSubParameters(cls, key: str) -> Kratos.Parameters:
        defaults = {
            "trust_region": """{
                "initial_radius": 1e3,
                "max_radius"    : 1e3,
                "eta_1"         : 0.1,
                "eta_2"         : 0.75,
                "gamma_c"       : 0.5,
                "gamma_e"       : 2.0,
                "max_rejections": 30
            }""",
            "model": """{
                "type"           : "lbfgs",
                "memory"         : 20,
                "initial_scaling": "secant",
                "min_curvature"  : 1e-10,
                "max_curvature"  : 1e8,
                "model_step"     : {
                    "enabled"           : true,
                    "max_iterations"    : 200,
                    "relative_tolerance": 1e-2
                }
            }""",
            "inner_solver": """{
                "max_accelerated_iterations": 1000,
                "max_iterations"            : 100000
            }""",
            "control_settings": """{
                "control_name"    : "",
                "model_part_names": [],
                "control_scale"   : 1.0,
                "graph"           : {
                    "type"            : "default",
                    "model_part_names": [],
                    "radius"          : 0.0,
                    "edge_weighting"  : "unit"
                },
                "metric"          : {
                    "type"        : "euclidean",
                    "length_scale": 1.0
                },
                "regularizer"     : {
                    "type"  : "none",
                    "weight": 0.0
                }
            }"""
        }
        return Kratos.Parameters(defaults[key])

    def __init__(self, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(optimization_problem)
        self.model = model
        self.parameters = parameters

        parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())
        settings = parameters["settings"]
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters()["settings"])
        for key in ["trust_region", "model", "inner_solver"]:
            settings[key].RecursivelyValidateAndAssignDefaults(self.GetDefaultSubParameters(key))

        self.master_control = MasterControl()
        self._optimization_problem.AddComponent(self.master_control)
        control_names = parameters["controls"].GetStringArray()
        for control_name in control_names:
            self.master_control.AddControl(optimization_problem.GetControl(control_name))

        self.echo_level = settings["echo_level"].GetInt()
        algorithm_data = ComponentDataView("algorithm", self._optimization_problem)
        algorithm_data.SetDataBuffer(self.GetMinimumBufferSize())
        algorithm_data.GetUnBufferedData().SetValue("controls", ",".join([control.GetName() for control in self.master_control.GetListOfControls()]))
        self._convergence_criteria = self.__CreateConvergenceCriteria(settings["conv_settings"])

        self.__objective = StandardizedObjective(parameters["objective"], self.master_control, self._optimization_problem)
        self._optimization_problem.AddComponent(self.__objective)

        self.__control_settings = self.__ReadControlSettings(settings["control_settings"], control_names)
        self.__ReadNumericalSettings(settings)

        self.__control_field = None
        self.__obj_val = None
        self.__custom_model = None

    def SetModel(self, model) -> None:
        """Sets the model B_k for "model": {"type": "custom"}; called with (metric, regularizer) in Initialize if it has one."""
        if self.__model_type != "custom":
            raise RuntimeError(f"SetModel requires \"model\": {{\"type\": \"custom\"}} [ given type = {self.__model_type} ].")
        self.__custom_model = model

    def GetMinimumBufferSize(self) -> int:
        return 2

    def Check(self) -> None:
        self.master_control.Check()
        self.__objective.Check()

    @time_decorator()
    def Initialize(self) -> None:
        self.converged = False
        self.__obj_val = None
        self.master_control.Initialize()
        self.__objective.Initialize()
        self.__control_field = self.master_control.GetControlField()
        self.algorithm_data = ComponentDataView("algorithm", self._optimization_problem)
        self._convergence_criteria.Initialize()

        self.__BuildOperators()
        self.__radius = self.__initial_radius
        self.__warm_start = ptr.DualWarmStart(self.__regularizer.InitialMultiplier(), self.__regularizer.InitialMultiplier())
        if self.__model_type == "lbfgs":
            self.__model = ptr.LBFGSModel(self.__metric, self.__model_memory, self.__min_curvature, self.__max_curvature, self.__initial_scaling)
        elif self.__model_type == "custom":
            if self.__custom_model is None:
                raise RuntimeError("\"model\": {\"type\": \"custom\"} requires a model given by SetModel before Initialize.")
            self.__model = self.__custom_model
            if hasattr(self.__model, "Initialize"):
                self.__model.Initialize(self.__metric, self.__regularizer)
        else:
            self.__model = ptr.ZeroModel()
        self.__previous_step = None
        self.__previous_gradient = None
        self.__accepted_control = None
        self.__cumulative_trials = 0
        self.__cumulative_evaluations = 0
        self.__trial_info = {"num_trials": 0, "rho": 0.0, "step_norm": 0.0, "prox_calls": 0, "dual_iterations": 0, "model_step_iterations": 0, "model_step_used": 0}

    def Finalize(self) -> None:
        self.master_control.Finalize()
        self.__objective.Finalize()
        self._convergence_criteria.Finalize()

    @time_decorator()
    def ComputeControlUpdate(self, step: numpy.ndarray) -> None:
        update = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(self.__control_field, perform_collect_data_recursively=False, perform_store_data_recursively=False)
        update.data[:] = step
        update.StoreData()
        self.algorithm_data.GetBufferedData()["control_field_update"] = update

    @time_decorator()
    def UpdateControl(self) -> None:
        # assign the evaluated trial exactly, so that the response routine reuses its primal solution
        self.__control_field.data[:] = self.__accepted_control
        Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(self.__control_field, perform_store_data_recursively=False, copy=False).StoreData()

    @time_decorator()
    def Output(self) -> None:
        self.algorithm_data.GetBufferedData()["control_field"] = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(self.__control_field)
        for process in self._optimization_problem.GetListOfProcesses("output_processes"):
            if process.IsOutputStep():
                process.PrintOutput()

    def GetCurrentObjValue(self) -> float:
        return self.__obj_val

    def GetCurrentControlField(self) -> Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor:
        return self.__control_field

    def GetOptimizedObjectiveValue(self) -> float:
        if self.converged:
            return self.__obj_val
        else:
            raise RuntimeError("Optimization problem hasn't been solved.")

    @time_decorator()
    def Solve(self) -> bool:
        while not self.converged:
            with OptimizationAlgorithmTimeLogger("AlgorithmProximalTrustRegion", self._optimization_problem.GetStep()):
                self._InitializeIteration()

                w = numpy.array(self.__control_field.data, dtype=numpy.float64).ravel()
                self.__obj_val = self.__objective.CalculateStandardizedValue(self.__control_field)
                gradient = numpy.array(self.__objective.CalculateStandardizedGradient().data, dtype=numpy.float64).ravel()
                if self.__previous_step is not None:
                    self.__model.Update(self.__previous_step, gradient - self.__previous_gradient)
                self.__model.NewIterate(w, gradient)
                riesz_gradient = self.__metric.Solve(gradient)
                regularizer_value = self.__regularizer.ValueAt(w)
                total_value = self.__obj_val + regularizer_value

                # Algorithm 3.7 at t = tau: absolute stationarity test, otherwise a relative certificate
                reference = ptr.CertifyProximalStep(w, riesz_gradient, self.__settings.tau, self.__metric, self.__regularizer, self.__settings.sigma, self.__operator_norm_squared, self.__warm_start.proximal, self.__settings.inner, self.__settings.stationarity_tolerance)
                if reference.status != "failed":
                    self.__warm_start.proximal = reference.multiplier

                self.__WriteIterationData(regularizer_value, total_value, reference)
                stationary = reference.status == "stationary"
                self.converged = self._convergence_criteria.IsConverged() or stationary
                self.Output()

                stop = self.converged
                if reference.status == "failed":
                    Kratos.Logger.PrintWarning(self.__class__.__name__, f"Stationarity test did not terminate within {self.__settings.inner.max_iterations} dual iterations [ U_tau = {reference.stationarity_bound} ]. Stopping.")
                    stop = True
                elif stationary:
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Stationarity certified: U_tau = {reference.stationarity_bound:.6e} <= {self.__settings.stationarity_tolerance:.6e}.")

                if not stop:
                    step = self.__TrustRegionTrials(w, gradient, riesz_gradient, total_value, reference)
                    if step is None:
                        # restore the model part state of the current iterate before stopping
                        self.__objective.CalculateStandardizedValue(self.__control_field, save_value=False)
                        stop = True
                    else:
                        self.__previous_step, self.__previous_gradient = step, gradient
                        self.ComputeControlUpdate(step)

                self._FinalizeIteration()
                ListLogger("Convergence info", self._convergence_criteria.GetInfo())
                if stop:
                    break

                self.UpdateControl()
                self._optimization_problem.AdvanceStep()

        return self.converged

    def __TrustRegionTrials(self, w: numpy.ndarray, gradient: numpy.ndarray, riesz_gradient: numpy.ndarray, total_value: float, reference: ptr.ProximalCertificate) -> 'numpy.ndarray | None':
        """Steps 2-4 of Algorithm 4.3, repeated at the same iterate until a trial is accepted."""
        info = {"num_trials": 0, "rho": 0.0, "step_norm": 0.0, "prox_calls": 0, "dual_iterations": 0, "model_step_iterations": 0, "model_step_used": 0}
        model_step_cache = {}
        previous_trial: 'tuple[numpy.ndarray, float] | None' = None
        for trial_index in range(1, self.__max_rejections + 2):
            trial = ptr.ComputeTrialStep(w, gradient, riesz_gradient, self.__metric, self.__regularizer, self.__model, self.__radius, self.__operator_norm_squared, self.__settings, self.__warm_start, reference, model_step_cache)
            info["num_trials"] = trial_index
            info["prox_calls"] += trial.prox_calls
            info["dual_iterations"] += trial.dual_iterations
            info["model_step_iterations"] += trial.model_step_iterations
            if trial.status != "ok" or not trial.predicted_reduction > 0.0:
                Kratos.Logger.PrintWarning(self.__class__.__name__, f"Could not compute a trial step with positive predicted reduction [ status = {trial.status}, pred = {trial.predicted_reduction} ]. Stopping.")
                return None

            trial_control = w + trial.step
            self.__cumulative_trials += 1
            if previous_trial is not None and numpy.array_equal(trial_control, previous_trial[0]):
                # a model step shorter than the reduced radius is proposed again; its value is known
                trial_value = previous_trial[1]
            else:
                trial_field = self.master_control.GetEmptyField()
                trial_field.data[:] = trial_control
                # store into the sub tensor adaptors which MasterControl.Update reads
                Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(trial_field, perform_store_data_recursively=False, copy=False).StoreData()
                trial_value = self.__objective.CalculateStandardizedValue(trial_field, save_value=False) + self.__regularizer.ValueAt(trial_control)
                self.__cumulative_evaluations += 1
                previous_trial = (trial_control, trial_value)

            rho = (total_value - trial_value) / trial.predicted_reduction
            if not math.isfinite(rho):
                rho = -math.inf
            used_radius = self.__radius
            accepted, self.__radius = ptr.UpdateRadius(rho, self.__radius, self.__trust_region_settings)
            step_norm = self.__metric.Norm(trial.step)
            if self.echo_level > 0:
                Kratos.Logger.PrintInfo(self.__class__.__name__, f"Trial {trial_index}: radius = {used_radius:.4e}, t = {trial.cauchy_t:.4e}, |d|_W = {step_norm:.4e}, pred = {trial.predicted_reduction:.4e}, ared = {total_value - trial_value:.4e}, rho = {rho:.4f}, model step = {trial.model_step_used}, {'accepted' if accepted else 'rejected'}.")
            if accepted:
                info.update({"rho": rho, "step_norm": step_norm, "model_step_used": int(trial.model_step_used)})
                self.__trial_info = info
                self.__accepted_control = trial_control
                return trial.step

        Kratos.Logger.PrintWarning(self.__class__.__name__, f"No trial accepted after {self.__max_rejections} rejections [ radius = {self.__radius} ]. Stopping.")
        return None

    def __WriteIterationData(self, regularizer_value: float, total_value: float, reference: ptr.ProximalCertificate) -> None:
        obj_info = self.__objective.GetInfo()
        buffered_data = self.algorithm_data.GetBufferedData()
        buffered_data["std_obj_value"] = obj_info["std_value"]
        buffered_data["rel_obj[%]"] = obj_info["rel_change [%]"]
        if "abs_change [%]" in obj_info:
            buffered_data["abs_obj[%]"] = obj_info["abs_change [%]"]
        buffered_data["regularizer_value"] = regularizer_value
        buffered_data["total_value"] = total_value
        buffered_data["stationarity_bound"] = reference.stationarity_bound
        buffered_data["stationarity_dual_iterations"] = reference.dual_iterations
        buffered_data["trust_region_radius"] = self.__radius
        buffered_data["model_norm_bound"] = self.__model.NormBounds()[1]
        buffered_data["cumulative_trials"] = self.__cumulative_trials
        buffered_data["cumulative_evaluations"] = self.__cumulative_evaluations
        for key, value in self.__trial_info.items():
            buffered_data[key] = value

        if self.echo_level > 0:
            DictLogger("Proximal trust-region info", {
                "total value": total_value,
                "regularizer value": regularizer_value,
                "U_tau": reference.stationarity_bound,
                "radius": self.__radius,
                "model norm bound": self.__model.NormBounds()[1]
            })

    def __ReadControlSettings(self, list_of_settings: Kratos.Parameters, control_names: 'list[str]') -> 'dict[str, tuple[Kratos.Parameters, ModelPartOperation | None]]':
        control_settings = {}
        for entry in list_of_settings.values():
            entry.RecursivelyValidateAndAssignDefaults(self.GetDefaultSubParameters("control_settings"))
            control_name = entry["control_name"].GetString()
            if control_name not in control_names:
                raise RuntimeError(f"\"control_settings\" refers to control \"{control_name}\" which is not used by the algorithm. Used controls:\n\t" + "\n\t".join(control_names))
            if control_name in control_settings:
                raise RuntimeError(f"Found more than one \"control_settings\" entry for control \"{control_name}\".")

            metric_type = entry["metric"]["type"].GetString()
            if metric_type not in ["euclidean", "lumped_mass", "h1"]:
                raise RuntimeError(f"Unsupported metric type \"{metric_type}\" for control \"{control_name}\". Supported: euclidean, lumped_mass, h1.")
            if metric_type == "h1" and entry["metric"]["length_scale"].GetDouble() <= 0.0:
                raise RuntimeError(f"The h1 metric of control \"{control_name}\" requires a positive \"length_scale\".")
            regularizer_type = entry["regularizer"]["type"].GetString()
            if regularizer_type not in ["none", "total_variation"]:
                raise RuntimeError(f"Unsupported regularizer type \"{regularizer_type}\" for control \"{control_name}\". Supported: none, total_variation.")
            if entry["regularizer"]["weight"].GetDouble() < 0.0:
                raise RuntimeError(f"The regularizer weight of control \"{control_name}\" must be non-negative.")
            if entry["control_scale"].GetDouble() <= 0.0:
                raise RuntimeError(f"The control scale of control \"{control_name}\" must be positive.")
            graph_type = entry["graph"]["type"].GetString()
            if graph_type not in ["default", "element_faces", "mesh_edges", "radius"]:
                raise RuntimeError(f"Unsupported graph type \"{graph_type}\" for control \"{control_name}\". Supported: default, element_faces, mesh_edges, radius.")
            if graph_type == "radius" and entry["graph"]["radius"].GetDouble() <= 0.0:
                raise RuntimeError(f"The graph type \"radius\" of control \"{control_name}\" requires a positive \"radius\".")
            edge_weighting = entry["graph"]["edge_weighting"].GetString()
            if edge_weighting not in ["unit", "inverse_distance"]:
                raise RuntimeError(f"Unsupported graph edge_weighting \"{edge_weighting}\" for control \"{control_name}\". Supported: unit, inverse_distance.")

            model_part_operation = None
            if metric_type != "euclidean" or regularizer_type != "none":
                model_part_names = entry["model_part_names"].GetStringArray()
                if len(model_part_names) == 0:
                    raise RuntimeError(f"\"model_part_names\" are required for the metric/regularizer of control \"{control_name}\".")
                model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"proximal_trust_region_{control_name}", model_part_names, False)
            control_settings[control_name] = (entry, model_part_operation)
        return control_settings

    def __ReadNumericalSettings(self, settings: Kratos.Parameters) -> None:
        inner = settings["inner_solver"]
        model = settings["model"]
        self.__settings = ptr.ProximalTrustRegionSettings(
            tau=settings["tau"].GetDouble(),
            sigma=settings["sigma"].GetDouble(),
            zeta=settings["zeta"].GetDouble(),
            stationarity_tolerance=settings["stationarity_tolerance"].GetDouble(),
            inner=ptr.InnerSolverSettings(inner["max_accelerated_iterations"].GetInt(), inner["max_iterations"].GetInt()),
            model_step_enabled=model["model_step"]["enabled"].GetBool(),
            model_step_max_iterations=model["model_step"]["max_iterations"].GetInt(),
            model_step_relative_tolerance=model["model_step"]["relative_tolerance"].GetDouble())

        trust_region = settings["trust_region"]
        self.__trust_region_settings = ptr.TrustRegionSettings(
            eta_1=trust_region["eta_1"].GetDouble(),
            eta_2=trust_region["eta_2"].GetDouble(),
            gamma_c=trust_region["gamma_c"].GetDouble(),
            gamma_e=trust_region["gamma_e"].GetDouble(),
            max_radius=trust_region["max_radius"].GetDouble())
        self.__initial_radius = trust_region["initial_radius"].GetDouble()
        self.__max_rejections = trust_region["max_rejections"].GetInt()

        self.__model_type = model["type"].GetString()
        self.__model_memory = model["memory"].GetInt()
        self.__initial_scaling = model["initial_scaling"].GetString()
        self.__min_curvature = model["min_curvature"].GetDouble()
        self.__max_curvature = model["max_curvature"].GetDouble()

        s, tr = self.__settings, self.__trust_region_settings
        checks = [
            (s.tau > 0.0, "tau > 0"),
            (0.0 < s.sigma < 1.0, "0 < sigma < 1"),
            (0.0 < s.zeta < 1.0, "0 < zeta < 1"),
            (s.stationarity_tolerance > 0.0, "stationarity_tolerance > 0"),
            (0.0 < tr.eta_1 < tr.eta_2 < 1.0, "0 < eta_1 < eta_2 < 1"),
            (0.0 < tr.gamma_c < 1.0 < tr.gamma_e, "0 < gamma_c < 1 < gamma_e"),
            (0.0 < self.__initial_radius <= tr.max_radius, "0 < initial_radius <= max_radius"),
            (self.__max_rejections >= 0, "max_rejections >= 0"),
            (self.__model_type in ["zero", "lbfgs", "custom"], "model type in [zero, lbfgs, custom]"),
            (self.__initial_scaling in ["secant", "inverse_secant"], "initial_scaling in [secant, inverse_secant]"),
            (self.__model_memory > 0, "model memory > 0"),
            (0.0 < self.__min_curvature < self.__max_curvature, "0 < min_curvature < max_curvature")
        ]
        for is_valid, msg in checks:
            if not is_valid:
                raise RuntimeError(f"Invalid {self.__class__.__name__} settings: {msg} is required.")

    def __PointGraphSettings(self, graph_settings: Kratos.Parameters, model_part_names: 'list[str]') -> Kratos.Parameters:
        """Graph settings for the point graph builder: "default" becomes mesh_edges, an empty source means the root model parts of the control."""
        settings = graph_settings.Clone()
        if settings["type"].GetString() == "default":
            settings["type"].SetString("mesh_edges")
        if len(settings["model_part_names"].GetStringArray()) == 0:
            root_names = sorted({self.model.GetModelPart(name).GetRootModelPart().FullName() for name in model_part_names})
            settings["model_part_names"].SetStringArray(root_names)
        return settings

    def __BuildOperators(self) -> None:
        """Assembles the block-diagonal metric, the stacked TV operator and the bound of ||T||^2."""
        empty_field = self.master_control.GetEmptyField()
        metric_blocks: 'list[numpy.ndarray | scipy.sparse.spmatrix]' = []
        rows, cols, vals, omegas, betas = [], [], [], [], []
        norm_bounds = [0.0]
        row_offset, col_offset = 0, 0

        for control, ta in zip(self.master_control.GetListOfControls(), empty_field.GetTensorAdaptors()):
            size = ta.data.size
            metric_settings, regularizer_settings, model_part_operation, inv_scale = None, None, None, 1.0
            if control.GetName() in self.__control_settings:
                entry, model_part_operation = self.__control_settings[control.GetName()]
                metric_settings, regularizer_settings = entry["metric"], entry["regularizer"]
                inv_scale = 1.0 / entry["control_scale"].GetDouble()

            if model_part_operation is None:
                metric_blocks.append(numpy.full(size, inv_scale ** 2))
                col_offset += size
                continue

            model_part = model_part_operation.GetModelPart()
            metric_type = metric_settings["type"].GetString()
            graph_settings = entry["graph"]
            graph_type = graph_settings["type"].GetString()
            if ta.GetContainer() == model_part.Elements and ta.data.ndim == 1:
                if graph_type not in ["default", "element_faces"]:
                    raise RuntimeError(f"The graph type \"{graph_type}\" of control \"{control.GetName()}\" is not available on elements. Supported: default, element_faces.")
                if graph_settings["edge_weighting"].GetString() != "unit":
                    raise RuntimeError(f"The \"edge_weighting\" of control \"{control.GetName()}\" applies to point graphs only.")
                graph = BuildElementFaceGraph(model_part)
                G, omega = ptr.JumpGradientOperator(graph.first_elements, graph.second_elements, graph.face_measures, graph.centroid_distances, size)
                measures = graph.element_measures
                graph_info = f"{graph.NumberOfElements()} elements, {graph.NumberOfInteriorFaces()} interior faces, {graph.number_of_boundary_faces} boundary faces"
            elif ta.GetContainer() == model_part.Conditions and ta.data.ndim in [1, 2]:
                if graph_type not in ["default", "mesh_edges", "radius"]:
                    raise RuntimeError(f"The graph type \"{graph_type}\" of control \"{control.GetName()}\" is not available on conditions. Supported: default, mesh_edges, radius.")
                if metric_type == "lumped_mass":
                    raise RuntimeError(f"The lumped_mass metric of control \"{control.GetName()}\" is not available on point conditions (no measure). Use euclidean or h1.")
                point_graph = BuildPointConditionGraph(model_part, self.__PointGraphSettings(graph_settings, entry["model_part_names"].GetStringArray()))
                number_of_components = ta.data.size // point_graph.number_of_points
                G, omega = ptr.GraphDifferenceOperator(point_graph.first_points, point_graph.second_points, point_graph.EdgeWeights(graph_settings["edge_weighting"].GetString()), point_graph.number_of_points, number_of_components)
                measures = numpy.ones(size)
                graph_info = f"{point_graph.number_of_points} points, {point_graph.NumberOfEdges()} edges, {point_graph.NumberOfIsolatedPoints()} isolated points, {number_of_components} components"
            else:
                raise RuntimeError(f"The metric/regularizer of control \"{control.GetName()}\" requires a scalar field on the elements or a field of shape (n,) or (n,c) on the conditions of \"{model_part.FullName()}\".")
            G = G * inv_scale

            if metric_type == "h1":
                length_scale = metric_settings["length_scale"].GetDouble()
                metric_blocks.append(scipy.sparse.diags(measures * inv_scale ** 2) + (length_scale ** 2) * (G.T @ scipy.sparse.diags(omega) @ G))
                bound = 1.0 / length_scale ** 2
            else:
                weights = (measures if metric_type == "lumped_mass" else numpy.ones(size)) * inv_scale ** 2
                metric_blocks.append(weights)
                bound = ptr.GershgorinOperatorNormSquaredBound(G, omega, weights)

            if regularizer_settings["type"].GetString() == "total_variation":
                coo = G.tocoo()
                rows.append(coo.row + row_offset)
                cols.append(coo.col + col_offset)
                vals.append(coo.data)
                omegas.append(omega)
                betas.append(numpy.full(omega.size, regularizer_settings["weight"].GetDouble()))
                row_offset += G.shape[0]
                norm_bounds.append(bound)

            Kratos.Logger.PrintInfo(self.__class__.__name__, f"Control \"{control.GetName()}\": {graph_info}, metric = {metric_type}, regularizer = {regularizer_settings['type'].GetString()}.")
            col_offset += size

        if all(isinstance(block, numpy.ndarray) for block in metric_blocks):
            self.__metric = ptr.DiagonalMetric(numpy.concatenate(metric_blocks))
        else:
            self.__metric = ptr.SparseMetric(scipy.sparse.block_diag([scipy.sparse.diags(block) if isinstance(block, numpy.ndarray) else block for block in metric_blocks], format="csc"))

        if row_offset > 0:
            G_total = scipy.sparse.csr_matrix((numpy.concatenate(vals), (numpy.concatenate(rows), numpy.concatenate(cols))), shape=(row_offset, col_offset))
            self.__regularizer = ptr.TotalVariationRegularizer(G_total, numpy.concatenate(omegas), numpy.concatenate(betas))
        else:
            self.__regularizer = ptr.ZeroRegularizer(col_offset)
        self.__operator_norm_squared = max(norm_bounds)

    def __CreateConvergenceCriteria(self, settings: Kratos.Parameters) -> ConvergenceCriterion:
        default_settings = Kratos.Parameters("""{
            "max_iter": 0,
            "type"    : "",
            "module"  : "KratosMultiphysics.OptimizationApplication.convergence_criteria",
            "settings": {}
        }""")
        settings.AddMissingParameters(default_settings)

        max_iter_params = Kratos.Parameters("""{
            "max_iter": """ + str(settings["max_iter"].GetInt()) + """
        }""")
        max_iter_conv_criteria = MaxIterConvCriterion(max_iter_params, self._optimization_problem)
        if settings["type"].GetString() == "":
            return max_iter_conv_criteria
        else:
            additional_conv_params = Kratos.Parameters("""{
                "type"    : "",
                "module"  : "",
                "settings": {}
            }""")
            additional_conv_params["type"].SetString(settings["type"].GetString())
            additional_conv_params["module"].SetString(settings["module"].GetString())
            additional_conv_params["settings"] = settings["settings"]
            additional_conv: ConvergenceCriterion = OptimizationComponentFactory(self.model, additional_conv_params, self._optimization_problem)

            combined_params = Kratos.Parameters("""{
                "operator": "or"
            }""")
            combined_conv_criteria = CombinedConvCriterion(self.model, combined_params, self._optimization_problem)
            combined_conv_criteria.Add(max_iter_conv_criteria)
            combined_conv_criteria.Add(additional_conv)
            return combined_conv_criteria
