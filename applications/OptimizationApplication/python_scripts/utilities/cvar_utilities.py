from typing import Optional
import numpy

import KratosMultiphysics as Kratos
from KratosMultiphysics.OptimizationApplication.controls.cvar_control import CVaRControl
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.response_function import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem


def NormalizeScenarioWeights(raw_scenario_weights: 'list[float]', n_scenarios: int) -> numpy.ndarray:
    """Validate and normalize scenario weights to sum to 1 (uniform when empty)."""
    if n_scenarios <= 0:
        raise RuntimeError(f"\"n_scenarios\" must be positive [ n_scenarios = {n_scenarios} ].")
    if len(raw_scenario_weights) > 0:
        if len(raw_scenario_weights) != n_scenarios:
            raise RuntimeError(f"\"scenario_weights\" size ({len(raw_scenario_weights)}) does not match scenario count ({n_scenarios}).")
        weights = numpy.asarray(raw_scenario_weights, dtype=numpy.float64)
        if numpy.any(weights < 0.0):
            raise RuntimeError("All \"scenario_weights\" must be non-negative.")
        weight_sum = float(numpy.sum(weights))
        if weight_sum <= 0.0:
            raise RuntimeError("Sum of \"scenario_weights\" must be positive.")
        return weights / weight_sum
    return numpy.full(n_scenarios, 1.0 / n_scenarios, dtype=numpy.float64)


def ComputeExactSampleVaRAndCVaR(scenario_values: numpy.ndarray, scenario_weights: numpy.ndarray, confidence_level: float, tail: str = "upper") -> 'tuple[float, float]':
    """Compute exact weighted sample VaR and CVaR for the given confidence level and tail."""
    if not (0.0 < confidence_level < 1.0):
        raise RuntimeError(f"\"confidence_level\" must be strictly between 0 and 1 [ confidence_level = {confidence_level} ].")
    if tail not in ["upper", "lower"]:
        raise RuntimeError(f"Unsupported \"tail\" = \"{tail}\". Supported: \"upper\", \"lower\".")

    tail_sign = 1.0 if tail == "upper" else -1.0
    tail_fraction = 1.0 - confidence_level
    losses = tail_sign * scenario_values
    order = numpy.argsort(losses)
    sorted_losses = losses[order]
    sorted_weights = scenario_weights[order]
    cum_weights = numpy.cumsum(sorted_weights)
    var_index = int(numpy.searchsorted(cum_weights, confidence_level, side="left"))
    var_index = min(var_index, sorted_losses.size - 1)
    var_loss = float(sorted_losses[var_index])
    cvar_loss = var_loss + (1.0 / tail_fraction) * float(numpy.dot(scenario_weights, numpy.maximum(0.0, losses - var_loss)))
    return tail_sign * var_loss, tail_sign * cvar_loss


def EvaluateCVaRAndWeights(scenario_values: numpy.ndarray, scenario_weights: numpy.ndarray, alpha: float, confidence_level: float, smoothing_lambda: float, tail: str = "upper") -> 'tuple[float, numpy.ndarray, float, float]':
    """Evaluate Rockafellar-Uryasev CVaR (SoftPlus when smoothing_lambda > 0, else hinge) and gradients."""
    if not (0.0 < confidence_level < 1.0):
        raise RuntimeError(f"\"confidence_level\" must be strictly between 0 and 1 [ confidence_level = {confidence_level} ].")
    if smoothing_lambda < 0.0:
        raise RuntimeError(f"\"smoothing_lambda\" must be non-negative [ smoothing_lambda = {smoothing_lambda} ].")
    if tail not in ["upper", "lower"]:
        raise RuntimeError(f"Unsupported \"tail\" = \"{tail}\". Supported: \"upper\", \"lower\".")

    tail_sign = 1.0 if tail == "upper" else -1.0
    tail_fraction = 1.0 - confidence_level
    shifted = tail_sign * (scenario_values - alpha)

    if smoothing_lambda > 0.0:
        u = shifted / smoothing_lambda + numpy.log(tail_fraction)
        softplus_u = numpy.maximum(u, 0.0) + numpy.log1p(numpy.exp(-numpy.abs(u)))
        sigmoid_u = numpy.where(u >= 0.0, 1.0 / (1.0 + numpy.exp(-u)), numpy.exp(u) / (1.0 + numpy.exp(u)))
        value = alpha + tail_sign * (smoothing_lambda / tail_fraction) * float(numpy.dot(scenario_weights, softplus_u))
        tail_mass = float(numpy.dot(scenario_weights, sigmoid_u))
        gamma = (scenario_weights / tail_fraction) * sigmoid_u
    else:
        excess = numpy.maximum(0.0, shifted)
        active = shifted > 0.0
        value = alpha + tail_sign * (1.0 / tail_fraction) * float(numpy.dot(scenario_weights, excess))
        tail_mass = float(numpy.sum(scenario_weights[active]))
        gamma = numpy.where(active, scenario_weights / tail_fraction, 0.0)

    dF_dalpha = 1.0 - float(numpy.sum(gamma))
    return float(value), gamma, float(dF_dalpha), tail_mass


def ComputeCVaRDiagnostics(scenario_values: numpy.ndarray, scenario_weights: numpy.ndarray, alpha: float, confidence_level: float, dF_dalpha: float, tail_mass: float, tail: str = "upper") -> 'dict[str, float]':
    """Build summary diagnostics for CVaR threshold, exact VaR/CVaR, tail mass, and scenario extremes."""
    exact_var, exact_cvar = ComputeExactSampleVaRAndCVaR(scenario_values, scenario_weights, confidence_level, tail)
    return {
        "cvar_threshold": float(alpha),
        "exact_sample_var": float(exact_var),
        "exact_sample_cvar": float(exact_cvar),
        "tail_probability_mass": float(tail_mass),
        "dF_dalpha": float(dF_dalpha),
        "saa_mean": float(numpy.dot(scenario_weights, scenario_values)),
        "worst_scenario_value": float(numpy.max(scenario_values) if tail == "upper" else numpy.min(scenario_values))
    }


def AccumulateCVaRGradients(
    sub_responses: 'list[ResponseFunction]',
    gamma: numpy.ndarray,
    dF_dalpha: float,
    cvar_variable: SupportedSensitivityFieldVariableTypes,
    cvar_container,
    physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]',
    optimization_problem: OptimizationProblem,
    extra_capture_variable: Optional[SupportedSensitivityFieldVariableTypes] = None
) -> 'list[numpy.ndarray]':
    """Accumulate weighted child scenario gradients and write dF_dalpha to the matching CVaR container."""
    for combined_ta in physical_variable_gradient_map.values():
        combined_ta.data[:] = 0.0
        Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(combined_ta, perform_store_data_recursively=False, copy=False).StoreData()

    # Exclude all CVaRControl containers so child responses never receive auxiliary threshold nodes.
    excluded_containers = {
        ctrl.GetEmptyField().GetContainer()
        for ctrl in optimization_problem.GetListOfControls()
        if isinstance(ctrl, CVaRControl)
    }
    excluded_containers.add(cvar_container)

    captured_grads: 'list[numpy.ndarray]' = []
    for weight, sub_response in zip(gamma, sub_responses):
        if weight == 0.0 and extra_capture_variable is None:
            continue

        sub_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]' = {}
        sub_vars = sub_response.GetImplementedPhysicalKratosVariables()
        for physical_variable, combined_ta in physical_variable_gradient_map.items():
            if physical_variable in sub_vars:
                filtered_tas = [ta.Clone() for ta in combined_ta.GetTensorAdaptors() if ta.GetContainer() not in excluded_containers]
                if len(filtered_tas) > 0:
                    sub_map[physical_variable] = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
                        filtered_tas, perform_collect_data_recursively=False, perform_store_data_recursively=False
                    )

        if len(sub_map) > 0:
            sub_response.CalculateGradient(sub_map)
            for physical_variable, sub_combined_ta in sub_map.items():
                Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(sub_combined_ta, perform_collect_data_recursively=False, copy=False).CollectData()
                if extra_capture_variable is not None and physical_variable == extra_capture_variable:
                    captured_grads.append(numpy.array(sub_combined_ta.data[:], dtype=numpy.float64))
                if weight != 0.0:
                    target_tas = physical_variable_gradient_map[physical_variable].GetTensorAdaptors()
                    for sub_ta in sub_combined_ta.GetTensorAdaptors():
                        for target_ta in target_tas:
                            if target_ta.GetContainer() == sub_ta.GetContainer():
                                target_ta.data[:] += float(weight) * sub_ta.data[:]
                                break

    if cvar_variable in physical_variable_gradient_map:
        for target_ta in physical_variable_gradient_map[cvar_variable].GetTensorAdaptors():
            if target_ta.GetContainer() == cvar_container:
                target_ta.data[0] = float(dF_dalpha)
                break

    for combined_ta in physical_variable_gradient_map.values():
        Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(combined_ta, perform_collect_data_recursively=False, copy=False).CollectData()

    return captured_grads
