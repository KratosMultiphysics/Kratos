#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   License: BSD License (kratos/license.txt)
#
"""Orchestrate an isolated predictor and an accepted two-fluid step."""

import copy
import json
import math
import time as wall_time
from dataclasses import dataclass

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import ACCEPTED_P1_HISTORY_STRATEGIES
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_transport_diagnostics import measure_geometry


@dataclass
class PredictorContext:
    """Independent predictor objects supplied by the application factory."""

    lifecycle: object
    linear_solver: object
    settings: object
    before_solve: object = None
    energy_diagnostics: object = None
    close: object = None


def _node_values(part, variables):
    def value(node, variable, step):
        data = node.GetSolutionStepValue(variable, step)
        try:
            return tuple(data)
        except TypeError:
            return data

    return {node.Id: (node.X, node.Y, node.Z,
                      tuple(value(node, variable, step)
                            for variable in variables for step in range(part.GetBufferSize())))
            for node in part.Nodes}


def _validate_predictor(accepted, predictor, linear_solver, predictor_solver):
    if (predictor is accepted or predictor.model is accepted.model or predictor.root == accepted.root or
            predictor.transport is accepted.transport or predictor_solver is linear_solver):
        raise ValueError("Predictor model, transport and linear solver must be independent")
    if accepted.export_lifecycle_state() != predictor.export_lifecycle_state():
        raise ValueError("Predictor lifecycle history does not match the accepted checkpoint")
    if accepted._diagnostic_settings != predictor._diagnostic_settings:
        raise ValueError("Predictor transport diagnostics must match the accepted configuration")
    for variable in (KM.TIME, KM.DELTA_TIME):
        if (accepted.root.ProcessInfo[variable] != predictor.root.ProcessInfo[variable] or
                accepted.transport.part.ProcessInfo[variable] != predictor.transport.part.ProcessInfo[variable]):
            raise ValueError("Predictor process time differs from the accepted checkpoint")
    if list(accepted.root.ProcessInfo[KM.BDF_COEFFICIENTS]) != list(predictor.root.ProcessInfo[KM.BDF_COEFFICIENTS]):
        raise ValueError("Predictor BDF coefficients differ from the accepted checkpoint")
    fluid_variables = (KM.VELOCITY, KM.PRESSURE, KM.BODY_FORCE, KM.MESH_VELOCITY, KM.ACCELERATION)
    for variable in fluid_variables:
        if accepted.root.HasNodalSolutionStepVariable(variable) != predictor.root.HasNodalSolutionStepVariable(variable):
            raise ValueError("Predictor fluid historical variables differ from accepted variables")
    fluid_variables = tuple(variable for variable in fluid_variables
                            if accepted.root.HasNodalSolutionStepVariable(variable))
    if (_node_values(accepted.root, fluid_variables) != _node_values(predictor.root, fluid_variables)):
        raise ValueError("Predictor fluid nodal histories differ from accepted histories")
    if (_node_values(accepted.transport.part, (KM.DISTANCE, KM.VELOCITY)) !=
            _node_values(predictor.transport.part, (KM.DISTANCE, KM.VELOCITY))):
        raise ValueError("Predictor level-set mesh or histories differ from accepted histories")
    for part, other in zip((accepted.water, accepted.air), (predictor.water, predictor.air)):
        if part is None or other is None:
            if part is not other:
                raise ValueError("Predictor phase patches differ from accepted patches")
            continue
        if {node.Id for node in part.Nodes} != {node.Id for node in other.Nodes}:
            raise ValueError("Predictor phase nodes differ from accepted phase nodes")
        for node in part.Nodes:
            other_node = other.GetNode(node.Id)
            if node is other_node:
                raise ValueError("Predictor and accepted phase nodes are shared")
            for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                if node.IsFixed(variable) != other_node.IsFixed(variable):
                    raise ValueError("Predictor boundary constraints differ from accepted constraints")
    for phase, other in zip(accepted.phases, predictor.phases):
        if phase is None or other is None:
            if phase is not other:
                raise ValueError("Predictor active phases differ from accepted phases")
            continue
        if {element.Id for element in phase.Elements} != {element.Id for element in other.Elements}:
            raise ValueError("Predictor active geometry differs from accepted geometry")
    if getattr(accepted, "fluid_model", "two_phase") == "one_phase":
        for lifecycle in (accepted, predictor):
            water_ids = {node.Id for node in lifecycle.water.Nodes}
            if any(node.Id not in water_ids for node in lifecycle.computing.Nodes):
                raise ValueError("One-phase computing model part contains non-water nodes")
            if any(node.IsFixed(KM.PRESSURE) for node in lifecycle.computing.Nodes):
                raise ValueError("One-phase free surface requires no fixed pressure DOF")


def _sample_nodes(lifecycle):
    sampler = lifecycle.make_level_set_velocity_sampler()
    samples = {}
    transport = lifecycle.transport
    solids = getattr(transport, "fixed_solids", ())
    if hasattr(sampler, "sample_nodes") and not solids:
        values = sampler.sample_nodes(lifecycle.transport.part, lifecycle.tolerance)
        return {(node.X, node.Y): tuple(value[d] for d in range(2))
                for node, value in zip(lifecycle.transport.part.Nodes, values)}
    for node in lifecycle.transport.part.Nodes:
        if solids and (CFD.FixedSolidContainsInteriorPoint(solids, (node.X, node.Y)) or
                       (getattr(transport, "solid_boundary_velocity", "no_slip") == "no_slip" and
                        node.Id in getattr(transport, "_solid_boundary_node_ids", ()))):
            samples[(node.X, node.Y)] = (0.0, 0.0)
            continue
        distance = node.GetSolutionStepValue(KM.DISTANCE)
        phases = ((0, 1) if abs(distance) <= lifecycle.tolerance else
                  ((0,) if distance < 0.0 else (1,)))
        values = [sampler(node.X, node.Y, phase) for phase in phases]
        samples[(node.X, node.Y)] = tuple(sum(value[d] for value in values) / len(values) for d in range(2))
    return samples


def _contour(lifecycle):
    return list(lifecycle._accepted_contour)


def _areas(lifecycle):
    measurements = (lifecycle.measure_geometry((1.0, 1.0), 0.0) if hasattr(lifecycle, "measure_geometry")
                    else measure_geometry(lifecycle.phases, lifecycle.geometry, (1.0, 1.0), 0.0))
    if getattr(lifecycle, "fluid_model", "two_phase") == "one_phase":
        return {"water": measurements["water"]["area"]}
    return {phase: measurements[phase]["area"] for phase in ("water", "air")}


class TwoFluidInterfaceTimeCoupling:
    """Select staggered or isolated two-solve interface stepping.

    The factory is responsible for independently restoring the complete Kratos
    model, transport and driver processes; see the accompanying documentation.
    """

    def __init__(self, lifecycle, interface_time_coupling="staggered", predictor_factory=None,
                 convection_solver_factory=None, convection_predictor_transport="midpoint"):
        if interface_time_coupling not in ("staggered", "predictor_corrector", "predicted_velocity", "convection_predictor"):
            raise ValueError("Unknown interface_time_coupling")
        if (getattr(lifecycle, "history_transfer_strategy", None) in ACCEPTED_P1_HISTORY_STRATEGIES and
                interface_time_coupling != "convection_predictor"):
            raise ValueError("accepted_p1_harmonic requires convection_predictor coupling")
        if interface_time_coupling in ("predictor_corrector", "predicted_velocity") and not callable(predictor_factory):
            raise ValueError("Two-solve interface coupling requires an independent predictor factory")
        if interface_time_coupling == "convection_predictor" and (
                lifecycle.fluid_model != "one_phase" or lifecycle.fluid_element != "qsvms"):
            raise ValueError("convection_predictor requires one_phase and qsvms")
        if convection_predictor_transport not in ("midpoint", "predicted"):
            raise ValueError("convection_predictor_transport must be midpoint or predicted")
        if interface_time_coupling != "convection_predictor" and convection_predictor_transport != "midpoint":
            raise ValueError("convection_predictor_transport requires convection_predictor coupling")
        restored_mode = getattr(lifecycle, "_interface_time_coupling", None)
        if restored_mode is not None and restored_mode != interface_time_coupling:
            raise ValueError("Interface coupling does not match the restored checkpoint")
        if interface_time_coupling == "convection_predictor":
            restored_transport = getattr(lifecycle, "_convection_predictor_transport", None)
            if restored_transport is not None and restored_transport != convection_predictor_transport:
                raise ValueError("Convection predictor transport does not match the restored checkpoint")
            lifecycle._interface_time_coupling = interface_time_coupling
            lifecycle._convection_predictor_transport = convection_predictor_transport
        self.lifecycle = lifecycle
        self.mode = interface_time_coupling
        self.predictor_factory = predictor_factory
        self.convection_solver_factory = convection_solver_factory
        self.convection_predictor_transport = convection_predictor_transport
        self.diagnostics = None

    def advance(self, time, linear_solver, settings, before_solve=None, energy_diagnostics=None):
        """Advance one physical step and return residual and history-transfer counts."""
        accepted = self.lifecycle
        if getattr(accepted, "regularize_gap_transport_velocity", False):
            accepted._transport_regularization_samplers = []
        if self.mode == "staggered":
            _, counts = accepted.prepare_solution_step(time)
            residual = accepted.solve_solution_step(linear_solver, settings, before_solve)
            self.diagnostics = {"time": time, "fluid_solves": 1,
                                "accepted_transport": accepted.transport_diagnostics,
                                "accepted_convergence": getattr(accepted, "convergence_diagnostics", None)}
            if getattr(accepted, "regularize_gap_transport_velocity", False):
                self.diagnostics["transport_regularization"] = {"accepted": accepted.transport_regularization_diagnostics()}
            if energy_diagnostics is not None:
                self.diagnostics["accepted_energy"] = energy_diagnostics(accepted)
            return residual, counts

        if self.mode == "convection_predictor":
            from KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor import calculate_predictor
            started = wall_time.perf_counter()
            previous_sampler = accepted.make_level_set_velocity_sampler()
            if getattr(accepted, "history_transfer_strategy", None) in ACCEPTED_P1_HISTORY_STRATEGIES:
                accepted.cache_accepted_p1_extension(previous_sampler)
            convection_solver = self.convection_solver_factory() if self.convection_solver_factory else None
            if convection_solver is linear_solver:
                raise ValueError("Convection predictor requires a separate linear solver")
            predictor_started = wall_time.perf_counter()
            try:
                water_sampler, timings = calculate_predictor(accepted, time, settings, convection_solver)
            finally:
                if hasattr(accepted, "_record_stage_timing"):
                    accepted._record_stage_timing("convection_predictor", wall_time.perf_counter() - predictor_started)
            extension = accepted._interface_velocity_extension(water_sampler)
            if self.convection_predictor_transport == "predicted":
                transport_sampler = extension
            else:
                def transport_sampler(x, y, phase):
                    previous = previous_sampler(x, y, phase)
                    predicted = extension(x, y, phase)
                    return tuple(0.5*(previous[d] + predicted[d]) for d in range(2))

            if (self.convection_predictor_transport == "midpoint" and
                    hasattr(previous_sampler, "sample_nodes") and hasattr(extension, "sample_nodes")):
                def sample_nodes(part, tolerance):
                    previous = previous_sampler.sample_nodes(part, tolerance)
                    predicted = extension.sample_nodes(part, tolerance)
                    return [[0.5*(a[d]+b[d]) for d in range(2)] + [0.0]
                            for a, b in zip(previous, predicted)]
                transport_sampler.sample_nodes = sample_nodes

            _, counts = accepted.prepare_solution_step(time, convection_velocity_sampler=transport_sampler)
            residual = accepted.solve_solution_step(linear_solver, settings, before_solve)
            self.diagnostics = {"time": time, "fluid_solves": 1, "convection_solves": 1,
                                "convection_predictor_transport": self.convection_predictor_transport,
                                "accepted_transport": accepted.transport_diagnostics,
                                "accepted_convergence": getattr(accepted, "convergence_diagnostics", None),
                                "total_step_seconds": wall_time.perf_counter()-started, **timings}
            if getattr(accepted, "regularize_gap_transport_velocity", False):
                records = accepted.transport_regularization_diagnostics()
                self.diagnostics["transport_regularization"] = {"accepted": records[:1], "predicted": records[1:]}
            if energy_diagnostics is not None:
                self.diagnostics["accepted_energy"] = energy_diagnostics(accepted)
            return residual, counts

        # Capture these before the factory runs. A factory must not mutate accepted.
        original = _contour(accepted)
        previous_velocity = _sample_nodes(accepted)
        previous_velocity_diagnostics = accepted.level_set_velocity_diagnostics
        context = self.predictor_factory(accepted)
        if not isinstance(context, PredictorContext):
            raise TypeError("Predictor factory must return a PredictorContext")
        predictor = context.lifecycle
        try:
            if (json.loads(context.settings.WriteJsonString()) != json.loads(settings.WriteJsonString())):
                raise ValueError("Predictor and accepted solver settings must match")
            _validate_predictor(accepted, predictor, linear_solver, context.linear_solver)
            if getattr(accepted, "fluid_model", "two_phase") == "one_phase" and self.mode == "predicted_velocity":
                predictor.prepare_fixed_geometry_predictor(time)
            else:
                predictor.prepare_solution_step(time)
            predictor.solve_solution_step(context.linear_solver, context.settings, context.before_solve)
            predictor_convergence = getattr(predictor, "convergence_diagnostics", None)
            predicted_contour = _contour(predictor)
            predicted_areas = _areas(predictor)
            predictor_diagnostics = predictor.transport_diagnostics
            predictor_energy = (context.energy_diagnostics(predictor)
                                if context.energy_diagnostics is not None else None)
            if getattr(accepted, "regularize_gap_transport_velocity", False):
                predictor._transport_regularization_samplers = []
            predicted_velocity = _sample_nodes(predictor)
            predicted_regularization = (predictor.transport_regularization_diagnostics()
                if getattr(accepted, "regularize_gap_transport_velocity", False) else [])
            predicted_velocity_diagnostics = predictor.level_set_velocity_diagnostics
            if previous_velocity.keys() != predicted_velocity.keys():
                raise ValueError("Predictor and accepted level-set coordinates must match")
            midpoint = {point: tuple((a + b) / 2.0 for a, b in zip(previous_velocity[point], velocity))
                        for point, velocity in predicted_velocity.items()}
            transport_velocity = predicted_velocity if self.mode == "predicted_velocity" else midpoint
            velocity_change = {point: tuple(midpoint[point][d] - velocity[d] for d in range(2))
                               for point, velocity in previous_velocity.items()}
        finally:
            if context.close is not None:
                context.close()

        def transport_sampler(x, y, phase):
            return transport_velocity[(x, y)]

        # The staggered lifecycle publishes diagnostics during prepare; hold
        # them privately until the corrected fluid solve has succeeded.
        old_diagnostics = copy.deepcopy(accepted._transport_diagnostics)
        old_cumulative = copy.deepcopy(accepted._diagnostic_cumulative)
        try:
            _, counts = accepted.prepare_solution_step(time, convection_velocity_sampler=transport_sampler)
            pending_diagnostics = accepted._transport_diagnostics
            pending_cumulative = accepted._diagnostic_cumulative
            accepted._transport_diagnostics = old_diagnostics
            accepted._diagnostic_cumulative = old_cumulative
            residual = accepted.solve_solution_step(linear_solver, settings, before_solve)
        except Exception:
            accepted._transport_diagnostics = old_diagnostics
            accepted._diagnostic_cumulative = old_cumulative
            raise
        accepted._transport_diagnostics = pending_diagnostics
        accepted._diagnostic_cumulative = pending_cumulative
        corrected_contour = _contour(accepted)
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components
        def search(contour):
            segments = [((a[0], a[1], 0.0), (b[0], b[1], 0.0))
                        for chain in contour_components(contour) for a, b in zip(chain, chain[1:])]
            return CFD.PiecewiseLinearInterfaceSearch(segments)
        predicted_search, corrected_search = search(predicted_contour), search(corrected_contour)
        displacements = [{"x": x, "y": y, "predicted": predicted_search.Closest((x, y, 0.0))[0],
                          "corrected": corrected_search.Closest((x, y, 0.0))[0]}
                         for chain in contour_components(original) for x, y in chain]
        for item in displacements:
            item["corrected_minus_predicted"] = item["corrected"] - item["predicted"]
        self.diagnostics = {
            "time": time, "fluid_solves": 2,
            "original_interface": original, "predicted_interface": predicted_contour,
            "corrected_interface": corrected_contour, "interface_displacement": displacements,
            "predicted_areas": predicted_areas, "corrected_areas": _areas(accepted),
            "midpoint_minus_previous_velocity": [
                {"x": point[0], "y": point[1], "value": value}
                for point, value in sorted(velocity_change.items())],
            "max_midpoint_velocity_change": max((math.hypot(*value) for value in velocity_change.values()), default=0.0),
            "predictor_transport": predictor_diagnostics, "accepted_transport": accepted.transport_diagnostics,
            "predictor_convergence": predictor_convergence,
            "accepted_convergence": getattr(accepted, "convergence_diagnostics", None),
            "level_set_velocity_strategy": accepted.level_set_velocity_strategy,
            "previous_interface_velocity": previous_velocity_diagnostics,
            "predicted_interface_velocity": predicted_velocity_diagnostics,
            "predictor_energy": predictor_energy,
            "accepted_energy": energy_diagnostics(accepted) if energy_diagnostics is not None else None,
        }
        if getattr(accepted, "regularize_gap_transport_velocity", False):
            self.diagnostics["transport_regularization"] = {
                "accepted": accepted.transport_regularization_diagnostics(), "predicted": predicted_regularization}
        if self.mode == "predicted_velocity":
            transport_change = {point: tuple(transport_velocity[point][d] - velocity[d] for d in range(2))
                                for point, velocity in previous_velocity.items()}
            self.diagnostics["transport_velocity_strategy"] = "predicted_velocity"
            self.diagnostics["transport_minus_previous_velocity"] = [
                {"x": point[0], "y": point[1], "value": value}
                for point, value in sorted(transport_change.items())]
            self.diagnostics["max_transport_velocity_change"] = max(
                (math.hypot(*value) for value in transport_change.values()), default=0.0)
        return residual, counts
