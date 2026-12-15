#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   License: BSD License (kratos/license.txt)
#
"""Experimental fixed-grid two-fluid level-set and QSVMS lifecycle."""
import math
import copy
import time as wall_time

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics.FluidDynamicsApplication.moving_gap_navier_stokes_solver import (
    create_qsvms_picard_strategy, qsvms_picard_convergence_diagnostics)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
    extract_general_contour_components)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import (
    ACCEPTED_P1_HISTORY_STRATEGIES, PhaseHistory, make_current_phase_velocity_sampler, transfer_phase_histories,
    transfer_physical_velocity_histories)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_transport_diagnostics import (
    measure_level_set)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_velocity import (
    InterfaceVelocityExtension, WaterNormalVelocityExtension, phase_densities)
from KratosMultiphysics.FluidDynamicsApplication.volume_feedback import (
    advance_water_target, accumulate_source_work, calculate_feedback, calculate_one_phase_feedback,
    parse_mass_source_relaxation_time)
from KratosMultiphysics.FluidDynamicsApplication.adaptive_transport_time_step import bdf_coefficients

_DEFAULT_GAP_BASIS_SETTINGS = {"enabled": False, "strategy": "exponential", "onset_distance_factor": 1.0,
                               "decay_length_factor": 1.0, "regularize_velocity": True, "regularize_pressure": False}


def _fixed_solid_key(solids):
    return tuple(tuple(tuple(point) for point in polygon) for polygon in (solids or ()))


class _MovingGapLifecycleBase:
    """Rebuild two independent Q1 phase views and solve with BDF1/BDF2.

    The two input patches must contain complete, independent Cartesian grids
    with preassigned materials, DOFs and wall constraints. The level-set
    transport must already be initialized at the fluid model's current time.
    This is an experimental nonconservative formulation with optional
    one-phase advective flux corrections on connectors and the free surface.
    ``physical_velocity`` samples the previous physical phase; optional
    ``phase_specific_extension`` uses each phase's prior parent field, with
    extrapolation bounded to one cell width. ``accepted_p1_harmonic`` reuses
    accepted standard P1 harmonic fields for newly activated nodes in the
    body-fitted one-phase convection-predictor workflow.
    ``projected_accepted_p1_harmonic`` also projects the histories locally
    where the rebuild changes physical water-piece ownership. A failed operation leaves the
    model unusable until restored by the caller.
    ``water_boundary_flux`` returns the outward-positive water flux through
    fixed external inlet and outlet boundaries at the accepted state; it must
    exclude the moving free surface. If omitted, the target volume is fixed.
    """

    def __init__(self, model, water, air, transport, dt, coupling_properties_id, *,
                 tolerance=1e-10, history_transfer_strategy="physical_velocity", transport_diagnostics=False,
                 level_set_velocity_strategy="phase_specific", mass_source=False,
                 water_boundary_flux=None, allow_open_top_mass_source=False, fluid_model="two_phase",
                 harmonic_solid_walls=("left", "right", "bottom"), harmonic_extension_layers=None,
                 fluid_element="qsvms", mass_source_strategy="instantaneous",
                 mass_source_relaxation_time=0.05, mass_source_distribution="gap_only",
                 compensate_cleanup_mass_loss=True, regularize_gap_transport_velocity=False,
                 max_transport_extrapolation_distance=1.0, gap_basis_regularization_settings=None,
                 solid_mesh_type="immersed", tank_wall_conditions=("slip", "slip", "slip", "open"),
                 solid_wall_condition="no_slip", harmonic_extension_type="gap_sbm",
                 allow_partially_filled_parents=False, minimum_parent_water_fraction=0.7,
                 convection_predictor_weak_no_slip=False, adaptive_parent_eligibility=False,
                 gap_advective_flux=False, surface_tension_enabled=False,
                 surface_tension_coefficient=0.073):
        if not isinstance(gap_advective_flux, bool):
            raise ValueError("gap_advective_flux must be a boolean")
        if gap_advective_flux:
            if fluid_model != "one_phase" or fluid_element != "qsvms":
                raise ValueError("Gap advective flux requires one-phase QSVMS")
            if not hasattr(CFD, "GAP_ADVECTIVE_FLUX"):
                raise RuntimeError("Build and install FluidDynamicsApplication with GAP_ADVECTIVE_FLUX")
        self.gap_advective_flux = gap_advective_flux
        if not isinstance(surface_tension_enabled, bool):
            raise ValueError("surface_tension_enabled must be a boolean")
        if (isinstance(surface_tension_coefficient, bool) or
                not isinstance(surface_tension_coefficient, (int, float)) or
                not math.isfinite(surface_tension_coefficient) or surface_tension_coefficient < 0.0):
            raise ValueError("Surface tension coefficient must be finite and nonnegative")
        self.surface_tension_coefficient = float(surface_tension_coefficient) if surface_tension_enabled else 0.0
        self.surface_tension_time_step = math.inf
        self._surface_tension = None
        if self.surface_tension_coefficient:
            if (fluid_model != "one_phase" or fluid_element != "qsvms" or solid_mesh_type != "body_fitted" or
                    getattr(transport, "level_set_mesh_type", None) != "body_fitted" or
                    not getattr(transport, "fixed_solids", None)):
                raise ValueError("Surface tension requires body-fitted one-phase QSVMS with fixed solids")
            from KratosMultiphysics.FluidDynamicsApplication.one_phase_surface_tension import (
                OnePhaseSurfaceTension, capillary_time_step)
            self._surface_tension = OnePhaseSurfaceTension(transport.part)
            self.surface_tension_time_step = capillary_time_step(water, transport.part, self.surface_tension_coefficient)
        if not isinstance(adaptive_parent_eligibility, bool):
            raise ValueError("adaptive_parent_eligibility must be a boolean")
        self.adaptive_parent_eligibility = adaptive_parent_eligibility
        if not isinstance(convection_predictor_weak_no_slip, bool):
            raise ValueError("convection_predictor_weak_no_slip must be a boolean")
        self.convection_predictor_weak_no_slip = convection_predictor_weak_no_slip
        if not isinstance(allow_partially_filled_parents, bool):
            raise ValueError("allow_partially_filled_parents must be a boolean")
        if (isinstance(minimum_parent_water_fraction, bool) or
                not isinstance(minimum_parent_water_fraction, (int, float)) or
                not math.isfinite(minimum_parent_water_fraction) or
                not 0.0 < minimum_parent_water_fraction <= 1.0):
            raise ValueError("minimum_parent_water_fraction must be in (0, 1]")
        if adaptive_parent_eligibility and (not allow_partially_filled_parents or minimum_parent_water_fraction < .1):
            raise ValueError("Adaptive parents require partially filled parents and a standard fraction of at least 0.1")
        if allow_partially_filled_parents and fluid_model != "one_phase":
            raise ValueError("Partially filled parents require one-phase flow")
        self.allow_partially_filled_parents = allow_partially_filled_parents
        self.minimum_parent_water_fraction = float(minimum_parent_water_fraction)
        if harmonic_extension_type not in ("gap_sbm", "standard_p1"):
            raise ValueError("Invalid harmonic_extension_type")
        if harmonic_extension_type == "standard_p1" and (solid_mesh_type != "body_fitted" or
                getattr(transport, "level_set_mesh_type", None) != "body_fitted" or fluid_model != "one_phase"):
            raise ValueError("standard_p1 requires one phase and body-fitted solid and level-set meshes")
        self.harmonic_extension_type = harmonic_extension_type
        self._standard_p1_harmonic = None
        self._accepted_p1_transport_cache = None
        if solid_mesh_type not in ("immersed", "body_fitted"):
            raise ValueError("solid_mesh_type must be immersed or body_fitted")
        if solid_wall_condition not in ("no_slip", "slip"):
            raise ValueError("solid_wall_condition must be no_slip or slip")
        if (getattr(transport, "fixed_solids", None) and
                getattr(transport, "solid_boundary_velocity", "no_slip") != solid_wall_condition):
            raise ValueError("Solid fluid and level-set wall conditions must match")
        if solid_wall_condition == "slip" and getattr(transport, "fixed_solids", None):
            from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import fixed_solid_normal_axes
            fixed_solid_normal_axes(transport.fixed_solids, 0.0, 0.0, tolerance)
        if (len(tank_wall_conditions) != 4 or
                any(value not in ("slip", "no_slip", "open") for value in tank_wall_conditions)):
            raise ValueError("Tank wall conditions must describe left, right, bottom and top")
        if solid_mesh_type == "body_fitted" and (not getattr(transport, "fixed_solids", None) or
                getattr(transport, "level_set_mesh_type", None) != "body_fitted" or fluid_model != "one_phase"):
            raise ValueError("Body-fitted solids require one phase, fixed solids and a fitted level-set mesh")
        self.solid_mesh_type = solid_mesh_type
        self.solid_wall_condition = solid_wall_condition
        self.tank_wall_conditions = tuple(tank_wall_conditions)
        defaults = dict(_DEFAULT_GAP_BASIS_SETTINGS)
        if gap_basis_regularization_settings is not None:
            if (not isinstance(gap_basis_regularization_settings, dict) or
                    set(gap_basis_regularization_settings) - set(defaults)):
                raise ValueError("Invalid gap_basis_regularization_settings")
            defaults.update(gap_basis_regularization_settings)
        for name in ("enabled", "regularize_velocity", "regularize_pressure"):
            if not isinstance(defaults[name], bool):
                raise ValueError(f"Gap basis {name} must be a boolean")
        if defaults["strategy"] != "exponential":
            raise ValueError("Gap basis strategy must be exponential")
        for name, allow_zero in (("onset_distance_factor", True), ("decay_length_factor", False)):
            value = defaults[name]
            if (isinstance(value, bool) or not isinstance(value, (int, float)) or
                    not math.isfinite(value) or value < 0 or (not allow_zero and value == 0)):
                raise ValueError(f"Invalid gap basis {name}")
        if defaults["enabled"] and regularize_gap_transport_velocity:
            raise ValueError("Gap basis and transport-only regularization cannot both be enabled")
        if defaults["enabled"] and fluid_element != "qsvms":
            raise ValueError("Gap basis regularization currently requires QSVMS")
        self.gap_basis_regularization_settings = defaults
        if not isinstance(regularize_gap_transport_velocity, bool):
            raise ValueError("regularize_gap_transport_velocity must be a boolean")
        if (isinstance(max_transport_extrapolation_distance, bool) or
                not isinstance(max_transport_extrapolation_distance, (int, float)) or
                not math.isfinite(max_transport_extrapolation_distance) or
                max_transport_extrapolation_distance <= 0.0):
            raise ValueError("max_transport_extrapolation_distance must be finite and positive")
        self.regularize_gap_transport_velocity = regularize_gap_transport_velocity
        self.max_transport_extrapolation_distance = float(max_transport_extrapolation_distance)
        if mass_source_strategy not in ("instantaneous", "relaxed"):
            raise ValueError("mass_source_strategy must be instantaneous or relaxed")
        self.mass_source_strategy = mass_source_strategy
        self.mass_source_relaxation_time = parse_mass_source_relaxation_time(mass_source_relaxation_time)
        if mass_source_distribution not in ("gap_only", "full_domain"):
            raise ValueError("Invalid mass source distribution")
        if mass_source_distribution == "full_domain" and (fluid_model != "one_phase" or fluid_element != "qsvms"):
            raise ValueError("Full-domain mass source requires one-phase QSVMS")
        self.mass_source_distribution = mass_source_distribution
        if not isinstance(compensate_cleanup_mass_loss, bool):
            raise ValueError("compensate_cleanup_mass_loss must be a boolean")
        if not compensate_cleanup_mass_loss and fluid_model != "one_phase":
            raise ValueError("Cleanup target adjustments require one-phase flow")
        self.compensate_cleanup_mass_loss = compensate_cleanup_mass_loss
        if fluid_element != "qsvms":
            raise ValueError(f"Unknown fluid element: {fluid_element}")
        self.fluid_element = fluid_element
        if fluid_model not in ("one_phase", "two_phase"):
            raise ValueError(f"Unknown fluid model: {fluid_model}")
        self.fluid_model = fluid_model
        self.contour_mode = getattr(transport, "contour_mode", "general")
        if self.contour_mode != "general":
            raise ValueError("contour_mode must be general")
        if air is None and fluid_model != "one_phase":
            raise ValueError("An air patch is required for two-phase flow")
        if fluid_element != "qsvms":
            raise ValueError("General contours currently require QSVMS")
        if fluid_model == "two_phase" and level_set_velocity_strategy not in ("phase_specific", "density_weighted", "water_sided"):
            raise ValueError("General two-phase contours require phase_specific, density_weighted or water_sided transport")
        if fluid_model == "two_phase" and defaults["enabled"]:
            raise ValueError("General two-phase contours do not yet support gap basis regularization")
        if fluid_model == "one_phase" and level_set_velocity_strategy not in ("phase_specific", "water_normal_extension", "water_harmonic_extension"):
            raise ValueError("General one-phase contours require a water velocity extension")
        if level_set_velocity_strategy == "water_harmonic_extension" and harmonic_extension_layers is not None:
            raise ValueError("General-contour harmonic extension requires the full air domain")
        if (harmonic_extension_layers is not None and
                (isinstance(harmonic_extension_layers, bool) or not isinstance(harmonic_extension_layers, int)
                 or harmonic_extension_layers <= 0)):
            raise ValueError("harmonic_extension_layers must be None or a positive integer")
        self.harmonic_extension_layers = harmonic_extension_layers
        if (not isinstance(harmonic_solid_walls, (list, tuple)) or
                any(wall not in ("left", "right", "bottom", "top") for wall in harmonic_solid_walls) or
                len(set(harmonic_solid_walls)) != len(harmonic_solid_walls)):
            raise ValueError("harmonic_solid_walls must contain distinct Cartesian wall names")
        self.harmonic_solid_walls = tuple(harmonic_solid_walls)
        if fluid_model == "one_phase" and level_set_velocity_strategy == "phase_specific":
            level_set_velocity_strategy = ("water_harmonic_extension" if getattr(transport, "fixed_solids", None)
                                           else "water_normal_extension")
        if not math.isfinite(dt) or dt <= 0.0 or not math.isfinite(tolerance) or tolerance <= 0.0:
            raise ValueError("Time step and tolerance must be finite and positive")
        if air is not None and (water.GetRootModelPart() != air.GetRootModelPart() or water == air):
            raise ValueError("Water and air must be independent patches of the same root")
        if history_transfer_strategy not in ("physical_velocity", "phase_specific_extension", *ACCEPTED_P1_HISTORY_STRATEGIES):
            raise ValueError(f"Unknown history transfer strategy: {history_transfer_strategy}")
        if history_transfer_strategy in ACCEPTED_P1_HISTORY_STRATEGIES and (
                fluid_model != "one_phase" or fluid_element != "qsvms" or
                solid_mesh_type != "body_fitted" or harmonic_extension_type != "standard_p1" or
                level_set_velocity_strategy != "water_harmonic_extension"):
            raise ValueError("accepted_p1_harmonic requires one-phase QSVMS, body-fitted meshes and standard P1 harmonic transport")
        if level_set_velocity_strategy not in ("phase_specific", "density_weighted", "water_sided",
                                               "water_normal_extension", "water_harmonic_extension"):
            raise ValueError(f"Unknown level-set velocity strategy: {level_set_velocity_strategy}")
        if not isinstance(mass_source, bool):
            raise ValueError("mass_source must be a boolean")
        if water_boundary_flux is not None and not callable(water_boundary_flux):
            raise ValueError("water_boundary_flux must be callable or None")
        if not isinstance(allow_open_top_mass_source, bool):
            raise ValueError("allow_open_top_mass_source must be a boolean")
        if mass_source and fluid_model == "two_phase" and not getattr(self, "closed_top", True) and not allow_open_top_mass_source:
            raise ValueError("Gap volume feedback currently requires a closed tank")
        if fluid_model == "two_phase" and allow_open_top_mass_source and water_boundary_flux is not None:
            raise ValueError("Open-top fixed-volume feedback does not support water boundary flux")
        self.mass_source = mass_source
        self._water_boundary_flux = water_boundary_flux
        self._pending_water_target = None
        self._mass_source_diagnostics = None
        self._pending_mass_source = None
        self._mass_source_tank_area = None
        self._pressure_gauge_residual = None
        self.history_transfer_strategy = history_transfer_strategy
        self._accepted_p1_history = []
        self._accepted_p1_interpolator = None
        self.level_set_velocity_strategy = level_set_velocity_strategy
        self._level_set_velocity_diagnostics = None
        self._diagnostic_settings = None
        self._stage_timings = {}
        self._physical_overlay_current = False
        self._diagnostic_level = "basic"
        self._transport_diagnostics = None
        self._diagnostic_cumulative = None
        if transport_diagnostics is not False:
            if (not isinstance(transport_diagnostics, dict) or
                    not {"densities", "gravity"} <= set(transport_diagnostics) or
                    set(transport_diagnostics) - {"densities", "gravity", "level"}):
                raise ValueError("transport_diagnostics must be False or a dict with densities, gravity and optional level")
            self._diagnostic_level = transport_diagnostics.get("level", "basic")
            if self._diagnostic_level not in ("basic", "detailed"):
                raise ValueError("Transport diagnostic level must be basic or detailed")
            densities = transport_diagnostics["densities"]
            gravity = transport_diagnostics["gravity"]
            if (not isinstance(densities, (list, tuple)) or len(densities) != 2 or
                    any(not math.isfinite(value) or value <= 0 for value in densities) or
                    not math.isfinite(gravity) or gravity < 0):
                raise ValueError("Diagnostics require positive water/air densities and nonnegative gravity")
            self._diagnostic_settings = (tuple(densities), float(gravity))
            self._diagnostic_cumulative = {
                operation: {phase: {key: 0.0 for key in ("area", "potential_energy")}
                            for phase in ("water", "air")}
                for operation in ("advection", "redistancing", "cleanup")}
        self.model, self.water, self.air = model, water, air
        self._geometry_topology = None
        self._geometry_topology_settings = None
        self.root = water.GetRootModelPart()
        if self.mass_source and self.root.ProcessInfo[KM.OSS_SWITCH] != 0:
            raise ValueError("Gap volume feedback requires OSS_SWITCH=0")
        if self.root.GetBufferSize() < 3:
            raise ValueError("Two-fluid BDF requires a three-step buffer")
        self.transport, self.dt, self.tolerance = transport, dt, tolerance
        self._previous_dt = dt
        transport.component_cleanup_fluid_patch = water
        transport.component_cleanup_minimum_parent_water_fraction = self.minimum_parent_water_fraction
        transport.component_cleanup_fluid_body_fitted = self.solid_mesh_type == "body_fitted"
        self.properties_id = coupling_properties_id
        if not self.root.HasProperties(coupling_properties_id):
            raise ValueError("Coupling properties must exist before initializing the lifecycle")
        if not math.isclose(self.root.ProcessInfo[KM.TIME], transport.part.ProcessInfo[KM.TIME],
                            rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError("Fluid and level-set initial times must agree")
        self._names = ("TwoFluidGapCoupling", "TwoFluidGapGeometry", "TwoFluidGapComputing")
        if any(self.root.HasSubModelPart(name) for name in self._names):
            raise ValueError("Two-fluid lifecycle output model parts already exist")
        if water.HasSubModelPart("TwoFluidActive") or (air is not None and air.HasSubModelPart("TwoFluidActive")):
            raise ValueError("TwoFluidActive views already exist")
        self.histories = (PhaseHistory("water"), PhaseHistory("air"))
        if defaults["enabled"] and defaults["regularize_velocity"]:
            for history in self.histories:
                history.gap_basis_settings = (defaults["onset_distance_factor"], defaults["decay_length_factor"])
        # Node IDs whose numerical velocity is valid at each buffer time.
        # A node is valid at slot 0 only after the current step is committed.
        self._valid_velocity_history = [[set(), set(), set()] for _ in range(2)]
        self._last_time = self.root.ProcessInfo[KM.TIME]
        self._step = 0
        self._failed = True
        self._pending = False
        self.root.ProcessInfo[KM.DELTA_TIME] = dt
        self.root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([1.0 / dt, -1.0 / dt, 0.0])
        if getattr(transport, "remove_small_isolated_water", False) or getattr(transport, "remove_small_enclosed_air", False):
            records, area_change = transport.cleanup_isolated_water()
            for record in records:
                record["stage"] = "initial"
            transport.band_diagnostics = {"removed_disconnected_components": records,
                                          "disconnected_component_area_change": area_change,
                                          "isolated_water_cleanup_seconds": transport._isolated_water_cleanup_seconds,
                                          "isolated_water_removed_count": sum(r.get("phase") == "water" for r in records),
                                          "isolated_water_removed_area": -sum(r["water_area_change"] for r in records if r.get("phase") == "water"),
                                          "water_droplet_area_change": sum(r["water_area_change"] for r in records if r.get("phase") == "water"),
                                          "air_bubble_area_change": sum(r["water_area_change"] for r in records if r.get("phase") == "air"),
                                          "air_bubble_removed_count": sum(r.get("phase") == "air" for r in records)}
        if (getattr(transport, "fixed_solids", None) and
                getattr(transport, "_isolated_water_cleanup_contours", None) is not None):
            contour = transport._isolated_water_cleanup_contours
        else:
            contour = transport.extract_contour() if hasattr(transport, "extract_contour") else extract_general_contour_components(transport.part, tolerance)
        self._build_geometry(contour)
        if self.mass_source:
            nodes = list(self.transport.part.Nodes)
            self._mass_source_tank_area = ((max(n.X for n in nodes) - min(n.X for n in nodes)) *
                                           (max(n.Y for n in nodes) - min(n.Y for n in nodes)))
            if getattr(self.transport, "fixed_solids", None):
                self._mass_source_tank_area = self._general_overlay["tank_area"]
            water_area, water_gap, air_gap = self._mass_source_areas()
            correction_time = self.mass_source_relaxation_time if self.mass_source_strategy == "relaxed" else None
            if self.fluid_model == "one_phase":
                self._mass_source_diagnostics = calculate_one_phase_feedback(
                    water_area, water_area, water_gap, self.dt, correction_time=correction_time,
                    distribution=self.mass_source_distribution)
            else:
                self._mass_source_diagnostics = calculate_feedback(
                    water_area, water_area, water_gap, air_gap, self.dt, self._mass_source_tank_area,
                    correction_time=correction_time)
            self._mass_source_diagnostics.update(mass_source_water_boundary_flux=0.0,
                                                 mass_source_cumulative_water_outflow=0.0,
                                                 mass_source_discrete_power=0.0,
                                                 mass_source_cumulative_work=0.0)
            initial_records = (getattr(transport, "band_diagnostics", None) or {}).get("removed_disconnected_components", [])
            initial_change = sum(r["water_area_change"] for r in initial_records)
            self._mass_source_diagnostics.update(
                initial_target_water_area=water_area,
                initial_physical_water_area=water_area-initial_change,
                current_target_water_area=water_area,
                physical_water_area=water_area,
                cumulative_water_removed=-sum(r["water_area_change"] for r in initial_records if r.get("phase", "water") == "water"),
                cumulative_air_filled=sum(r["water_area_change"] for r in initial_records if r.get("phase") == "air"),
                numerical_water_area_error=0.0,
                total_physical_water_area_change=initial_change)
        self._capture(self._last_time)
        active_phases = (self.computing,) if self.fluid_model == "one_phase" else self.phases
        for valid, phase in zip(self._valid_velocity_history, active_phases):
            valid[0] = {node.Id for node in phase.Nodes}
        self._failed = False

    def _remove_generated(self):
        coupling, geometry, computing = self._names
        self._accepted_p1_transport_cache = None
        # SubModelPart wrappers become invalid when their C++ owners are
        # removed. Clear them first so failure diagnostics cannot dereference
        # stale Python references if the following rebuild raises.
        self.phases = (None, None)
        self.geometry = (None, None)
        self.computing = None
        self._general_overlay = None
        self._general_ownership = None
        self._general_air_overlay = None
        self._general_air_ownership = None
        if self.root.HasSubModelPart(computing):
            self.root.RemoveSubModelPart(computing)
        if self.root.HasSubModelPart(coupling):
            part = self.root.GetSubModelPart(coupling)
            for element in list(part.Elements):
                self.root.RemoveElementFromAllLevels(element.Id)
            for condition in list(part.Conditions):
                self.root.RemoveConditionFromAllLevels(condition.Id)
            self.root.RemoveSubModelPart(coupling)
        if self.root.HasSubModelPart(geometry):
            part = self.root.GetSubModelPart(geometry)
            for item in list(part.Geometries):
                self.root.RemoveGeometryFromAllLevels(item.Id)
            self.root.RemoveSubModelPart(geometry)
        for patch in (self.water, self.air):
            if patch is not None and patch.HasSubModelPart("TwoFluidActive"):
                patch.RemoveSubModelPart("TwoFluidActive")

    def _build_geometry(self, contour):
        self._physical_overlay_current = False
        fixed_solids = getattr(self.transport, "fixed_solids", None)
        if fixed_solids and self.fluid_model != "one_phase":
            raise ValueError("Fixed-solid moving geometry currently requires one_phase")
        self._remove_generated()
        if self.fluid_model == "two_phase":
            self._build_general_two_phase(contour)
            return

        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import (
            build_fixed_solid_geometry, build_general_geometry)
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components

        properties = self.root.GetProperties()[self.properties_id]
        try:
            body_fitted = getattr(self.transport, "level_set_mesh_type", "cartesian") == "body_fitted"
            fluid_body_fitted = self.solid_mesh_type == "body_fitted"
            excluded_solids = fixed_solids if body_fitted and fixed_solids else ()
            topology_settings = (_fixed_solid_key(fixed_solids), body_fitted, fluid_body_fitted)
            if (self._geometry_topology is None or topology_settings != self._geometry_topology_settings or
                    not self._geometry_topology.Matches(self.water, self.transport.part, self.tolerance)):
                self._geometry_topology = CFD.GeneralContourMeshTopology(
                    self.water, self.transport.part, self.tolerance, excluded_solids, fluid_body_fitted,
                    fixed_solids or ())
                self._geometry_topology_settings = topology_settings
            if fixed_solids:
                self.histories[0].fixed_solids = fixed_solids
                physical_overlay = getattr(self.transport, "_cleanup_physical_overlay", None)
                self.transport._cleanup_physical_overlay = None
                (self.computing, self.phases, coupling, self._general_overlay,
                 self._general_ownership) = build_fixed_solid_geometry(
                    self.water, self.transport.part, fixed_solids, contour, properties, self._names[0], self._names[2],
                    self.tolerance, body_fitted, fluid_body_fitted, self.tank_wall_conditions, self.solid_wall_condition,
                    self.allow_partially_filled_parents, self.minimum_parent_water_fraction,
                    adaptive_parent_eligibility=self.adaptive_parent_eligibility,
                    physical_overlay=physical_overlay, topology=self._geometry_topology)
            else:
                (self.computing, self.phases, coupling, self._general_overlay,
                 self._general_ownership) = build_general_geometry(
                    self.water, self.transport.part, properties, self._names[0], self._names[2],
                    self.tolerance, self.air, contour=contour,
                    allow_partially_filled_parents=self.allow_partially_filled_parents,
                    minimum_parent_water_fraction=self.minimum_parent_water_fraction,
                    adaptive_parent_eligibility=self.adaptive_parent_eligibility, topology=self._geometry_topology)
            self.geometry = (None, None)
            chains = contour_components(contour)
            if not fixed_solids and self.air is not None and len(chains) == 1 and chains[0] is contour:
                self._accepted_contour = tuple(tuple(point) for point in contour)
            else:
                self._accepted_contour = tuple(tuple(tuple(point) for point in chain) for chain in chains)
            self._configure_gap_advective_flux(coupling)
            if self._surface_tension is not None:
                self.computing.AddConditions(self._surface_tension.assemble(
                    self.water, coupling.CreateSubModelPart("CapillaryInterface"),
                    self._general_ownership["physical_interface"], self.surface_tension_coefficient,
                    self.gap_basis_regularization_settings))
            self._configure_gap_basis(coupling)
            if fixed_solids:
                self._physical_overlay_revision = getattr(self.transport, "_distance_revision", 0)
                self._physical_overlay_current = True
        except Exception:
            self._remove_generated()
            raise

    def _configure_gap_advective_flux(self, coupling):
        if not self.gap_advective_flux:
            return
        for condition in coupling.GetSubModelPart("GapInterfaces").Conditions:
            condition.SetValue(CFD.GAP_ADVECTIVE_FLUX, True)
        if not self._step:
            return

        from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import water_physical_segments
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import add_free_surface_advective_flux
        from KratosMultiphysics.FluidDynamicsApplication.standard_p1_harmonic_extension import P1HistoryInterpolator

        ownership = self._general_ownership
        if "physical_interface" not in ownership:
            ownership["physical_interface"] = water_physical_segments(self._accepted_contour, ownership, self.tolerance)
        if self._accepted_p1_interpolator is None:
            self._accepted_p1_interpolator = P1HistoryInterpolator(self.transport.part)
        self.computing.AddConditions(add_free_surface_advective_flux(
            self.water, coupling.GetSubModelPart("PhysicalInterfaces"),
            ownership["physical_interface"], self._accepted_p1_interpolator))

    def _build_general_two_phase(self, contour):
        from KratosMultiphysics.FluidDynamicsApplication.two_phase_gap_geometry import build_general_geometry
        try:
            (self.computing, self.phases, self._general_overlay, self._general_ownership,
             self._general_air_overlay, self._general_air_ownership) = build_general_geometry(
                self.water, self.air, self.transport.part, contour, self.root.GetProperties()[self.properties_id],
                self._names[0], self._names[2], self.tolerance, closed_top=getattr(self, "closed_top", True))
            self.geometry = (None, None)
            from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components
            chains = contour_components(contour)
            if len(chains) == 1 and chains[0] is contour:
                self._accepted_contour = tuple(tuple(point) for point in contour)
            else:
                self._accepted_contour = tuple(tuple(tuple(point) for point in chain) for chain in chains)
        except Exception:
            self._remove_generated()
            raise

    def _configure_gap_basis(self, coupling):
        settings = getattr(self, "gap_basis_regularization_settings", _DEFAULT_GAP_BASIS_SETTINGS)
        if not settings["enabled"]:
            return
        values = KM.Vector([settings["onset_distance_factor"], settings["decay_length_factor"],
                            float(settings["regularize_velocity"]), float(settings["regularize_pressure"])])
        for entity in (*coupling.Elements, *coupling.Conditions):
            entity.SetValue(CFD.GAP_BASIS_REGULARIZATION_SETTINGS, values)

    def _capture(self, time):
        self._accepted_p1_transport_cache = None
        self.histories[0].capture_water_overlay(self.water, self._general_overlay, self._general_ownership, time)
        if self.fluid_model == "two_phase":
            self.histories[1].capture_water_overlay(self.air, self._general_air_overlay, self._general_air_ownership, time)

    def _water_destination_regions(self, phase_index=0):
        """Index complete phase cells by each of their node IDs."""
        result = {}
        for element in self.phases[phase_index].Elements:
            nodes = list(element.GetGeometry())
            polygon = tuple((node.X, node.Y) for node in nodes)
            for node in nodes:
                result.setdefault(node.Id, []).append(polygon)
        if self.fluid_model == "one_phase" and self.allow_partially_filled_parents:
            for i, (_, polygon) in enumerate(self._general_ownership["pieces"]):
                parent = self.water.GetElement(self._general_ownership["parents"][i])
                for node in parent.GetGeometry():
                    result.setdefault(node.Id, []).append(tuple(tuple(p) for p in polygon))
        return result

    def _general_history_transfer_options(self, phase_index=0):
        patch = (self.water, self.air)[phase_index]
        return {"destination_regions": self._water_destination_regions(phase_index),
                "parent_element_ids": {tuple(node.Id for node in element.GetGeometry()): element.Id
                                       for element in patch.Elements}}

    @property
    def history_transfer_diagnostics(self):
        """Weighted general-contour transfers from the last accepted step."""
        return copy.deepcopy(getattr(self, "_history_transfer_diagnostics", []))

    def _mass_source_areas(self):
        overlay = self._general_overlay
        gap = sum(overlay["water_areas"][cell_id] for cell_id in overlay["pieces"]
                  if cell_id not in self._general_ownership["bulk_cells"])
        air_gap = 0.0
        if self.fluid_model == "two_phase":
            air = self._general_air_overlay
            air_gap = sum(air["water_areas"][cell_id] for cell_id in air["pieces"]
                          if cell_id not in self._general_air_ownership["bulk_cells"])
        return overlay["water_area"], gap, air_gap

    def measure_geometry(self, densities, gravity):
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_transport_diagnostics import _measure
        raw_overlay = (self._general_overlay.get("physical_overlay")
                       if (getattr(self, "_physical_overlay_current", False) and
                           getattr(self, "_physical_overlay_revision", None) ==
                           getattr(self.transport, "_distance_revision", 0)) else None)
        if raw_overlay is None:
            result = self._measure_transport_geometry(self.transport.part, densities, gravity)
        else:
            result = {name: _measure((list(polygon) for pieces in raw_overlay[i].values() for polygon in pieces),
                                     densities[i], gravity)
                      for i, name in enumerate(("water", "air"))}
        polygons = (list(polygon) for pieces in self._general_overlay["pieces"].values() for polygon in pieces)
        result["water"] = _measure(polygons, densities[0], gravity)
        if self.fluid_model == "two_phase":
            polygons = (list(polygon) for pieces in self._general_air_overlay["pieces"].values() for polygon in pieces)
            result["air"] = _measure(polygons, densities[1], gravity)
        return result

    def _measure_transport_geometry(self, part, densities, gravity):
        solids = getattr(self.transport, "fixed_solids", None)
        if not solids:
            return measure_level_set(part, densities, gravity)
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_transport_diagnostics import _measure
        overlay = CFD.BuildFixedSolidPhaseOverlay(
            self.water, part, solids, self.tolerance,
            getattr(self.transport, "level_set_mesh_type", "cartesian") == "body_fitted",
            self.solid_mesh_type == "body_fitted")
        return {name: _measure((list(polygon) for pieces in overlay[i].values() for polygon in pieces),
                               densities[i], gravity)
                for i, name in enumerate(("water", "air"))}

    def _prepare_mass_source(self, cleanup_records=()):
        water_area, water_gap, air_gap = self._mass_source_areas()
        if getattr(self, "_pending_water_target", None) is None:
            target = self._mass_source_diagnostics["mass_source_reference_water_area"]
            flux = 0.0
            cumulative = self._mass_source_diagnostics.get("mass_source_cumulative_water_outflow", 0.0)
        else:
            target, cumulative, flux = self._pending_water_target
        previous = self._mass_source_diagnostics
        removed = -sum(r["water_area_change"] for r in cleanup_records if r.get("phase", "water") == "water")
        filled = sum(r["water_area_change"] for r in cleanup_records if r.get("phase") == "air")
        if not getattr(self, "compensate_cleanup_mass_loss", True):
            target += sum(r["water_area_change"] for r in cleanup_records)
            if target < 0.0 or target > self._mass_source_tank_area:
                raise ValueError("Cleanup gives a water target outside the tank area")
        correction_time = (self.mass_source_relaxation_time
                           if getattr(self, "mass_source_strategy", "instantaneous") == "relaxed" else None)
        if getattr(self, "fluid_model", "two_phase") == "one_phase":
            pending = calculate_one_phase_feedback(target, water_area, water_gap, self.dt,
                                                   correction_time=correction_time,
                                                   distribution=getattr(self, "mass_source_distribution", "gap_only"))
        else:
            pending = calculate_feedback(target,
                                         water_area, water_gap, air_gap, self.dt, self._mass_source_tank_area,
                                         correction_time=correction_time)
        pending.update(mass_source_water_boundary_flux=flux, mass_source_cumulative_water_outflow=cumulative)
        initial_target = previous.get("initial_target_water_area", previous["mass_source_reference_water_area"])
        initial_area = previous.get("initial_physical_water_area", initial_target)
        pending.update(initial_target_water_area=initial_target, current_target_water_area=target,
                       initial_physical_water_area=initial_area, physical_water_area=water_area,
                       cumulative_water_removed=previous.get("cumulative_water_removed", 0.0)+removed,
                       cumulative_air_filled=previous.get("cumulative_air_filled", 0.0)+filled,
                       numerical_water_area_error=water_area-target,
                       total_physical_water_area_change=water_area-initial_area)
        phase_properties = [{element.Properties.Id for element in phase.Elements} if phase is not None else set()
                            for phase in self.phases]
        if getattr(self, "fluid_model", "two_phase") == "one_phase":
            gap_elements = self.root.GetSubModelPart(self._names[0]).GetSubModelPart("GapVolumes").Elements
            # Parent cells can move between bulk, cut and inactive states.
            # Clear stale values before assigning only active physical elements.
            for element in getattr(self, "water", self.phases[0]).Elements:
                if hasattr(element, "Has") and element.Has(CFD.CONTINUITY_SOURCE):
                    element.SetValue(CFD.CONTINUITY_SOURCE, 0.0)
            if getattr(self, "mass_source_distribution", "gap_only") == "full_domain":
                for element in self.phases[0].Elements:
                    element.SetValue(CFD.CONTINUITY_SOURCE, pending["mass_source_water_rate"])
            for element in gap_elements:
                if element.Properties.Id not in phase_properties[0]:
                    raise ValueError("One-phase gap element must use water properties")
                element.SetValue(CFD.CONTINUITY_SOURCE, pending["mass_source_water_rate"])
            self._pending_mass_source = pending
            return
        if not all(phase_properties) or phase_properties[0] & phase_properties[1]:
            raise ValueError("Gap volume feedback requires distinct phase property IDs")
        rates = (pending["mass_source_water_rate"], pending["mass_source_air_rate"])
        gap_elements = self.root.GetSubModelPart(self._names[0]).GetSubModelPart("GapVolumes").Elements
        for element in gap_elements:
            matches = [i for i, ids in enumerate(phase_properties) if element.Properties.Id in ids]
            if len(matches) != 1:
                raise ValueError("Gap element properties do not identify exactly one phase")
            element.SetValue(CFD.CONTINUITY_SOURCE, rates[matches[0]])
        self._pending_mass_source = pending

    def _source_power(self):
        """Discrete source RHS tested with velocity and pressure on both phases."""
        power = 0.0
        elements = (self.computing.Elements if
                    getattr(self, "mass_source_distribution", "gap_only") == "full_domain" else
                    self.root.GetSubModelPart(self._names[0]).GetSubModelPart("GapVolumes").Elements)
        for element in elements:
            source = element.GetValue(CFD.CONTINUITY_SOURCE)
            lhs, with_source, without_source = KM.Matrix(), KM.Vector(), KM.Vector()
            element.CalculateLocalSystem(lhs, with_source, self.computing.ProcessInfo)
            try:
                element.SetValue(CFD.CONTINUITY_SOURCE, 0.0)
                element.CalculateLocalSystem(lhs, without_source, self.computing.ProcessInfo)
            finally:
                element.SetValue(CFD.CONTINUITY_SOURCE, source)
            source_rhs = [with_source[i] - without_source[i] for i in range(len(with_source))]
            for i, node in enumerate(element.GetGeometry()):
                velocity = node.GetSolutionStepValue(KM.VELOCITY)
                pressure = node.GetSolutionStepValue(KM.PRESSURE)
                power += sum(velocity[d] * source_rhs[3 * i + d] for d in range(2))
                power += pressure * source_rhs[3 * i + 2]
        return power

    @property
    def pressure_gauge_residual(self):
        """Signed assembled RHS at the fixed-pressure DOF of the last accepted solve."""
        return self._pressure_gauge_residual

    @property
    def mass_source_diagnostics(self):
        """Feedback and signed pressure-row RHS at the last accepted state."""
        return copy.deepcopy(self._mass_source_diagnostics)

    @property
    def transport_diagnostics(self):
        """Return an independent copy of the latest prepared step, or None."""
        return copy.deepcopy(self._transport_diagnostics)

    @property
    def level_set_velocity_diagnostics(self):
        """Return the most recently sampled interface-velocity diagnostics."""
        return copy.deepcopy(self._level_set_velocity_diagnostics)

    def _record_stage_timing(self, name, seconds, count=1):
        if not hasattr(self, "_stage_timings"):
            self._stage_timings = {}
        entry = self._stage_timings.setdefault(name, {"seconds": 0.0, "calls": 0})
        entry["seconds"] += seconds
        entry["calls"] += count

    @property
    def stage_timings(self):
        """Cumulative wall-clock timings; nested stage times overlap."""
        return copy.deepcopy(self._stage_timings)

    def _interface_velocity_extension(self, sampler):
        started = wall_time.perf_counter()
        try:
            return self._build_interface_velocity_extension(sampler)
        finally:
            self._record_stage_timing("harmonic_extension", wall_time.perf_counter() - started)

    def _build_interface_velocity_extension(self, sampler):
        if (self.level_set_velocity_strategy == "water_harmonic_extension" and
                self.harmonic_extension_type == "standard_p1"):
            if self._standard_p1_harmonic is None:
                from KratosMultiphysics.FluidDynamicsApplication.standard_p1_harmonic_extension import StandardP1HarmonicExtension
                self._standard_p1_harmonic = StandardP1HarmonicExtension(
                    self.transport.part, self.transport.fixed_solids, self.harmonic_solid_walls,
                    self.solid_wall_condition, self.tolerance)
            basis = self.gap_basis_regularization_settings
            basis_key = (basis["enabled"], basis["regularize_velocity"],
                         basis["onset_distance_factor"], basis["decay_length_factor"],
                         self.regularize_gap_transport_velocity, self.max_transport_extrapolation_distance)
            return self._standard_p1_harmonic.solve(
                sampler, geometry_key=self._general_ownership, basis_key=basis_key)
        contour = getattr(self, "_accepted_contour", None)
        if contour is None:
            contour = self.transport.extract_contour()
        if self.level_set_velocity_strategy == "water_harmonic_extension":
            from KratosMultiphysics.FluidDynamicsApplication.water_harmonic_extension import WaterHarmonicVelocityExtension
            solid_options = {}
            if getattr(self.transport, "fixed_solids", None):
                solid_options = {"fixed_solids": self.transport.fixed_solids,
                                 "level_set_mesh_type": self.transport.level_set_mesh_type,
                                 "solid_mesh_type": self.solid_mesh_type,
                                 "solid_wall_condition": self.solid_wall_condition}
            return WaterHarmonicVelocityExtension(self.transport.part, contour, sampler, self.water, self.tolerance,
                                                  solid_walls=self.harmonic_solid_walls,
                                                  harmonic_extension_layers=self.harmonic_extension_layers,
                                                  **solid_options)
        if self.level_set_velocity_strategy == "water_normal_extension":
            if getattr(self.transport, "fixed_solids", None):
                raise ValueError("Fixed-solid transport requires water_harmonic_extension or a prescribed velocity sampler")
            options = {"water_only": self.fluid_model == "one_phase"}
            density_patches = (self.water, self.air if self.air is not None else self.water)
            return WaterNormalVelocityExtension(contour, sampler, phase_densities(density_patches),
                                                self.transport.part, **options)
        nodes = list(next(iter(self.transport.part.Elements)).GetGeometry())
        lengths = [math.hypot(a.X - b.X, a.Y - b.Y) for a, b in zip(nodes, nodes[1:] + nodes[:1])]
        width = 3.0 * min(length for length in lengths if length > 0.0)
        return InterfaceVelocityExtension(contour, sampler, self.level_set_velocity_strategy,
                                          phase_densities((self.water, self.air)), width)

    def make_level_set_velocity_sampler(self):
        """Return the transport sampler for the current accepted phase fields."""
        reuse_p1 = (
            self.level_set_velocity_strategy == "water_harmonic_extension"
            and self.harmonic_extension_type == "standard_p1"
            and getattr(self, "_interface_time_coupling", None) == "convection_predictor"
            and not self._failed and not self._pending
            and not self.regularize_gap_transport_velocity
        )
        if reuse_p1:
            history = self.histories[0]
            snapshot = history.slots[0]
            ownership = self._general_ownership
            settings = (getattr(self.transport, "_distance_revision", 0), self.tolerance,
                        self.harmonic_solid_walls, self.solid_wall_condition,
                        history.gap_basis_settings, tuple(self.gap_basis_regularization_settings.items()))
            cache = self._accepted_p1_transport_cache
            if cache is not None:
                cached_snapshot, cached_ownership, cached_settings, extension, diagnostics = cache
                if cached_snapshot is snapshot and cached_ownership is ownership and cached_settings == settings:
                    self._level_set_velocity_diagnostics = diagnostics
                    return extension

        sampler = self._current_velocity_sampler()
        if self.level_set_velocity_strategy == "phase_specific":
            self._level_set_velocity_diagnostics = {"strategy": "phase_specific", "samples": None}
            return sampler
        extension = self._interface_velocity_extension(sampler)
        self._level_set_velocity_diagnostics = extension.diagnostics(self.transport.part, self.tolerance)
        if reuse_p1:
            # Adaptive CFL selection and the predictor start from this same state.
            self._accepted_p1_transport_cache = (
                snapshot, ownership, settings, extension, self._level_set_velocity_diagnostics)
        if getattr(self, "regularize_gap_transport_velocity", False) and self.level_set_velocity_strategy != "water_harmonic_extension":
            self._transport_regularization_samplers[-1][0].ResetTransportStatistics()
        return extension

    def cache_accepted_p1_extension(self, extension):
        """Retain the extension of the current accepted physical velocity."""
        if self.history_transfer_strategy not in ACCEPTED_P1_HISTORY_STRATEGIES:
            return
        if self._failed or self._pending or not callable(getattr(extension, "nodal_values", None)):
            raise RuntimeError("Accepted P1 history requires a ready accepted standard P1 extension")
        values = extension.nodal_values()
        self._accepted_p1_history = [entry for entry in self._accepted_p1_history
                                     if not math.isclose(entry[0], self._last_time, rel_tol=1e-12, abs_tol=1e-12)]
        self._accepted_p1_history.append((self._last_time, values))
        self._accepted_p1_history = self._accepted_p1_history[-2:]

    def _sample_accepted_p1_history(self, slot, time, node):
        matches = [values for recorded_time, values in self._accepted_p1_history
                   if math.isclose(recorded_time, time, rel_tol=1e-12, abs_tol=1e-12)]
        if len(matches) != 1:
            raise RuntimeError(f"Missing accepted P1 history for slot {slot} at time {time}")
        if self._accepted_p1_interpolator is None:
            from KratosMultiphysics.FluidDynamicsApplication.standard_p1_harmonic_extension import P1HistoryInterpolator
            self._accepted_p1_interpolator = P1HistoryInterpolator(self.transport.part)
        return self._accepted_p1_interpolator.sample(matches[0], node.X, node.Y)

    def measure_level_set_velocity(self):
        """Measure the current phase-specific or extended velocity at the interface."""
        sampler = self._current_velocity_sampler()
        extension = self._interface_velocity_extension(sampler)
        self._level_set_velocity_diagnostics = extension.diagnostics(self.transport.part, self.tolerance)
        return self.level_set_velocity_diagnostics

    def _current_velocity_sampler(self):
        if getattr(self, "fluid_model", "two_phase") == "two_phase":
            if not getattr(self, "regularize_gap_transport_velocity", False):
                return make_current_phase_velocity_sampler(*self.histories, self.tolerance)
            sample = make_current_phase_velocity_sampler(
                *self.histories, self.tolerance, self.regularize_gap_transport_velocity,
                self.max_transport_extrapolation_distance)
            self._register_transport_sampler(sample.water_cpp_sampler)
            return sample
        snapshot = self.histories[0].slots[0]
        sampler = CFD.TwoFluidPhaseVelocitySampler(snapshot[1], "water", self.tolerance)
        if self.histories[0].gap_basis_settings is not None:
            sampler.SetGapBasisRegularization(True, *self.histories[0].gap_basis_settings)
        if getattr(self, "regularize_gap_transport_velocity", False):
            sampler.SetTransportRegularization(True, self.max_transport_extrapolation_distance)
        self._register_transport_sampler(sampler)
        statistics = {"cpp_point_calls": 0}
        def sample(x, y, phase):
            statistics["cpp_point_calls"] += 1
            return sampler.Sample(x, y)
        sample.cpp_sampler = sampler
        sample.sampling_statistics = statistics
        return sample

    def _register_transport_sampler(self, sampler):
        if not getattr(self, "regularize_gap_transport_velocity", False):
            return
        contour = getattr(self, "_accepted_contour", None)
        if contour is None:
            contour = self.transport.extract_contour()
        contacts = {}
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components
        chains = contour_components(contour)
        endpoints = [point for chain in chains if chain[0] != chain[-1] for point in (chain[0], chain[-1])]
        nodes = list(self.transport.part.Nodes)
        xmin, xmax = min(node.X for node in nodes), max(node.X for node in nodes)
        side_points = [(side, point) for side, x in (("left", xmin), ("right", xmax))
                       for point in endpoints if abs(point[0]-x) <= self.tolerance]
        for index, (side, point) in enumerate(side_points):
            original, regularized, distance = sampler.CompareTransportSample(*point)
            key = side if sum(name == side for name, _ in side_points) == 1 else f"{side}_{index}"
            contacts[key] = {"original_y": original[1], "regularized_y": regularized[1],
                              "distance_over_h": distance, "point": tuple(point)}
        if not hasattr(self, "_transport_regularization_samplers"):
            self._transport_regularization_samplers = []
        self._transport_regularization_samplers.append((sampler, contacts))

    def transport_regularization_diagnostics(self):
        """Return per-sampler parent evaluation statistics and wall traces."""
        records = []
        parent_ids = {tuple(node.Id for node in element.GetGeometry()): element.Id
                      for element in self.water.Elements}
        for sampler, contacts in getattr(self, "_transport_regularization_samplers", ()):
            count, ratio, correction, point, parent_nodes = sampler.GetTransportStatistics()
            records.append({"regularized_evaluations": count, "max_distance_over_h": ratio,
                            "max_velocity_correction": correction, "point": tuple(point),
                            "parent_nodes": tuple(parent_nodes),
                            "parent_id": parent_ids.get(tuple(parent_nodes)), "contacts": contacts})
        return records

    def export_lifecycle_state(self):
        """Export Python-owned history metadata at an accepted time.

        This is not a checkpoint of the Kratos model or of driver processes.
        Those must be checkpointed independently by the caller.
        """
        if self._failed or self._pending:
            raise RuntimeError("Lifecycle state is only available at an accepted time")
        transport = getattr(self, "transport", None)
        return copy.deepcopy({
            "time": self._last_time,
            "step": self._step,
            "dt": self.dt,
            "previous_dt": self._previous_dt,
            "bdf_coefficients": list(self.root.ProcessInfo[KM.BDF_COEFFICIENTS]),
            "fluid_model": getattr(self, "fluid_model", "two_phase"),
            "interface_time_coupling": getattr(self, "_interface_time_coupling", None),
            "convection_predictor_transport": getattr(self, "_convection_predictor_transport", None),
            "convection_predictor_weak_no_slip": self.convection_predictor_weak_no_slip,
            "gap_advective_flux": self.gap_advective_flux,
            "surface_tension_coefficient": self.surface_tension_coefficient,
            "adaptive_parent_eligibility": self.adaptive_parent_eligibility,
            "fluid_element": getattr(self, "fluid_element", "qsvms"),
            "harmonic_solid_walls": getattr(self, "harmonic_solid_walls", ("left", "right", "bottom")),
            "harmonic_extension_layers": getattr(self, "harmonic_extension_layers", None),
            "history_transfer_strategy": self.history_transfer_strategy,
            "level_set_velocity_strategy": self.level_set_velocity_strategy,
            "gap_basis_regularization_settings": copy.deepcopy(getattr(self, "gap_basis_regularization_settings", _DEFAULT_GAP_BASIS_SETTINGS)),
            "regularize_gap_transport_velocity": getattr(self, "regularize_gap_transport_velocity", False),
            "max_transport_extrapolation_distance": getattr(self, "max_transport_extrapolation_distance", 1.0),
            "level_set_mesh_type": getattr(transport, "level_set_mesh_type", "cartesian"),
            "solid_mesh_type": self.solid_mesh_type,
            "solid_wall_condition": self.solid_wall_condition,
            "tank_wall_conditions": self.tank_wall_conditions,
            "fixed_solids": getattr(transport, "fixed_solids", None),
            "bfecc": getattr(transport, "bfecc", True),
            "remove_small_isolated_water": getattr(transport, "remove_small_isolated_water", False),
            "remove_small_enclosed_air": getattr(transport, "remove_small_enclosed_air", False),
            "remove_small_wall_attached_water": getattr(transport, "remove_small_wall_attached_water", False),
            "cleanup_area_factor": getattr(transport, "cleanup_area_factor", math.pi),
            "cleanup_minimum_parent_water_fraction": self.minimum_parent_water_fraction,
            "contour_mode": getattr(self, "contour_mode", "general"),
            "redistancing_strategy": getattr(transport, "redistancing_strategy", "always"),
            "redistancing_gradient_tolerance": getattr(transport, "redistancing_gradient_tolerance", 0.1),
            "redistancing_neighborhood_elements": getattr(transport, "redistancing_neighborhood_elements", 3),
            "histories": [history.slots for history in self.histories],
            "accepted_p1_history": self._accepted_p1_history,
            "general_geometry_histories": [history.general_geometry_slots for history in self.histories],
            "history_transfer_diagnostics": self.history_transfer_diagnostics,
            "valid_velocity_history": self._valid_velocity_history,
            "diagnostic_cumulative": self._diagnostic_cumulative,
            "transport_diagnostics": self._transport_diagnostics,
            "pressure_gauge_residual": getattr(self, "_pressure_gauge_residual", None),
            "mass_source_enabled": getattr(self, "mass_source", False),
            "mass_source_strategy": getattr(self, "mass_source_strategy", "instantaneous"),
            "mass_source_distribution": getattr(self, "mass_source_distribution", "gap_only"),
            "compensate_cleanup_mass_loss": getattr(self, "compensate_cleanup_mass_loss", True),
            "mass_source_relaxation_time": getattr(self, "mass_source_relaxation_time", 0.05),
            "mass_source_has_water_boundary_flux": getattr(self, "_water_boundary_flux", None) is not None,
            "mass_source_diagnostics": getattr(self, "_mass_source_diagnostics", None),
            "mass_source_tank_area": getattr(self, "_mass_source_tank_area", None),
        })

    def restore_lifecycle_state(self, state):
        """Restore metadata after independently restoring the model and processes."""
        if self._failed or self._pending or self._step != 0:
            raise RuntimeError("Restore requires a newly initialized lifecycle")
        state = copy.deepcopy(state)
        transport = getattr(self, "transport", None)
        self._physical_overlay_current = False
        if transport is not None:
            transport._cleanup_physical_overlay = None
        if (state.get("fluid_model", "two_phase") != getattr(self, "fluid_model", "two_phase") or
                state.get("convection_predictor_weak_no_slip", False) != self.convection_predictor_weak_no_slip or
                state.get("gap_advective_flux", False) != self.gap_advective_flux or
                state.get("surface_tension_coefficient", 0.0) != self.surface_tension_coefficient or
                state.get("adaptive_parent_eligibility", False) != self.adaptive_parent_eligibility or
                state.get("fluid_element", "qsvms") != getattr(self, "fluid_element", "qsvms") or
                state.get("harmonic_extension_layers") != getattr(self, "harmonic_extension_layers", None) or
                tuple(state.get("harmonic_solid_walls", ("left", "right", "bottom"))) !=
                getattr(self, "harmonic_solid_walls", ("left", "right", "bottom")) or
                state["dt"] != self.dt or state["history_transfer_strategy"] != self.history_transfer_strategy or
                state.get("level_set_velocity_strategy", "phase_specific") != self.level_set_velocity_strategy or
                state.get("gap_basis_regularization_settings", _DEFAULT_GAP_BASIS_SETTINGS) !=
                getattr(self, "gap_basis_regularization_settings", _DEFAULT_GAP_BASIS_SETTINGS) or
                state.get("regularize_gap_transport_velocity", False) != getattr(self, "regularize_gap_transport_velocity", False) or
                state.get("max_transport_extrapolation_distance", 1.0) != getattr(self, "max_transport_extrapolation_distance", 1.0) or
                state.get("level_set_computational_domain", "full") != "full" or
                state.get("level_set_mesh_type", "cartesian") != getattr(transport, "level_set_mesh_type", "cartesian") or
                state.get("solid_mesh_type", "immersed") != self.solid_mesh_type or
                state.get("solid_wall_condition", "no_slip") != self.solid_wall_condition or
                (self.solid_mesh_type == "body_fitted" and
                 tuple(state.get("tank_wall_conditions", ("slip", "slip", "slip", "open"))) != self.tank_wall_conditions) or
                _fixed_solid_key(state.get("fixed_solids")) != _fixed_solid_key(getattr(transport, "fixed_solids", None)) or
                state.get("bfecc", True) != getattr(transport, "bfecc", True) or
                state.get("remove_small_isolated_water", False) != getattr(transport, "remove_small_isolated_water", False) or
                state.get("remove_small_enclosed_air", False) != getattr(transport, "remove_small_enclosed_air", False) or
                state.get("remove_small_wall_attached_water", False) != getattr(transport, "remove_small_wall_attached_water", False) or
                state.get("cleanup_area_factor", math.pi) != getattr(transport, "cleanup_area_factor", math.pi) or
                (getattr(transport, "remove_small_wall_attached_water", False) and
                 state.get("cleanup_minimum_parent_water_fraction") != self.minimum_parent_water_fraction) or
                state.get("contour_mode") != self.contour_mode or
                (state.get("redistancing_strategy") or {0: "never", 1: "always"}.get(state.get("redistance_frequency", 1), "unsupported")) !=
                (getattr(transport, "redistancing_strategy", "always") or "always") or
                state.get("redistancing_gradient_tolerance", 0.1) != getattr(transport, "redistancing_gradient_tolerance", 0.1) or
                state.get("redistancing_neighborhood_elements", 3) != getattr(transport, "redistancing_neighborhood_elements", 3) or
                state.get("mass_source_enabled", False) != getattr(self, "mass_source", False) or
                state.get("mass_source_strategy", "instantaneous") != getattr(self, "mass_source_strategy", "instantaneous") or
                state.get("mass_source_distribution", "gap_only") != getattr(self, "mass_source_distribution", "gap_only") or
                state.get("compensate_cleanup_mass_loss", True) != getattr(self, "compensate_cleanup_mass_loss", True) or
                state.get("mass_source_relaxation_time", 0.05) != getattr(self, "mass_source_relaxation_time", 0.05) or
                state.get("mass_source_has_water_boundary_flux", False) !=
                (getattr(self, "_water_boundary_flux", None) is not None) or
                not math.isclose(state["time"], self._last_time, rel_tol=1e-12, abs_tol=1e-12) or
                len(state["histories"]) != 2 or len(state["valid_velocity_history"]) != 2 or
                not isinstance(state["step"], int) or state["step"] < 0):
            raise ValueError("Lifecycle checkpoint does not match the restored model")
        p1_history = state.get("accepted_p1_history", [])
        if self.history_transfer_strategy in ACCEPTED_P1_HISTORY_STRATEGIES:
            node_ids = {node.Id for node in self.transport.part.Nodes}
            if (not isinstance(p1_history, (list, tuple)) or len(p1_history) > 2 or
                    (state["step"] > 0 and not p1_history)):
                raise ValueError("Checkpoint is missing accepted P1 history")
            previous_time = -math.inf
            normalized = []
            for entry in p1_history:
                try:
                    recorded_time, values = entry
                    values = {int(key): tuple(value) for key, value in values.items()}
                    valid = (math.isfinite(recorded_time) and previous_time < recorded_time <= state["time"] and
                             set(values) == node_ids and all(len(value) == 2 and
                             all(math.isfinite(component) for component in value) for value in values.values()))
                except (TypeError, ValueError, AttributeError):
                    valid = False
                if not valid:
                    raise ValueError("Invalid accepted P1 history in checkpoint")
                normalized.append((recorded_time, values))
                previous_time = recorded_time
            if state["step"] > 0 and not any(
                    math.isclose(recorded_time, state["time"] - state.get("previous_dt", self.dt), rel_tol=1e-12, abs_tol=1e-12)
                    for recorded_time, _ in normalized):
                raise ValueError("Checkpoint is missing the previous accepted P1 history")
            self._accepted_p1_history = normalized
        for history, slots, valid in zip(self.histories, state["histories"], state["valid_velocity_history"]):
            if len(slots) != 3 or len(valid) != 3 or slots[0] != history.slots[0]:
                raise ValueError("Restored phase geometry or current velocity differs from checkpoint")
        if (state["diagnostic_cumulative"] is None) != (self._diagnostic_cumulative is None):
            raise ValueError("Transport diagnostic settings differ from checkpoint")
        self._step = state["step"]
        self._previous_dt = state.get("previous_dt", self.dt)
        self._interface_time_coupling = state.get("interface_time_coupling")
        self._convection_predictor_transport = state.get("convection_predictor_transport")
        if self._interface_time_coupling == "convection_predictor" and self._convection_predictor_transport is None:
            self._convection_predictor_transport = "midpoint"
        self.root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector(
            state.get("bdf_coefficients", bdf_coefficients(self.dt, None if self._step <= 1 else self._previous_dt)))
        self._valid_velocity_history = state["valid_velocity_history"]
        self._diagnostic_cumulative = state["diagnostic_cumulative"]
        if self._diagnostic_cumulative is not None:
            self._diagnostic_cumulative.setdefault("cleanup", {
                phase: {key: 0.0 for key in ("area", "potential_energy")}
                for phase in ("water", "air")})
        self._transport_diagnostics = state["transport_diagnostics"]
        self._pressure_gauge_residual = state.get("pressure_gauge_residual")
        self._mass_source_diagnostics = state.get("mass_source_diagnostics")
        self._mass_source_tank_area = state.get("mass_source_tank_area")
        self._history_transfer_diagnostics = state.get("history_transfer_diagnostics", [])
        self._pending_history_transfer_diagnostics = None
        self._pending_mass_source = None
        self._pending_water_target = None
        self._accepted_p1_transport_cache = None
        for history, slots in zip(self.histories, state["histories"]):
            history.slots = slots
            history._indices = {}
            history._nodal_indices = {}
        geometry_histories = state.get("general_geometry_histories", [[None, None, None] for _ in self.histories])
        if len(geometry_histories) != len(self.histories) or any(len(slots) != 3 for slots in geometry_histories):
            raise ValueError("Invalid general-contour geometry history in checkpoint")
        for history, slots in zip(self.histories, geometry_histories):
            history.general_geometry_slots = slots
        if self.gap_advective_flux and self._step:
            coupling = self.root.GetSubModelPart(self._names[0])
            self._configure_gap_advective_flux(coupling)
            self._configure_gap_basis(coupling)

    def prepare_fixed_geometry_predictor(self, time):
        """Prepare an isolated one-phase predictor on its current geometry."""
        if self.history_transfer_strategy in ACCEPTED_P1_HISTORY_STRATEGIES:
            raise ValueError("accepted_p1_harmonic requires convection_predictor coupling")
        if self.fluid_model != "one_phase" or self._failed or self._pending:
            raise RuntimeError("A ready one-phase lifecycle is required for the fixed-geometry predictor")
        if not math.isfinite(time) or not math.isclose(time - self._last_time, self.dt, rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError("Two-fluid moving gap requires successive fixed time steps")
        self._failed = True
        if self.mass_source:
            flux = 0.0 if self._water_boundary_flux is None else float(self._water_boundary_flux(self))
            target, cumulative = advance_water_target(
                self._mass_source_diagnostics["mass_source_reference_water_area"],
                self._mass_source_diagnostics.get("mass_source_cumulative_water_outflow", 0.0),
                flux, self.dt, self._mass_source_tank_area)
            self._pending_water_target = (target, cumulative, flux)
        self.root.CloneTimeStep(time)
        for valid in self._valid_velocity_history:
            valid[2], valid[1], valid[0] = valid[1], valid[0], set()
        self._step += 1
        for history in self.histories:
            history.advance()
        self.root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector(
            bdf_coefficients(self.dt, None if self._step == 1 else self._previous_dt))
        required = (1,) if self._step == 1 else (1, 2)
        counts = {}
        transfer_options = self._general_history_transfer_options()
        transfer_options["historical_times"] = {1: self._last_time, 2: self._last_time-self._previous_dt}
        for slot in required:
            counts[str(slot)] = {"water": transfer_phase_histories(
                self.histories[0], list(self.computing.Nodes), time, self.dt, (slot,),
                self._valid_velocity_history[0], homogeneous_fixed_velocity=self.solid_mesh_type == "body_fitted",
                **transfer_options)}
        self._pending_history_transfer_diagnostics = [record for entry in counts.values()
                                                       for record in entry["water"]["weighted_transfers"]]
        for node in self.computing.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, node.GetSolutionStepValue(KM.VELOCITY, 1))
        if self.mass_source:
            self._prepare_mass_source()
        self._pending, self._failed = True, False
        return self.computing, counts

    def prepare_solution_step(self, time, *, convection_velocity_sampler=None):
        """Advance the level set and rebuild. Clear any old strategy first."""
        if (self.history_transfer_strategy in ACCEPTED_P1_HISTORY_STRATEGIES and
                getattr(self, "_interface_time_coupling", None) != "convection_predictor"):
            raise ValueError("accepted_p1_harmonic requires convection_predictor coupling")
        if self._failed:
            raise RuntimeError("A previous operation failed; restore a checkpoint before retrying")
        if self._pending:
            raise RuntimeError("Solve and finalize the pending step first")
        if not math.isfinite(time) or not math.isclose(time - self._last_time, self.dt, rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError("Two-fluid moving gap requires successive fixed time steps")
        self._failed = True
        if self.mass_source:
            flux = 0.0 if self._water_boundary_flux is None else float(self._water_boundary_flux(self))
            target, cumulative = advance_water_target(
                self._mass_source_diagnostics["mass_source_reference_water_area"],
                self._mass_source_diagnostics.get("mass_source_cumulative_water_outflow", 0.0),
                flux, self.dt, self._mass_source_tank_area)
            self._pending_water_target = (target, cumulative, flux)
        sampler = (self.make_level_set_velocity_sampler()
                   if convection_velocity_sampler is None else convection_velocity_sampler)
        stages = {}
        transport_started = wall_time.perf_counter()
        self._physical_overlay_current = False
        if self._diagnostic_settings is None or self._diagnostic_level == "basic":
            contour = self.transport.advance(time, sampler)
        else:
            def record_stage(name, part):
                stages[name] = self._measure_transport_geometry(part, *self._diagnostic_settings)
            contour = self.transport.advance(time, sampler, stage_callback=record_stage)
        self._record_stage_timing("level_set_transport", wall_time.perf_counter() - transport_started)
        band = self.transport.band_diagnostics or {}
        self._record_stage_timing("cleanup", band.get("isolated_water_cleanup_seconds", 0.0),
                                  band.get("isolated_water_cleanup_calls", 0))
        self.root.CloneTimeStep(time)
        for valid in self._valid_velocity_history:
            valid[2], valid[1], valid[0] = valid[1], valid[0], set()
        self._step += 1
        for history in self.histories:
            history.advance()
        self.root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector(
            bdf_coefficients(self.dt, None if self._step == 1 else self._previous_dt))
        geometry_started = wall_time.perf_counter()
        self._build_geometry(contour)
        self._record_stage_timing("geometry_reconstruction", wall_time.perf_counter() - geometry_started)
        if self.mass_source:
            self._prepare_mass_source((self.transport.band_diagnostics or {}).get("removed_disconnected_components", []))
        if self._diagnostic_settings is not None and self._diagnostic_level == "detailed":
            gap_measure = self.measure_geometry(*self._diagnostic_settings)
            level_measure = (copy.deepcopy(gap_measure) if self._general_overlay.get("physical_overlay") is not None
                             else self._measure_transport_geometry(self.transport.part, *self._diagnostic_settings))
            stages["after_rebuild"] = {"level_set": level_measure, "gap_sbm": gap_measure}
        required = (1,) if self._step == 1 else (1, 2)
        history_started = wall_time.perf_counter()
        if self.fluid_model == "one_phase":
            counts = {}
            accepted_p1 = self.history_transfer_strategy in ACCEPTED_P1_HISTORY_STRATEGIES
            project_history = self.history_transfer_strategy == "projected_accepted_p1_harmonic"
            transfer_options = ({"accepted_p1_sampler": self._sample_accepted_p1_history}
                                if accepted_p1 else self._general_history_transfer_options())
            transfer_options["historical_times"] = {1: self._last_time, 2: self._last_time-self._previous_dt}
            nodes = list(self.computing.Nodes)
            history = self.histories[0]
            if project_history:
                own = self._general_ownership
                parents = [own["parents"][i] for i in range(len(own["pieces"]))]
                wall = self.root.GetSubModelPart(self._names[0]).GetSubModelPart("SolidBoundary")
                weak_wall_nodes = {node.Id for condition in wall.Conditions for node in condition.GetGeometry()}
            for slot in required:
                # Slot 2 may contain a correction onto the intermediate
                # space. Start it again from the corresponding accepted state.
                valid = ((), (), ()) if project_history and slot == 2 else self._valid_velocity_history[0]
                water_counts = transfer_phase_histories(
                    history, nodes, time, self.dt, (slot,), valid,
                    homogeneous_fixed_velocity=self.solid_mesh_type == "body_fitted", **transfer_options)
                if project_history:
                    old_gap_cells = [cell for cell, _, _ in history.general_geometry_slots[slot]["pieces"]]
                    projected, area, converged = CFD.ProjectGapVelocityHistory(
                        self.water, self.computing, own["pieces"], parents, own["bulk_cells"],
                        history.slots[slot][1], old_gap_cells, weak_wall_nodes, slot,
                        history.gap_basis_settings, self.tolerance)
                    water_counts["parent_history_projection"] = {
                        "nodes": projected, "switched_area": area, "converged": converged}
                    if not converged:
                        KM.Logger.PrintWarning("GapVelocityHistoryProjection",
                                               f"Retained fallback history at time {time}, slot {slot}")
                counts[str(slot)] = {"water": water_counts}
            self._pending_history_transfer_diagnostics = [record for entry in counts.values()
                                                           for record in entry["water"]["weighted_transfers"]]
        elif self.history_transfer_strategy == "physical_velocity":
            general_options = [self._general_history_transfer_options(i) for i in range(2)]
            counts = transfer_physical_velocity_histories(
                self.histories, [list(phase.Nodes) for phase in self.phases], time, self.dt, required, self.tolerance,
                general_transfer_options=general_options,
                historical_times={1: self._last_time, 2: self._last_time-self._previous_dt})
            self._pending_history_transfer_diagnostics = counts["weighted_transfers"]
        else:
            counts = {}
            for slot in required:
                counts[str(slot)] = {}
                for phase_index, (name, history, phase, valid) in enumerate(zip(
                        ("water", "air"), self.histories, self.phases, self._valid_velocity_history)):
                    options = self._general_history_transfer_options(phase_index)
                    options["historical_times"] = {1: self._last_time, 2: self._last_time-self._previous_dt}
                    counts[str(slot)][name] = transfer_phase_histories(
                        history, list(phase.Nodes), time, self.dt, (slot,), valid, **options)
            self._pending_history_transfer_diagnostics = [record for entry in counts.values()
                for phase_counts in entry.values() for record in phase_counts["weighted_transfers"]]
        self._record_stage_timing("history_transfer", wall_time.perf_counter() - history_started)
        if self.fluid_model == "one_phase":
            # History transfer also covers nodes used exclusively by gap elements.
            KM.VariableUtils().CopyModelPartNodalVar(
                KM.VELOCITY, KM.VELOCITY, self.computing, self.computing, 1, 0)
        else:
            for phase in self.phases:
                for node in phase.Nodes:
                    node.SetSolutionStepValue(KM.VELOCITY, node.GetSolutionStepValue(KM.VELOCITY, 1))
        if self._diagnostic_settings is not None and self._diagnostic_level == "detailed":
            increments = {}
            for operation, intervals in (
                    ("advection", (("before_advection", "after_advection"),)),
                    ("redistancing", (("after_advection_cleanup", "after_redistancing"),)),
                    ("cleanup", (("after_advection", "after_advection_cleanup"),
                                 ("after_redistancing", "after_redistancing_cleanup")))):
                increments[operation] = {}
                for phase in ("water", "air"):
                    increments[operation][phase] = {}
                    for key in ("area", "potential_energy"):
                        delta = sum(stages[after][phase][key] - stages[before][phase][key]
                                    for before, after in intervals)
                        if operation == "cleanup":
                            delta += (stages["after_rebuild"]["level_set"][phase][key] -
                                      stages["after_redistancing_cleanup"][phase][key])
                        increments[operation][phase][key] = delta
                        self._diagnostic_cumulative[operation][phase][key] += delta
            difference = {
                phase: {key: stages["after_rebuild"]["gap_sbm"][phase][key] -
                             stages["after_rebuild"]["level_set"][phase][key]
                        for key in ("area", "potential_energy")}
                for phase in ("water", "air")}
            self._transport_diagnostics = {
                "time": time, "stages": stages, "incremental": increments,
                "cumulative": copy.deepcopy(self._diagnostic_cumulative),
                "gap_sbm_minus_level_set": difference,
            }
            self._transport_diagnostics["disconnected_component_area_change"] = (
                self.transport.band_diagnostics.get("disconnected_component_area_change", 0.0))
            self._transport_diagnostics["water_droplet_area_change"] = self.transport.band_diagnostics.get("water_droplet_area_change", 0.0)
            self._transport_diagnostics["air_bubble_area_change"] = self.transport.band_diagnostics.get("air_bubble_area_change", 0.0)
            # Feedback is a continuity source, not a direct level-set edit.
            self._transport_diagnostics["mass_correction_source"] = copy.deepcopy(
                self._pending_mass_source if self.mass_source else None)
        elif self._diagnostic_settings is not None:
            self._transport_diagnostics = {
                "time": time, "level": "basic",
                "water_area": self._general_overlay["water_area"],
                "disconnected_component_area_change": self.transport.band_diagnostics.get("disconnected_component_area_change", 0.0),
                "water_droplet_area_change": self.transport.band_diagnostics.get("water_droplet_area_change", 0.0),
                "air_bubble_area_change": self.transport.band_diagnostics.get("air_bubble_area_change", 0.0),
                "mass_correction_source": copy.deepcopy(self._pending_mass_source if self.mass_source else None),
            }
        self._pending, self._failed = True, False
        return self.computing, counts

    def solve_solution_step(self, linear_solver, settings, before_solve=None):
        """Solve and commit only after convergence and a free-residual check."""
        if self._failed or not self._pending:
            raise RuntimeError("Prepare a valid solution step before solving")
        relaxed = settings["relaxed_convergence"] if settings.Has("relaxed_convergence") else None
        relaxed_enabled = relaxed is not None and relaxed["enabled"].GetBool()
        if relaxed_enabled:
            relaxed_residual = relaxed["maximum_free_dof_residual"].GetDouble()
            relaxed_ratio = relaxed["maximum_displacement_ratio"].GetDouble()
            if not all(math.isfinite(value) and value > 0.0 for value in (relaxed_residual, relaxed_ratio)):
                raise ValueError("Relaxed convergence limits must be positive and finite")
        self._failed = True
        if before_solve is not None:
            before_solve(self.computing, self.root.ProcessInfo[KM.TIME])
        if self.fluid_model == "one_phase" and any(node.IsFixed(KM.PRESSURE) for node in self.computing.Nodes):
            raise ValueError("One-phase free-surface flow requires no fixed pressure DOF")
        convergence_data = {}
        self._last_convergence_diagnostics = None
        self.root.ProcessInfo[KM.NL_ITERATION_NUMBER] = 0
        strategy = create_qsvms_picard_strategy(self.computing, linear_solver, settings,
                                                 convergence_data=convergence_data)
        solve_started = wall_time.perf_counter()
        try:
            strategy.Initialize()
            strategy.Check()
            strategy.InitializeSolutionStep()
            strategy.Predict()
            converged = strategy.SolveSolutionStep()
            self._last_convergence_diagnostics = qsvms_picard_convergence_diagnostics(
                self.computing, settings, convergence_data)
            self._last_convergence_diagnostics["relaxed_acceptance"] = False
            if not converged:
                ratio = self._last_convergence_diagnostics["displacement_ratio"]
                if (not relaxed_enabled or
                        self._last_convergence_diagnostics["nonlinear_iterations"] != settings["maximum_iterations"].GetInt() or
                        ratio is None or not math.isfinite(ratio) or ratio > relaxed_ratio):
                    raise RuntimeError("Two-fluid QSVMS nonlinear strategy did not converge: "
                                       f"{self._last_convergence_diagnostics}")
            # PostCriteria assembles after the solution update. Require a check
            # on the final iterate, including when convergence is relaxed.
            diagnostics = self._last_convergence_diagnostics
            checked_iterations = diagnostics["updated_iteration_history"]
            if not checked_iterations or checked_iterations[-1]["iteration"] != diagnostics["nonlinear_iterations"]:
                raise RuntimeError("Missing QSVMS free residual for the final nonlinear iterate")
            free_residual = diagnostics["picard_free_residual"]
            residual_limit = settings["maximum_free_dof_residual"].GetDouble() if converged else relaxed_residual
            if free_residual is None or not math.isfinite(free_residual) or free_residual > residual_limit:
                raise RuntimeError(f"Two-fluid QSVMS free residual is {free_residual}")
            if not converged:
                self._last_convergence_diagnostics["relaxed_acceptance"] = True
                KM.Logger.PrintWarning("TwoFluidMovingGapLifecycle", f"Accepted step at time {self.root.ProcessInfo[KM.TIME]} "
                                       f"with relaxed convergence: residual={free_residual}, displacement_ratio={ratio}")
            gauge_count = sum(node.IsFixed(KM.PRESSURE) for node in self.computing.Nodes)
            if gauge_count > 1 or (self.fluid_model == "two_phase" and self.mass_source and
                                   getattr(self, "closed_top", True) and gauge_count != 1):
                raise RuntimeError("Closed-tank gap volume feedback requires exactly one pressure gauge")
            gauge_residual = None
            if gauge_count or self.mass_source:
                criterion = convergence_data["residual_criterion"]
                pressure_residual_sum, fixed_pressure_residual = criterion.GetPressureResiduals()
                if gauge_count:
                    gauge_residual = fixed_pressure_residual
            if self.mass_source:
                self._pending_mass_source["mass_source_pressure_gauge_residual"] = gauge_residual
                power = self._source_power()
                previous = self._mass_source_diagnostics
                self._pending_mass_source["mass_source_discrete_power"] = power
                self._pending_mass_source["mass_source_cumulative_work"] = accumulate_source_work(previous, power, self.dt)
                # Sum the assembled pressure rows as a separate discrete check.
                # Physical boundary flux minus source can also contain interface,
                # connector and stabilization contributions.
                self._pending_mass_source["mass_source_pressure_residual_sum"] = pressure_residual_sum
            strategy.FinalizeSolutionStep()
            self._capture(self.root.ProcessInfo[KM.TIME])
            active_phases = (self.computing,) if self.fluid_model == "one_phase" else self.phases
            for valid, phase in zip(self._valid_velocity_history, active_phases):
                active = {node.Id for node in phase.Nodes}
                valid[0] = active
                # Every current active node now has a transferred or preserved
                # slot 1; on BDF2 steps it also has a valid slot 2. Keep these
                # reconstructions when they shift to the next time step.
                for slot in ((1,) if self._step == 1 else (1, 2)):
                    valid[slot].update(active)
        except Exception as error:
            if self._last_convergence_diagnostics is None:
                self._last_convergence_diagnostics = qsvms_picard_convergence_diagnostics(
                    self.computing, settings, convergence_data)
            if "Non-finite QSVMS solution update" in str(error):
                self._last_convergence_diagnostics["failure_stage"] = "solution_update"
            elif "Non-finite QSVMS residual after solution update" in str(error):
                self._last_convergence_diagnostics["failure_stage"] = "post_update_assembly"
            raise
        finally:
            if self._last_convergence_diagnostics is None:
                self._last_convergence_diagnostics = qsvms_picard_convergence_diagnostics(
                    self.computing, settings, convergence_data)
            self._record_stage_timing("qsvms", wall_time.perf_counter() - solve_started)
            builder = convergence_data.get("diagnostic_builder")
            if builder is not None:
                assembly_seconds, assembly_calls, solve_seconds, solve_calls = builder.GetTimings()
                self._record_stage_timing("qsvms_assembly", assembly_seconds, int(assembly_calls))
                self._record_stage_timing("qsvms_linear_solve", solve_seconds, int(solve_calls))
            strategy.Clear()
        self._last_time = self.root.ProcessInfo[KM.TIME]
        self._previous_dt = self.dt
        self._history_transfer_diagnostics = self._pending_history_transfer_diagnostics or []
        self._pending_history_transfer_diagnostics = None
        self._pressure_gauge_residual = gauge_residual
        if self.mass_source:
            self._mass_source_diagnostics = self._pending_mass_source
            self._pending_mass_source = None
            self._pending_water_target = None
        self._pending, self._failed = False, False
        return free_residual

    @property
    def convergence_diagnostics(self):
        """Most recent accepted or failed QSVMS nonlinear convergence measures."""
        return copy.deepcopy(getattr(self, "_last_convergence_diagnostics", None))


class TwoFluidMovingGapLifecycle(_MovingGapLifecycleBase):
    """Two-phase lifecycle; legacy one-phase arguments remain supported."""
