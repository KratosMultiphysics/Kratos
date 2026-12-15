# BSD License, Kratos default license: kratos/license.txt
"""Level-set convection and redistancing for the fluid gap workflow."""
import math
import time as wall_time

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
    remove_small_isolated_water, contour_components)
from KratosMultiphysics.FluidDynamicsApplication import level_set_transport_2d


class TwoFluidLevelSetTransport:
    """Advect one level set on a fixed triangle mesh using Kratos processes.

    The caller supplies a numerical phase-velocity sampler; it must evaluate a
    phase's bulk or gap extension at the requested physical point. This class
    does not construct the fluid domain or prescribe a fallback for missing
    phase data. A failed step requires the caller to restore a checkpoint.

    Set detailed_diagnostics=False to skip the per-stage water-area
    measurements and gradient diagnostics that are not needed for a
    conditional redistancing decision. Cleanup and CFL information remains
    available in band_diagnostics.
    """

    def __init__(self, model, name, lower, upper, divisions, linear_solver, *, tolerance=1e-10,
                 redistancing_strategy="always", redistancing_gradient_tolerance=0.1,
                 redistancing_neighborhood_elements=3, contour_mode="general", bfecc=True,
                 fixed_solids=None, level_set_mesh_type="cartesian",
                 solid_boundary_velocity="no_slip", body_fitted_topology=None,
                 remove_small_isolated_water=False, remove_small_wall_attached_water=False,
                 remove_small_enclosed_air=False, cleanup_area_factor=math.pi,
                 detailed_diagnostics=True):
        if not isinstance(bfecc, bool):
            raise ValueError("bfecc must be a boolean")
        if not isinstance(remove_small_isolated_water, bool):
            raise ValueError("remove_small_isolated_water must be a boolean")
        if not isinstance(remove_small_wall_attached_water, bool):
            raise ValueError("remove_small_wall_attached_water must be a boolean")
        if not isinstance(remove_small_enclosed_air, bool):
            raise ValueError("remove_small_enclosed_air must be a boolean")
        if not isinstance(detailed_diagnostics, bool):
            raise ValueError("detailed_diagnostics must be a boolean")
        if (isinstance(cleanup_area_factor, bool) or not isinstance(cleanup_area_factor, (int, float)) or
                not math.isfinite(cleanup_area_factor) or cleanup_area_factor < 0.0):
            raise ValueError("cleanup_area_factor must be finite and nonnegative")
        self.cleanup_area_factor = float(cleanup_area_factor)
        if remove_small_wall_attached_water and not remove_small_isolated_water:
            raise ValueError("Wall-attached cleanup requires remove_small_isolated_water=True")
        if level_set_mesh_type not in ("cartesian", "body_fitted"):
            raise ValueError("level_set_mesh_type must be cartesian or body_fitted")
        if solid_boundary_velocity not in ("no_slip", "slip"):
            raise ValueError("solid_boundary_velocity must be no_slip or slip")
        if fixed_solids and level_set_mesh_type != "body_fitted":
            raise ValueError("Fixed solids require a body-fitted level-set mesh")
        if level_set_mesh_type == "body_fitted" and not fixed_solids:
            raise ValueError("Body-fitted level-set mesh requires fixed solids")
        if contour_mode != "general":
            raise ValueError("contour_mode must be general")
        if redistancing_strategy not in ("always", "conditional", "never"):
            raise ValueError("Invalid redistancing_strategy")
        if isinstance(redistancing_gradient_tolerance, bool) or not isinstance(redistancing_gradient_tolerance, (int, float)) or not math.isfinite(redistancing_gradient_tolerance) or redistancing_gradient_tolerance < 0:
            raise ValueError("redistancing_gradient_tolerance must be finite and nonnegative")
        if isinstance(redistancing_neighborhood_elements, bool) or not isinstance(redistancing_neighborhood_elements, int) or redistancing_neighborhood_elements <= 0:
            raise ValueError("redistancing_neighborhood_elements must be a positive integer")
        self.model = model
        self.level_set_mesh_type = level_set_mesh_type
        self.solid_boundary_velocity = solid_boundary_velocity
        if body_fitted_topology is not None and level_set_mesh_type != "body_fitted":
            raise ValueError("A fitted topology requires a body-fitted level-set mesh")
        self.part = level_set_transport_2d.create_mesh(
            model, name, lower, upper, divisions, level_set_mesh_type, fixed_solids, tolerance, body_fitted_topology)
        self._solid_boundary_node_ids, self._solid_boundary_normal_axes = (
            level_set_transport_2d.solid_boundary_constraints(
                self.part, level_set_mesh_type, solid_boundary_velocity, fixed_solids, tolerance))
        self.linear_solver = linear_solver
        self.tolerance = tolerance
        self.contour_mode = contour_mode
        self.remove_small_isolated_water = remove_small_isolated_water
        self.remove_small_enclosed_air = remove_small_enclosed_air
        self.remove_small_wall_attached_water = remove_small_wall_attached_water
        self.fixed_solids = fixed_solids or []
        self.bfecc = bfecc
        self.redistancing_strategy = redistancing_strategy
        self.redistancing_gradient_tolerance = float(redistancing_gradient_tolerance)
        self.redistancing_neighborhood_elements = redistancing_neighborhood_elements
        self.detailed_diagnostics = detailed_diagnostics
        self.band_diagnostics = None
        self._isolated_water_cleanup_seconds = 0.0
        self._isolated_water_cleanup_contours = None
        self._cleanup_physical_overlay = None
        self._distance_revision = 0
        self._convection = None
        self._redistance = None
        self._failed = False
        self._initialized = False

    def initialize(self, distance, initial_time=0.0):
        if self._initialized:
            raise RuntimeError("Level-set transport is already initialized")
        if not callable(distance) or not math.isfinite(initial_time):
            raise ValueError("Provide a distance function and finite initial time")
        self._cleanup_physical_overlay = None
        self._distance_revision += 1
        for node in self.part.Nodes:
            value = float(distance(node.X, node.Y))
            if not math.isfinite(value):
                raise ValueError("Initial level-set values must be finite")
            for step in range(3):
                node.SetSolutionStepValue(KM.DISTANCE, step, value)
        # The lifecycle supplies the fluid patch and performs initial cleanup
        # before constructing fluid geometry.
        contour = self.extract_contour()
        self.part.ProcessInfo[KM.TIME] = initial_time
        self.part.ProcessInfo[KM.DELTA_TIME] = 1.0
        self._convection = KM.LevelSetConvectionProcess2D(
            self.part, self.linear_solver, self._convection_settings())
        redistance_settings = KM.Parameters('''{
            "model_part_name": "",
            "auxiliary_model_part_name": "",
            "max_iterations": 2,
            "calculate_exact_distances_to_plane": true,
            "echo_level": 0
        }''')
        redistance_settings["model_part_name"].SetString(self.part.FullName())
        redistance_settings["auxiliary_model_part_name"].SetString(self.part.Name + "_Redistance")
        self._redistance = KM.VariationalDistanceCalculationProcess2D(
            self.model, self.linear_solver, redistance_settings)
        self._initialized = True
        return contour

    def _convection_settings(self):
        settings = KM.Parameters('''{
            "convection_model_part_name": "",
            "levelset_gradient_variable_name": "DISTANCE_GRADIENT",
            "max_CFL": 1.0,
            "eulerian_error_compensation": true,
            "element_type": "levelset_convection_supg"
        }''')
        settings["convection_model_part_name"].SetString(self.part.Name + "_Convection")
        settings["eulerian_error_compensation"].SetBool(self.bfecc)
        return settings

    def extract_contour(self):
        return level_set_transport_2d.extract_contour(self.part, getattr(self, "fixed_solids", None), self.tolerance)

    def extract_contour_chains(self):
        """Return interface components as a collection, including for one chain."""
        return tuple(tuple(tuple(point) for point in chain) for chain in contour_components(self.extract_contour()))

    def cleanup_isolated_water(self, *, reuse_contours=False):
        """Remove eligible water droplets and report their physical area change."""
        if getattr(self, "cleanup_area_factor", math.pi) == 0.0:
            self._cleanup_physical_overlay = None
            self._isolated_water_cleanup_contours = None
            return [], 0.0
        if not (self.remove_small_isolated_water or getattr(self, "remove_small_enclosed_air", False)):
            return [], 0.0
        self._isolated_water_cleanup_calls = getattr(self, "_isolated_water_cleanup_calls", 0) + 1
        self._distance_revision = getattr(self, "_distance_revision", 0) + 1
        started = wall_time.perf_counter()
        try:
            contours = []
            physical_overlay = []
            self._cleanup_physical_overlay = None
            result = remove_small_isolated_water(self.part, getattr(self, "component_cleanup_fluid_patch", None),
                                                 self.tolerance, self.fixed_solids, contours,
                                                 self._isolated_water_cleanup_contours if reuse_contours else None,
                                                 remove_wall_attached=getattr(self, "remove_small_wall_attached_water", False),
                                                 minimum_parent_water_fraction=getattr(self, "component_cleanup_minimum_parent_water_fraction", 0.7),
                                                 body_fitted=getattr(self, "level_set_mesh_type", "cartesian") == "body_fitted",
                                                 fluid_body_fitted=getattr(self, "component_cleanup_fluid_body_fitted", False),
                                                 remove_water=self.remove_small_isolated_water,
                                                 remove_enclosed_air=getattr(self, "remove_small_enclosed_air", False),
                                                 physical_overlay_out=physical_overlay if self.fixed_solids else None,
                                                 cleanup_area_factor=getattr(self, "cleanup_area_factor", math.pi))
            self._isolated_water_cleanup_contours = contours
            self._cleanup_physical_overlay = physical_overlay[0] if physical_overlay else None
            return result
        finally:
            self._isolated_water_cleanup_seconds += wall_time.perf_counter() - started

    def close(self):
        """Release auxiliary processes while their Model still exists."""
        self._redistance = None
        self._convection = None
        self._initialized = False

    def _cleanup_components_at_stage(self, stage):
        if not (self.remove_small_isolated_water or self.remove_small_enclosed_air):
            return [], 0.0
        if stage == "redistancing":
            records, area_change = self.cleanup_isolated_water(reuse_contours=bool(self.fixed_solids))
        else:
            records, area_change = self.cleanup_isolated_water()
        for record in records:
            record["stage"] = stage
        return records, area_change

    def sample_transport_velocity(self, sample_phase_velocity):
        """Sample physical P1 transport velocity with the configured wall constraints."""
        # Complete sampling before changing any nodal values, even when the
        # C++ batch path is available. Other velocity extensions remain callable.
        if hasattr(sample_phase_velocity, "sample_nodes") and not getattr(self, "fixed_solids", None):
            values = sample_phase_velocity.sample_nodes(self.part, self.tolerance)
            samples = {node.Id: value for node, value in zip(self.part.Nodes, values)}
        else:
            samples = {}
            for node in self.part.Nodes:
                if (getattr(self, "level_set_mesh_type", "cartesian") == "body_fitted" and self.solid_boundary_velocity == "no_slip" and
                        node.Id in self._solid_boundary_node_ids):
                    samples[node.Id] = [0.0, 0.0, 0.0]
                    continue
                if (getattr(self, "fixed_solids", None) and
                        CFD.FixedSolidContainsInteriorPoint(self.fixed_solids, (node.X, node.Y))):
                    samples[node.Id] = [0.0, 0.0, 0.0]
                    continue
                distance = node.GetSolutionStepValue(KM.DISTANCE)
                phases = (0, 1) if abs(distance) <= self.tolerance else ((0,) if distance < 0.0 else (1,))
                velocities = [sample_phase_velocity(node.X, node.Y, phase) for phase in phases]
                if any(len(velocity) < 2 or not all(math.isfinite(v) for v in velocity[:2]) for velocity in velocities):
                    raise ValueError(f"Invalid phase velocity at node {node.Id}")
                values = [sum(v[d] for v in velocities) / len(velocities) for d in range(2)] + [0.0]
                for axis in getattr(self, "_solid_boundary_normal_axes", {}).get(node.Id, ()):
                    values[axis] = 0.0
                samples[node.Id] = values
        return samples

    def advance(self, time, sample_phase_velocity, *, redistance=None, stage_callback=None):
        """Advance the level set using the configured redistancing strategy.

        With detailed_diagnostics disabled, area-change and optional gradient
        diagnostics are omitted from band_diagnostics. Conditional
        redistancing still measures the gradient for its decision.
        """
        if not self._initialized or self._failed:
            raise RuntimeError("Initialize transport or restore a failed step first")
        previous_time = self.part.ProcessInfo[KM.TIME]
        if not math.isfinite(time) or time <= previous_time or not callable(sample_phase_velocity):
            raise ValueError("Provide an increasing finite time and a velocity sampler")
        strategy = getattr(self, "redistancing_strategy", "always")
        do_redistance = (strategy == "always") if redistance is None else redistance
        if redistance is None and strategy == "conditional":
            do_redistance = None
        started = wall_time.perf_counter()
        samples = self.sample_transport_velocity(sample_phase_velocity)
        sampling_seconds = wall_time.perf_counter() - started
        if getattr(self, "_cfl_estimator", None) is not None:
            self._actual_transport_cfl = (time-previous_time)*self._cfl_estimator.rate(samples)
        self._failed = True
        self._isolated_water_cleanup_seconds = 0.0
        self._isolated_water_cleanup_calls = 0
        self._isolated_water_cleanup_contours = None
        self._cleanup_physical_overlay = None
        before_area = self._water_area() if self.detailed_diagnostics else None
        if stage_callback is not None:
            stage_callback("before_advection", self.part)
        for node in self.part.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, samples[node.Id])
        self.part.CloneTimeStep(time)
        self._distance_revision += 1
        observer = getattr(self, "_advection_observer", None)
        if observer is not None:
            observer("before", self.part)
        t0 = wall_time.perf_counter()
        self._convection.Execute()
        convection_seconds = wall_time.perf_counter() - t0
        if observer is not None:
            observer("after", self.part)
        advected_area = self._water_area() if self.detailed_diagnostics else None
        if stage_callback is not None:
            stage_callback("after_advection", self.part)
        component_records, component_area_change = self._cleanup_components_at_stage("advection")
        if stage_callback is not None:
            stage_callback("after_advection_cleanup", self.part)
        stats = (self._gradient_diagnostics(self.part, [])
                 if self.detailed_diagnostics or do_redistance is None else {})
        if do_redistance is None:
            do_redistance = stats["gradient_max_deviation"] > self.redistancing_gradient_tolerance
        t0 = wall_time.perf_counter()
        if do_redistance:
            self._cleanup_physical_overlay = None
            self._distance_revision += 1
            if getattr(self, "fixed_solids", None):
                self._redistance_fixed_solid()
            else:
                self._redistance.Execute()
        redistance_seconds = wall_time.perf_counter() - t0 if do_redistance else 0.0
        if self.detailed_diagnostics:
            repaired_advected_area = advected_area + component_area_change
            final_area = self._water_area() if do_redistance else repaired_advected_area
        if stage_callback is not None:
            stage_callback("after_redistancing", self.part)
        if do_redistance:
            records, area_change = self._cleanup_components_at_stage("redistancing")
            component_records.extend(records)
            component_area_change += area_change
        if stage_callback is not None:
            stage_callback("after_redistancing_cleanup", self.part)
        cached_contours = getattr(self, "_isolated_water_cleanup_contours", None)
        contour = (cached_contours if getattr(self, "fixed_solids", None) and
                   cached_contours is not None else self.extract_contour())
        self.band_diagnostics = {"velocity_sampling_seconds": sampling_seconds,
                                 "convection_seconds": convection_seconds,
                                 "redistance_seconds": redistance_seconds,
                                 "total_seconds": wall_time.perf_counter() - started,
                                 "active_nodes": self.part.NumberOfNodes(),
                                 "active_elements": self.part.NumberOfElements(),
                                 "active_dofs": self.part.NumberOfNodes(),
                                 "full_dofs": self.part.NumberOfNodes(),
                                 "redistance_applied": bool(do_redistance),
                                 "disconnected_component_area_change": component_area_change,
                                 "removed_disconnected_components": component_records,
                                 "isolated_water_cleanup_seconds": self._isolated_water_cleanup_seconds,
                                 "isolated_water_cleanup_calls": self._isolated_water_cleanup_calls,
                                 "isolated_water_removed_count": sum(r.get("phase", "water") == "water" for r in component_records) if getattr(self, "remove_small_isolated_water", False) else 0,
                                 "isolated_water_removed_area": -sum(r.get("water_area_change", 0.0) for r in component_records if r.get("phase", "water") == "water"),
                                 "water_droplet_area_change": sum(r.get("water_area_change", 0.0) for r in component_records if r.get("phase", "water") == "water"),
                                 "air_bubble_area_change": sum(r["water_area_change"] for r in component_records if r.get("phase") == "air"),
                                 "air_bubble_removed_count": sum(r.get("phase") == "air" for r in component_records)}
        if self.detailed_diagnostics:
            self.band_diagnostics["convection_water_area_change"] = advected_area - before_area
            self.band_diagnostics["redistancing_water_area_change"] = (
                final_area - repaired_advected_area if do_redistance else 0.0)
        self.band_diagnostics.update(stats)
        if getattr(self, "_cfl_estimator", None) is not None:
            self.band_diagnostics["maximum_transport_cfl"] = self._actual_transport_cfl
        self._failed = False
        return contour

    def _water_area(self):
        return level_set_transport_2d.water_area(self.part, getattr(self, "fixed_solids", None))

    def _redistance_fixed_solid(self):
        """Reconstruct unsigned distance from the physical P1 contour only.

        Keeping all nodes of currently cut triangles fixed preserves their P1
        zero contours, including their exact intersection with the solid. The
        sign at every other node is retained; solid values remain auxiliary.
        """
        self._cleanup_physical_overlay = None
        self._distance_revision = getattr(self, "_distance_revision", 0) + 1
        cached = getattr(self, "_isolated_water_cleanup_contours", None)
        before = (cached if (getattr(self, "remove_small_isolated_water", False) or getattr(self, "remove_small_enclosed_air", False)) and cached is not None
                  else self.extract_contour_chains())
        after = level_set_transport_2d.redistance_fixed_solid(self.part, before, self.extract_contour_chains)
        if getattr(self, "remove_small_isolated_water", False) or getattr(self, "remove_small_enclosed_air", False):
            self._isolated_water_cleanup_contours = after

    def _gradient_diagnostics(self, part, boundary_nodes):
        return level_set_transport_2d.gradient_diagnostics(
            part, getattr(self, "fixed_solids", None),
            getattr(self, "redistancing_neighborhood_elements", 3), boundary_nodes)
