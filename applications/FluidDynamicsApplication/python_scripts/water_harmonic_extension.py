"""Isolated scalar Gap-SBM harmonic velocity extension on a Cartesian grid."""
import math
import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics import python_linear_solver_factory
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
    fixed_solid_normal_axes)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import PhaseHistory


class WaterHarmonicVelocityExtension:
    """Solve for the harmonic velocity extension over the full air domain."""

    def __init__(self, part, contour, water_sampler, water_patch, tolerance,
                 solid_walls=("left", "right", "bottom"), harmonic_extension_layers=None,
                 fixed_solids=None, solid_boundary_sampler=None,
                 level_set_mesh_type="cartesian", harmonic_grid_divisions=None, solid_mesh_type="immersed",
                 solid_wall_condition="no_slip"):
        if solid_mesh_type not in ("immersed", "body_fitted"):
            raise ValueError("solid_mesh_type must be immersed or body_fitted")
        if solid_wall_condition not in ("no_slip", "slip"):
            raise ValueError("solid_wall_condition must be no_slip or slip")
        if solid_wall_condition == "slip" and fixed_solids:
            fixed_solid_normal_axes(fixed_solids, 0.0, 0.0, tolerance)
        if solid_mesh_type == "body_fitted" and (not fixed_solids or level_set_mesh_type != "body_fitted"):
            raise ValueError("A fitted solid mesh requires fixed solids and fitted level-set mesh")
        if solid_boundary_sampler is not None and (not fixed_solids or not callable(solid_boundary_sampler)):
            raise ValueError("A solid boundary sampler requires fixed solids and must be callable")
        if level_set_mesh_type not in ("cartesian", "body_fitted"):
            raise ValueError("level_set_mesh_type must be cartesian or body_fitted")
        if fixed_solids and level_set_mesh_type != "body_fitted":
            raise ValueError("Fixed solids require a body-fitted level-set mesh")
        if level_set_mesh_type == "body_fitted" and not fixed_solids:
            raise ValueError("Body-fitted harmonic extension requires fixed solids")
        if harmonic_extension_layers is not None:
            raise ValueError("General-contour harmonic extension requires the full air domain")
        # Import registers the Laplace element only when the strategy is used.
        import KratosMultiphysics.ConvectionDiffusionApplication as ConvectionDiffusion

        self.sampler = water_sampler
        self.fixed_solids = fixed_solids or []
        self.level_set_mesh_type = level_set_mesh_type
        self.solid_mesh_type = solid_mesh_type
        self.solid_wall_condition = solid_wall_condition
        self.tolerance = tolerance
        self.solid_boundary_sampler = solid_boundary_sampler
        self._solid_boundary = ()
        self.model = KM.Model()
        root = self.model.CreateModelPart("HarmonicExtension")
        for variable in (KM.TEMPERATURE, KM.CONDUCTIVITY, KM.HEAT_FLUX, KM.VELOCITY):
            root.AddNodalSolutionStepVariable(variable)
        root.ProcessInfo[KM.DOMAIN_SIZE] = 2
        settings = KM.ConvectionDiffusionSettings()
        settings.SetUnknownVariable(KM.TEMPERATURE)
        settings.SetDiffusionVariable(KM.CONDUCTIVITY)
        settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
        root.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings
        properties = root.CreateNewProperties(1)
        properties[KM.PENALTY_COEFFICIENT] = 40.0
        nodes = list(part.Nodes)
        xs, ys = sorted({node.X for node in nodes}), sorted({node.Y for node in nodes})
        if level_set_mesh_type == "body_fitted":
            fluid_nodes = list(water_patch.Nodes)
            if fluid_nodes:
                xs, ys = sorted({node.X for node in fluid_nodes}), sorted({node.Y for node in fluid_nodes})
                if solid_mesh_type != "body_fitted" and len(fluid_nodes) != len(xs)*len(ys):
                    raise ValueError("The harmonic Q1 fluid patch must be a complete Cartesian grid")
            elif (harmonic_grid_divisions is not None and len(harmonic_grid_divisions) == 2 and
                  all(isinstance(n, int) and not isinstance(n, bool) and n > 0 for n in harmonic_grid_divisions)):
                xmin, xmax = min(node.X for node in nodes), max(node.X for node in nodes)
                ymin, ymax = min(node.Y for node in nodes), max(node.Y for node in nodes)
                nx, ny = harmonic_grid_divisions
                xs = [xmin+(xmax-xmin)*i/nx for i in range(nx+1)]
                ys = [ymin+(ymax-ymin)*j/ny for j in range(ny+1)]
            else:
                raise ValueError("Body-fitted extension requires a Cartesian Q1 water patch or harmonic grid divisions")
        if level_set_mesh_type == "cartesian" and len(nodes) != len(xs) * len(ys):
            raise ValueError("Harmonic extension requires a complete Cartesian level-set grid")
        self.top = ys[-1]
        auxiliary_ys = ys
        if solid_mesh_type == "body_fitted":
            auxiliary_nodes = [root.CreateNewNode(node.Id, node.X, node.Y, node.Z) for node in water_patch.Nodes]
        elif level_set_mesh_type == "body_fitted":
            auxiliary_nodes = [root.CreateNewNode(j*len(xs)+i+1, x, y, 0.0)
                               for j, y in enumerate(auxiliary_ys) for i, x in enumerate(xs)]
        else:
            auxiliary_nodes = [root.CreateNewNode(node.Id, node.X, node.Y, node.Z)
                               for node in nodes if auxiliary_ys[0] <= node.Y <= self.top]
        by_coordinate = {(node.X, node.Y): node for node in auxiliary_nodes}
        for auxiliary in auxiliary_nodes:
            auxiliary.AddDof(KM.TEMPERATURE)
            auxiliary.SetSolutionStepValue(KM.CONDUCTIVITY, 1.0)
            auxiliary.SetSolutionStepValue(KM.HEAT_FLUX, 0.0)
        patch = root.CreateSubModelPart("Grid")
        self._harmonic_patch = patch
        patch.AddNodes([node.Id for node in auxiliary_nodes])
        if solid_mesh_type == "body_fitted":
            for element in water_patch.Elements:
                patch.CreateNewElement("LaplacianElement2D4N", element.Id,
                                       [node.Id for node in element.GetGeometry()], properties)
        else:
            for j in range(len(auxiliary_ys) - 1):
                for i in range(len(xs) - 1):
                    ids = [by_coordinate[(x, y)].Id for x, y in ((xs[i], auxiliary_ys[j]), (xs[i+1], auxiliary_ys[j]),
                           (xs[i+1], auxiliary_ys[j+1]), (xs[i], auxiliary_ys[j+1]))]
                    patch.CreateNewElement("LaplacianElement2D4N", j * (len(xs)-1) + i + 1, ids, properties)
        computing = root.CreateSubModelPart("Computing")
        from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import (
            build_water_overlay, assign_water_parents, _prepare_water_gap_triangles,
            water_parent_connectors, water_physical_segments)
        if self.fixed_solids:
            from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components
            chains = contour_components(contour)
            contour = CFD.ClipFixedSolidContours(chains, self.fixed_solids, tolerance)
            fixed_overlay = CFD.BuildFixedSolidPhaseOverlay(
                patch, part, self.fixed_solids, tolerance, level_set_mesh_type == "body_fitted",
                solid_mesh_type == "body_fitted")
            try:
                fixed_ownership = CFD.BuildFixedSolidGapOwnership(
                    patch, fixed_overlay, self.fixed_solids, 1, tolerance, solid_mesh_type != "body_fitted")
            except RuntimeError as error:
                if "has no complete parent" not in str(error):
                    raise
                raise RuntimeError(f"Harmonic extension air component has no complete Q1 parent: {error}") from error
            pieces, parents, shared_edges, bulk_cells, triangles, connectors = fixed_ownership
            overlay = {"water_areas": fixed_overlay[3]}
            ownership = {"pieces": pieces, "parents": dict(enumerate(parents)),
                         "shared_edges": shared_edges, "bulk_cells": set(bulk_cells),
                         "gap_triangles": triangles}
            solid_boundary = CFD.BuildFixedSolidBoundarySegments(patch, fixed_overlay, self.fixed_solids, tolerance)
            air_solid_boundary = CFD.AssignFixedSolidBoundaryParents(solid_boundary, fixed_ownership, 1, tolerance)
            self._all_air_solid_boundary = tuple(air_solid_boundary)
            self._solid_boundary = tuple(solid_boundary)
            tank_boundary = ()
            if solid_mesh_type == "body_fitted":
                from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import unsupported_wall_segments
                air_solid_boundary = [piece for record in air_solid_boundary
                                      for piece in unsupported_wall_segments(patch, record, tolerance, self.fixed_solids)]
                wall_names = ("left", "right", "bottom", "top")
                tank_boundary = [piece for record in CFD.FindFixedSolidTankBoundaryParents(
                    patch, fixed_ownership, 1, tolerance) if wall_names[record[1]] in solid_walls
                    for piece in unsupported_wall_segments(patch, record, tolerance)]
        else:
            overlay = build_water_overlay(patch, part, tolerance, positive_phase=True)
            ownership = assign_water_parents(patch, overlay, tolerance, allow_disconnected=True)
            triangles = _prepare_water_gap_triangles(patch, overlay, ownership, tolerance)
            connectors = water_parent_connectors(ownership, tolerance)
        # The helper's segment normal points from the selected phase to
        # the opposite side for the contour orientation used here.
        physical = water_physical_segments(contour, ownership, tolerance)
        adjacency = [[] for _ in ownership["pieces"]]
        for first, second, _ in ownership["shared_edges"]:
            adjacency[first].append(second)
            adjacency[second].append(first)
        interface_parents = {parent for parent, _, _ in physical}
        if self.fixed_solids:
            interface_parents.update(record[2] for record in air_solid_boundary)
        unseen = set(range(len(adjacency)))
        while unseen:
            pending = [unseen.pop()]
            component_parents = set()
            component_cells = set()
            while pending:
                index = pending.pop()
                component_cells.add(ownership["pieces"][index][0])
                component_parents.add(ownership["parents"][index])
                for neighbor in adjacency[index]:
                    if neighbor in unseen:
                        unseen.remove(neighbor)
                        pending.append(neighbor)
            if not component_cells.intersection(ownership["bulk_cells"]):
                KM.Logger.PrintWarning("WaterHarmonicVelocityExtension",
                    "A disconnected extension component has no complete bulk element; "
                    f"using nearest wall-compatible bulk parent(s) {sorted(component_parents)}. "
                    "This couples disconnected extension regions numerically.")
            if not component_parents.intersection(interface_parents):
                raise ValueError("An air component has no physical Dirichlet boundary")
        segments = [(a, b, p, q) for a, b, p, q in connectors]
        segments.extend((parent, 0, end, start) for parent, start, end in physical)
        if self.fixed_solids:
            for _, _, parent, _, start, end, normal, _ in air_solid_boundary:
                dx, dy = end[0]-start[0], end[1]-start[1]
                if dy*normal[0]-dx*normal[1] < 0.0:
                    start, end = end, start
                segments.append((parent, 0, start, end))
            for _, _, parent, _, start, end, normal, _ in tank_boundary:
                dx, dy = end[0]-start[0], end[1]-start[1]
                if dy*normal[0]-dx*normal[1] < 0.0:
                    start, end = end, start
                segments.append((parent, 0, start, end))
        ConvectionDiffusion.LaplacianGapGeometryUtility.CreateGeneral(
            patch, computing, sorted(ownership["bulk_cells"]), triangles, segments, properties)
        phase = patch
        interface = computing.GetSubModelPart("PhysicalInterfaces")
        self.values = {}
        conditions = tuple(interface.Conditions)
        interface_count = len(physical)
        self._boundary_conditions = conditions[:interface_count]
        air_solid_boundary = air_solid_boundary if self.fixed_solids else ()
        tank_boundary = tank_boundary if self.fixed_solids else ()
        solid_count = len(air_solid_boundary) if self.fixed_solids else 0
        solid_conditions = conditions[interface_count:interface_count+solid_count] if self.fixed_solids else conditions[interface_count:]
        tank_conditions = conditions[interface_count+solid_count:] if self.fixed_solids else ()
        if self.fixed_solids and len(solid_conditions) != len(air_solid_boundary):
            raise RuntimeError("Fixed-solid harmonic boundary condition count differs from the partition")
        if self.fixed_solids and len(tank_conditions) != len(tank_boundary):
            raise RuntimeError("Tank harmonic boundary condition count differs from the partition")
        self._solid_conditions = tuple(solid_conditions)
        self._air_solid_boundary = tuple(air_solid_boundary) if self.fixed_solids else ()
        boundary_points = [condition.CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, root.ProcessInfo)
                           for condition in self._boundary_conditions]
        if self.fixed_solids and any(CFD.FixedSolidContainsPoint(self.fixed_solids, (point[0], point[1]))
                                     for points in boundary_points for point in points):
            raise ValueError("Free-surface quadrature lies inside or on the fixed solid")
        traces = [[tuple(water_sampler(point[0], point[1], 0)[:2]) for point in points]
                  for points in boundary_points]
        walls = {"left": (0, xs[0]), "right": (0, xs[-1]),
                 "bottom": (1, ys[0]), "top": (1, ys[-1])}
        if any(wall not in walls for wall in solid_walls):
            raise ValueError("Unknown harmonic extension solid wall")
        fixed = [walls[wall] for wall in solid_walls]
        solver = python_linear_solver_factory.ConstructSolver(
            KM.Parameters('{"solver_type":"amgcl", "tolerance":1e-10, "max_iteration":1000}'))
        components = []
        for component in range(2):
            for node in computing.Nodes:
                node.Free(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
                if any(axis == component and abs((node.X, node.Y)[axis] - coordinate) <= tolerance
                       for axis, coordinate in fixed):
                    node.Fix(KM.TEMPERATURE)
                if solid_mesh_type == "body_fitted" and CFD.FixedSolidContainsPoint(self.fixed_solids, (node.X, node.Y)):
                    axes = fixed_solid_normal_axes(self.fixed_solids, node.X, node.Y, tolerance) if solid_wall_condition == "slip" else (0, 1)
                    if solid_boundary_sampler is not None or component in axes:
                        value = 0.0 if solid_boundary_sampler is None else solid_boundary_sampler(node.X, node.Y)[component]
                        node.SetSolutionStepValue(KM.TEMPERATURE, value)
                        node.Fix(KM.TEMPERATURE)
            for condition, values in zip(self._boundary_conditions, traces):
                condition.SetValue(ConvectionDiffusion.GAP_DIRICHLET_VALUES,
                                   KM.Vector([value[component] for value in values]))
            for condition, record in zip(solid_conditions, air_solid_boundary):
                normal = record[6]
                normal_only = solid_wall_condition == "slip" and solid_boundary_sampler is None
                condition.Set(KM.ACTIVE, not normal_only or abs(normal[component]) > 0.5)
                points = condition.CalculateOnIntegrationPoints(KM.INTEGRATION_COORDINATES, root.ProcessInfo)
                values = ([0.0]*len(points) if solid_boundary_sampler is None else
                          [solid_boundary_sampler(point[0], point[1])[component] for point in points])
                if not all(math.isfinite(value) for value in values):
                    raise ValueError("Non-finite prescribed solid-boundary velocity")
                condition.SetValue(ConvectionDiffusion.GAP_DIRICHLET_VALUES, KM.Vector(values))
            for condition, record in zip(tank_conditions, tank_boundary):
                normal = record[6]
                condition.Set(KM.ACTIVE, abs(normal[component]) > 0.5)
                condition.SetValue(ConvectionDiffusion.GAP_DIRICHLET_VALUES, KM.Vector([0.0]*3))
            strategy = KM.ResidualBasedLinearStrategy(computing, KM.ResidualBasedIncrementalUpdateStaticScheme(),
                KM.ResidualBasedBlockBuilderAndSolver(solver), False, False, False, False)
            strategy.SetEchoLevel(0)
            try:
                strategy.Initialize()
                strategy.Check()
                strategy.Solve()
                components.append({node.Id: node.GetSolutionStepValue(KM.TEMPERATURE) for node in computing.Nodes})
            finally:
                strategy.Clear()
        for node in computing.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, [components[0][node.Id], components[1][node.Id], 0.0])
        history = PhaseHistory("air extension")
        history.capture_water_overlay(phase, overlay, ownership, 0.0)
        air_sampler = CFD.TwoFluidPhaseVelocitySampler(history.slots[0][1], "air extension", tolerance)
        for node in nodes:
            if self.fixed_solids and CFD.FixedSolidContainsPoint(self.fixed_solids, (node.X, node.Y)):
                if (solid_wall_condition == "slip" and solid_boundary_sampler is None and
                        not CFD.FixedSolidContainsInteriorPoint(self.fixed_solids, (node.X, node.Y))):
                    axes = fixed_solid_normal_axes(self.fixed_solids, node.X, node.Y, tolerance)
                    if len(axes) == 2:
                        self.values[(node.X, node.Y)] = (0.0, 0.0)
                    else:
                        distance = node.GetSolutionStepValue(KM.DISTANCE)
                        value = (air_sampler.Sample(node.X, min(node.Y, self.top)) if distance > tolerance else
                                 water_sampler(node.X, node.Y, 0))
                        self.values[(node.X, node.Y)] = self._solid_slip_value(node.X, node.Y, value)
                else:
                    self.values[(node.X, node.Y)] = (0.0, 0.0)
                continue
            if node.GetSolutionStepValue(KM.DISTANCE) > tolerance:
                self.values[(node.X, node.Y)] = tuple(air_sampler.Sample(node.X, min(node.Y, self.top))[:2])
            elif abs(node.GetSolutionStepValue(KM.DISTANCE)) <= tolerance:
                self.values[(node.X, node.Y)] = tuple(water_sampler(node.X, node.Y, 0)[:2])

    def _solid_slip_value(self, x, y, value):
        result = list(value[:2])
        for axis in fixed_solid_normal_axes(self.fixed_solids, x, y, self.tolerance):
            result[axis] = 0.0
        return tuple(result)

    def __call__(self, x, y, phase):
        if self.fixed_solids and CFD.FixedSolidContainsPoint(self.fixed_solids, (x, y)):
            if (self.solid_boundary_sampler is not None and
                    not CFD.FixedSolidContainsInteriorPoint(self.fixed_solids, (x, y))):
                return tuple(self.solid_boundary_sampler(x, y)[:2])
            if (self.solid_wall_condition == "slip" and
                    not CFD.FixedSolidContainsInteriorPoint(self.fixed_solids, (x, y))):
                if len(fixed_solid_normal_axes(self.fixed_solids, x, y, self.tolerance)) == 2:
                    return (0.0, 0.0)
                if phase == 0:
                    return self._solid_slip_value(x, y, self.sampler(x, y, 0))
                return self.values[(x, y)]
            return (0.0, 0.0)
        if phase == 0:
            return self.sampler(x, y, 0)[:2]
        return self.values[(x, y)]

    def diagnostics(self, part, tolerance):
        return {"strategy": "water_harmonic_extension", "samples": None}
