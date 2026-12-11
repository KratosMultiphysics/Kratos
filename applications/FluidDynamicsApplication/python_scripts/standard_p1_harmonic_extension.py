"""Harmonic transport velocity on a fixed, body-fitted P1 mesh."""
import math
from fractions import Fraction

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics import python_linear_solver_factory
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import fixed_solid_normal_axes


class StandardP1HarmonicExtension:
    """Reuse a P1 Laplacian mesh and solve each velocity component separately."""

    def __init__(self, part, solids, solid_walls, solid_wall_condition, tolerance):
        import KratosMultiphysics.ConvectionDiffusionApplication  # Register LaplacianElement2D3N.

        self.part = part
        self.solids = solids
        self.solid_walls = solid_walls
        self.solid_wall_condition = solid_wall_condition
        self.tolerance = tolerance
        self.model = KM.Model()
        self.root = self.model.CreateModelPart("P1HarmonicExtension")
        for variable in (KM.TEMPERATURE, KM.CONDUCTIVITY, KM.HEAT_FLUX):
            self.root.AddNodalSolutionStepVariable(variable)
        self.root.ProcessInfo[KM.DOMAIN_SIZE] = 2
        settings = KM.ConvectionDiffusionSettings()
        settings.SetUnknownVariable(KM.TEMPERATURE)
        settings.SetDiffusionVariable(KM.CONDUCTIVITY)
        settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
        self.root.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings
        properties = self.root.CreateNewProperties(1)
        nodes = list(part.Nodes)
        self.bounds = (min(n.X for n in nodes), max(n.X for n in nodes),
                       min(n.Y for n in nodes), max(n.Y for n in nodes))
        for source in nodes:
            node = self.root.CreateNewNode(source.Id, source.X, source.Y, source.Z)
            node.AddDof(KM.TEMPERATURE)
            node.SetSolutionStepValue(KM.CONDUCTIVITY, 1.0)
            node.SetSolutionStepValue(KM.HEAT_FLUX, 0.0)
        for element in part.Elements:
            geometry = element.GetGeometry()
            if len(geometry) != 3:
                raise ValueError("Standard P1 harmonic extension requires triangles")
            self.root.CreateNewElement("LaplacianElement2D3N", element.Id,
                                       [node.Id for node in geometry], properties)
        self.solver = python_linear_solver_factory.ConstructSolver(
            KM.Parameters('{"solver_type":"amgcl", "tolerance":1e-10, "max_iteration":1000}'))
        self._projection = None
        self._projection_key = None
        self._projection_basis_key = None

    def solve(self, water_sampler, *, geometry_key=None, basis_key=None):
        """Project Q1 water snapshots and extend unsupported vertices into air.

        A geometry key may be reused only while physical polygons and their
        parent IDs are unchanged. The lifecycle replaces its ownership object
        at every rebuild. Basis keys cover the optional extrapolation maps.
        """
        xmin, xmax, ymin, ymax = self.bounds
        walls = {"left": (0, xmin), "right": (0, xmax),
                 "bottom": (1, ymin), "top": (1, ymax)}
        source = getattr(water_sampler, "cpp_sampler", None)
        transfer_diagnostics = None
        if source is not None:
            if self._projection is None:
                if not hasattr(CFD, "P1WaterVelocityProjection"):
                    raise RuntimeError("Rebuild and install FluidDynamicsApplication with P1WaterVelocityProjection")
                self._projection = CFD.P1WaterVelocityProjection(self.part)
            reuse = (geometry_key is not None and geometry_key is self._projection_key
                     and basis_key == self._projection_basis_key)
            if not reuse:
                self._projection.Build(source)
                self._projection_key = geometry_key
                self._projection_basis_key = basis_key
            water_values = self._projection.Apply(source)
            transfer_diagnostics = {
                "method": "lumped_physical_water",
                "water_area": self._projection.GetWaterArea(),
                "projected_nodes": len(water_values),
                "reused_weights": reuse,
            }
        else:
            # Prescribed samplers have no parent-associated physical snapshot.
            water_values = {}
            for node in self.part.Nodes:
                if node.GetSolutionStepValue(KM.DISTANCE) <= 0.0:
                    if (self.solid_wall_condition == "no_slip" and
                            CFD.FixedSolidContainsPoint(self.solids, (node.X, node.Y))):
                        continue
                    value = water_sampler(node.X, node.Y, 0)
                    if len(value) < 2 or not all(math.isfinite(v) for v in value[:2]):
                        raise ValueError(f"Invalid water velocity at level-set node {node.Id}")
                    water_values[node.Id] = tuple(value[:2])
        components = []
        for component in range(2):
            fixed_count = 0
            for source_node in self.part.Nodes:
                node = self.root.GetNode(source_node.Id)
                node.Free(KM.TEMPERATURE)
                node.SetSolutionStepValue(KM.TEMPERATURE, 0.0)
                fixed = source_node.Id in water_values
                value = water_values[source_node.Id][component] if fixed else 0.0
                if any(axis == component and abs((node.X, node.Y)[axis]-position) <= self.tolerance
                       for axis, position in (walls[name] for name in self.solid_walls)):
                    fixed, value = True, 0.0
                if CFD.FixedSolidContainsPoint(self.solids, (node.X, node.Y)):
                    axes = ((0, 1) if self.solid_wall_condition == "no_slip" else
                            fixed_solid_normal_axes(self.solids, node.X, node.Y, self.tolerance))
                    if component in axes:
                        fixed, value = True, 0.0
                if fixed:
                    node.SetSolutionStepValue(KM.TEMPERATURE, value)
                    node.Fix(KM.TEMPERATURE)
                    fixed_count += 1
            if not fixed_count:
                raise RuntimeError("P1 harmonic extension has no Dirichlet constraint")
            if fixed_count < self.root.NumberOfNodes():
                strategy = KM.ResidualBasedLinearStrategy(
                    self.root, KM.ResidualBasedIncrementalUpdateStaticScheme(),
                    KM.ResidualBasedBlockBuilderAndSolver(self.solver), False, False, False, False)
                strategy.SetEchoLevel(0)
                try:
                    strategy.Initialize()
                    strategy.Check()
                    strategy.Solve()
                finally:
                    strategy.Clear()
            components.append({node.Id: node.GetSolutionStepValue(KM.TEMPERATURE) for node in self.root.Nodes})
        values = {(node.X, node.Y): (components[0][node.Id], components[1][node.Id])
                  for node in self.part.Nodes}
        return _NodalExtension(self.part, self.solids, self.tolerance, values, transfer_diagnostics)


class _NodalExtension:
    def __init__(self, part, solids, tolerance, values, transfer_diagnostics=None):
        self.part, self.solids, self.tolerance, self.values = part, solids, tolerance, values
        self.transfer_diagnostics = transfer_diagnostics

    def __call__(self, x, y, phase):
        return self.values[(x, y)]

    def nodal_values(self):
        """Return an independent snapshot indexed by the fixed P1 node IDs."""
        return {node.Id: tuple(self.values[(node.X, node.Y)]) for node in self.part.Nodes}

    def diagnostics(self, part, tolerance):
        return {"strategy": "water_harmonic_extension", "harmonic_extension_type": "standard_p1",
                "samples": None, "water_velocity_transfer": self.transfer_diagnostics}


class P1HistoryInterpolator:
    """Interpolate saved P1 nodal fields on the fixed transport mesh."""

    def __init__(self, part):
        self.part = part
        self.locator = KM.BinBasedFastPointLocator2D(part)
        self.locator.UpdateSearchDatabase()
        self._triangle_bins = None

    def _build_triangle_bins(self):
        """Index triangle bounding boxes only after the fast locator misses."""
        nodes = list(self.part.Nodes)
        xmin, xmax = min(n.X for n in nodes), max(n.X for n in nodes)
        ymin, ymax = min(n.Y for n in nodes), max(n.Y for n in nodes)
        self._bin_origin = (xmin, ymin)
        self._bin_width = max(xmax-xmin, ymax-ymin) / max(1.0, math.sqrt(self.part.NumberOfElements()))
        if self._bin_width <= 0.0:
            raise RuntimeError("P1 history interpolation requires a nondegenerate mesh")
        bins = {}
        for element in self.part.Elements:
            triangle = list(element.GetGeometry())
            if len(triangle) != 3:
                raise RuntimeError("P1 history interpolation requires triangles")
            lo = self._bin(min(n.X for n in triangle), min(n.Y for n in triangle))
            hi = self._bin(max(n.X for n in triangle), max(n.Y for n in triangle))
            for i in range(lo[0], hi[0]+1):
                for j in range(lo[1], hi[1]+1):
                    bins.setdefault((i, j), []).append(triangle)
        self._triangle_bins = bins

    def _bin(self, x, y):
        return (math.floor((x-self._bin_origin[0])/self._bin_width),
                math.floor((y-self._bin_origin[1])/self._bin_width))

    @staticmethod
    def _exact_shape(nodes, x, y):
        coords = [(Fraction(n.X), Fraction(n.Y)) for n in nodes]
        def cross(p, q, r):
            return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
        p = (Fraction(x), Fraction(y))
        denominator = cross(coords[0], coords[1], coords[2])
        if denominator == 0:
            return None
        shape = [cross(coords[1], coords[2], p)/denominator,
                 cross(coords[2], coords[0], p)/denominator,
                 cross(coords[0], coords[1], p)/denominator]
        return [float(value) for value in shape] if all(0 <= value <= 1 for value in shape) else None

    def _containing_triangle(self, x, y):
        if self._triangle_bins is None:
            self._build_triangle_bins()
        # A tolerance-based fast search can select the wrong side of an edge.
        # Test exact containment in the nearby triangles at the original point.
        for nodes in self._triangle_bins.get(self._bin(x, y), ()):
            shape = self._exact_shape(nodes, x, y)
            if shape is not None:
                return nodes, shape
        return None

    def _shape_at(self, x, y):
        found, shape, element = self.locator.FindPointOnMesh([x, y, 0.0])
        if found and any(value < 0.0 or value > 1.0 for value in shape):
            exact = self._exact_shape(list(element.GetGeometry()), x, y)
            if exact is None:
                found = False
            else:
                shape = exact
        if not found:
            fallback = self._containing_triangle(x, y)
            if fallback is None:
                raise RuntimeError(f"P1 history point ({x}, {y}) is outside the transport mesh")
            nodes, shape = fallback
        else:
            nodes = list(element.GetGeometry())
        if len(nodes) != 3:
            raise RuntimeError("P1 history interpolation requires triangles")
        return nodes, shape

    def sample_scalar(self, variable, x, y):
        """Interpolate a nonhistorical scalar on the transport mesh."""
        nodes, shape = self._shape_at(x, y)
        return sum(weight * node.GetValue(variable) for weight, node in zip(shape, nodes))

    def sample(self, values, x, y):
        """Interpolate saved values, or the current transport velocity if values is None."""
        nodes, shape = self._shape_at(x, y)
        try:
            nodal_values = ([values[node.Id] for node in nodes] if values is not None
                            else [node.GetSolutionStepValue(KM.VELOCITY) for node in nodes])
            return [sum(weight * value[d] for weight, value in zip(shape, nodal_values))
                    for d in range(2)] + [0.0]
        except KeyError as exc:
            raise RuntimeError(f"P1 history is missing transport node {exc.args[0]}") from exc
