#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   License: BSD License (kratos/license.txt)
#
"""Interface traces and narrow-band velocity for a 2D height contour."""
import bisect
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD


def phase_densities(patches):
    """Read uniform positive densities from the two fluid patches."""
    densities = []
    for patch in patches:
        values = {float(element.Properties[KM.DENSITY]) for element in patch.Elements}
        if len(values) != 1 or not all(math.isfinite(value) and value > 0.0 for value in values):
            raise ValueError("Interface velocity requires one positive finite density per phase")
        densities.append(values.pop())
    return tuple(densities)


def select_interface_velocity(strategy, water, air, densities):
    """Return the requested interface trace, without changing either phase."""
    if strategy == "water_sided":
        return tuple(water[:2])
    if strategy == "phase_specific":
        return tuple((water[d] + air[d]) / 2.0 for d in range(2))
    if strategy == "density_weighted":
        water_density, air_density = densities
        total = water_density + air_density
        return tuple((water_density * water[d] + air_density * air[d]) / total for d in range(2))
    raise ValueError(f"Unknown interface velocity strategy: {strategy}")


def closest_point_on_segments(point, segments):
    """Return distance and closest point on line segments in any dimension."""
    best = None
    for a, b in segments:
        direction = tuple(v - u for u, v in zip(a, b))
        length_squared = sum(v * v for v in direction)
        if length_squared == 0.0:
            continue
        fraction = max(0.0, min(1.0, sum((x - u) * v for x, u, v in
                                          zip(point, a, direction)) / length_squared))
        projection = tuple(u + fraction * v for u, v in zip(a, direction))
        distance = math.sqrt(sum((x - y) ** 2 for x, y in zip(point, projection)))
        if best is None or distance < best[0]:
            best = distance, projection
    if best is None:
        raise ValueError("Interface must contain a non-degenerate segment")
    return best


class _ContourSegmentIndex:
    """Bounding-box tree for exact closest-point queries on a height contour."""

    def __init__(self, segments):
        self.segments = segments

        def build(start, end):
            points = [point for segment in segments[start:end] for point in segment]
            bounds = (min(p[0] for p in points), min(p[1] for p in points),
                      max(p[0] for p in points), max(p[1] for p in points))
            if end - start <= 4:
                return bounds, start, end, None, None
            middle = (start + end) // 2
            return bounds, start, end, build(start, middle), build(middle, end)

        self.root = build(0, len(segments))

    def closest(self, x, y):
        def lower_bound(node):
            xmin, ymin, xmax, ymax = node[0]
            return math.hypot(max(xmin - x, 0.0, x - xmax), max(ymin - y, 0.0, y - ymax))

        best = None
        best_index = len(self.segments)
        stack = [self.root]
        while stack:
            node = stack.pop()
            if best is not None and lower_bound(node) > best[0] + 1e-14 * max(1.0, best[0]):
                continue
            _, start, end, left, right = node
            if left is None:
                for i in range(start, end):
                    candidate = closest_point_on_segments((x, y), (self.segments[i],))
                    if best is None or candidate[0] < best[0] or (candidate[0] == best[0] and i < best_index):
                        best, best_index = candidate, i
            elif lower_bound(left) <= lower_bound(right):
                stack.extend((right, left))
            else:
                stack.extend((left, right))
        return best


class InterfaceVelocityExtension:
    """Extend a selected interface trace over a finite band by closest segment.

    Away from the contour, blend linearly into the existing physical phase
    velocity. This is a geometric extension for the existing height-function
    implementation, not a velocity solve on the fluid model.
    """

    def __init__(self, contour, sampler, strategy, densities, width, *, allow_general_contour=False):
        if (len(contour) < 2 or not math.isfinite(width) or width <= 0.0 or
                any(math.dist(a, b) == 0.0 for a, b in zip(contour, contour[1:])) or
                (not allow_general_contour and any(b[0] <= a[0] for a, b in zip(contour, contour[1:])))):
            raise ValueError("Expected a valid contour and positive finite extension width")
        if (strategy not in ("phase_specific", "density_weighted", "water_sided") or
                len(densities) != 2 or any(not math.isfinite(value) or value <= 0.0 for value in densities)):
            raise ValueError("Expected a supported strategy and two positive finite densities")
        self.contour = tuple(tuple(point) for point in contour)
        self.xs = [point[0] for point in contour]
        self.sampler, self.strategy, self.densities, self.width = sampler, strategy, densities, width
        self._diagnostic_node_values = {}

    def interface_value(self, x, y):
        water, air = self.sampler(x, y, 0), self.sampler(x, y, 1)
        return water, air, select_interface_velocity(self.strategy, water, air, self.densities)

    def closest(self, x, y):
        start = max(0, bisect.bisect_left(self.xs, x - self.width) - 1)
        stop = min(len(self.contour) - 1, bisect.bisect_right(self.xs, x + self.width))
        best = None
        for i in range(start, stop):
            a, b = self.contour[i:i + 2]
            dx, dy = b[0] - a[0], b[1] - a[1]
            fraction = max(0.0, min(1.0, ((x - a[0]) * dx + (y - a[1]) * dy) / (dx * dx + dy * dy)))
            point = (a[0] + fraction * dx, a[1] + fraction * dy)
            distance = math.hypot(x - point[0], y - point[1])
            if best is None or distance < best[0]:
                best = (distance, point)
        return best if best is not None and best[0] < self.width else None

    def __call__(self, x, y, phase):
        key = (x, y, phase)
        if key in self._diagnostic_node_values:
            return self._diagnostic_node_values.pop(key)
        if self.strategy == "phase_specific":
            return self.sampler(x, y, phase)
        closest = self.closest(x, y)
        if closest is None:
            return self.sampler(x, y, phase)
        distance, point = closest
        _, _, interface = self.interface_value(*point)
        if distance == 0.0:
            return interface
        bulk = self.sampler(x, y, phase)
        # Keep a two-cell core at the interface before blending across the
        # outer cell. Cut-cell vertices then carry the same constant trace.
        inner = 2.0 * self.width / 3.0
        fraction = max(0.0, (distance - inner) / (self.width - inner))
        return tuple((1.0 - fraction) * interface[d] + fraction * bulk[d] for d in range(2))

    def diagnostics(self, part, tolerance):
        """Compare the P1 transport velocity with traces on the physical contour.

        A contour segment is sampled at its midpoint using the containing
        transport triangle. This remains well-defined if contour repair moves
        a segment across a level-set triangle edge.
        """
        # The caller next samples the same nodes for convection. Reuse these
        # values once, while the captured phase fields and contour are unchanged.
        self._diagnostic_node_values.clear()
        node_values = {}
        values = {}
        locator = KM.BinBasedFastPointLocator2D(part)
        locator.UpdateSearchDatabase()
        segments = []
        required_nodes = {}
        for a, b in zip(self.contour, self.contour[1:]):
            length = math.hypot(b[0] - a[0], b[1] - a[1])
            if length <= tolerance:
                continue
            x, y = (a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0
            found, shape, element = locator.FindPointOnMesh([x, y, 0.0])
            if not found:
                raise ValueError(f"Physical interface point ({x}, {y}) is outside the level-set mesh")
            nodes = list(element.GetGeometry())
            if len(nodes) != 3:
                raise ValueError("Interface velocity diagnostics require triangular transport elements")
            required_nodes.update((node.Id, node) for node in nodes)
            segments.append((x, y, length, (-(b[1]-a[1])/length, (b[0]-a[0])/length),
                             nodes, tuple(shape)))
        nodes_to_sample = part.Nodes
        if getattr(self, "_cpp_index", None) is not None:
            self.sampling_statistics["interface_search_calls"] += 1
            node_ids = list(required_nodes)
            traces = CFD.TwoFluidPhaseVelocitySampler.SampleWaterNormalNodeIds(
                part, node_ids, self._cpp_sampler, self._cpp_index, tolerance)
            self.sampling_statistics["diagnostic_batch_calls"] += 1
            self.sampling_statistics["diagnostic_batch_nodes"] += len(node_ids)
            values.update((node_id, (trace[0], trace[1])) for node_id, trace in zip(node_ids, traces))
            nodes_to_sample = ()
        for node in nodes_to_sample:
            phi = node.GetSolutionStepValue(KM.DISTANCE)
            phases = (0, 1) if abs(phi) <= tolerance else ((0,) if phi < 0.0 else (1,))
            traces = [self(node.X, node.Y, phase) for phase in phases]
            for phase, trace in zip(phases, traces):
                node_values[(node.X, node.Y, phase)] = trace
            values[node.Id] = tuple(sum(v[d] for v in traces) / len(traces) for d in range(2))
        samples = []
        error_squared = normal_error_squared = total_length = 0.0
        maximum = normal_maximum = 0.0
        for x, y, length, normal, nodes, shape in segments:
            water, air, interface = self.interface_value(x, y)
            interpolated = tuple(sum(shape[i] * values[node.Id][d] for i, node in enumerate(nodes))
                                 for d in range(2))
            error = math.hypot(*(interpolated[d] - interface[d] for d in range(2)))
            dot = lambda vector: sum(vector[d] * normal[d] for d in range(2))
            normal_error = dot(interpolated) - dot(interface)
            samples.append({"point": (x, y), "normal": normal, "weight": length,
                            "water_normal_velocity": dot(water), "air_normal_velocity": dot(air),
                            "interface_normal_velocity": dot(interface),
                            "normal_minus_water": dot(interface) - dot(water),
                            "normal_minus_air": dot(interface) - dot(air),
                            "interface_minus_water": tuple(interface[d] - water[d] for d in range(2)),
                            "interface_minus_air": tuple(interface[d] - air[d] for d in range(2)),
                            "extension_error": error, "normal_extension_error": normal_error})
            maximum = max(maximum, error)
            normal_maximum = max(normal_maximum, abs(normal_error))
            error_squared += length * error * error
            normal_error_squared += length * normal_error * normal_error
            total_length += length
        if not samples:
            raise ValueError("No measurable interface segments on the transport mesh")
        self._diagnostic_node_values = node_values
        return {"strategy": self.strategy, "densities": self.densities, "band_width": self.width,
                "samples": samples, "interface_length": total_length,
                "max_extension_error": maximum, "l2_extension_error": math.sqrt(error_squared),
                "max_normal_extension_error": normal_maximum,
                "l2_normal_extension_error": math.sqrt(normal_error_squared)}


class WaterNormalVelocityExtension(InterfaceVelocityExtension):
    """Water trace extended along contour normals for level-set transport.

    The extension is exact through five local mesh lengths in air, then blends
    to the air velocity over one additional local mesh length.
    """

    def __init__(self, contour, sampler, densities, part, water_only=False, *, general_contour=False):
        if general_contour and not water_only:
            raise ValueError("General-contour normal extension currently requires water_only")
        super().__init__(contour, sampler, "water_sided", densities, 1.0,
                         allow_general_contour=general_contour)
        self.strategy = "water_normal_extension"
        self.water_only = water_only
        self.segments = tuple(zip(self.contour, self.contour[1:]))
        cpp_sampler = getattr(sampler, "cpp_sampler", None)
        self._cpp_sampler = cpp_sampler
        self._cpp_index = None
        self.sampling_statistics = {"batch_calls": 0, "batch_nodes": 0, "closest_calls": 0,
                                    "point_requests": 0, "interface_search_calls": 0,
                                    "diagnostic_batch_calls": 0, "diagnostic_batch_nodes": 0}
        if water_only and cpp_sampler is not None:
            segments = [((a[0], a[1], 0.0), (b[0], b[1], 0.0)) for a, b in self.segments]
            self._cpp_index = CFD.PiecewiseLinearInterfaceSearch(segments)
            def sample_nodes(model_part, tolerance):
                self.sampling_statistics["batch_calls"] += 1
                self.sampling_statistics["batch_nodes"] += model_part.NumberOfNodes()
                return CFD.TwoFluidPhaseVelocitySampler.SampleWaterNormalNodes(
                    model_part, cpp_sampler, self._cpp_index, tolerance)
            self.sample_nodes = sample_nodes
            self._segment_index = None
        else:
            self._segment_index = _ContourSegmentIndex(self.segments)
        self.spacing = {}
        if self.water_only:
            return
        for element in part.Elements:
            nodes = list(element.GetGeometry())
            for i, node in enumerate(nodes):
                for other in nodes[i + 1:]:
                    length = math.sqrt((node.X - other.X) ** 2 + (node.Y - other.Y) ** 2 +
                                       (node.Z - other.Z) ** 2)
                    if length > 0.0:
                        for endpoint in (node, other):
                            key = (endpoint.X, endpoint.Y)
                            self.spacing[key] = min(self.spacing.get(key, length), length)

    def interface_value(self, x, y):
        water = self.sampler(x, y, 0)
        air = water if self.water_only else self.sampler(x, y, 1)
        return water, air, tuple(water[:2])

    def closest(self, x, y):
        self.sampling_statistics["closest_calls"] += 1
        if self._cpp_index is not None:
            distance, point = self._cpp_index.Closest((x, y, 0.0))
            return distance, point[:2]
        return self._segment_index.closest(x, y)

    def diagnostics(self, part, tolerance):
        result = super().diagnostics(part, tolerance)
        result["band_width"] = None  # The width varies with local mesh spacing.
        return result

    def __call__(self, x, y, phase):
        self.sampling_statistics["point_requests"] += 1
        key = (x, y, phase)
        if key in self._diagnostic_node_values:
            return self._diagnostic_node_values.pop(key)
        if phase == 0:
            return self.sampler(x, y, 0)[:2]
        distance, point = self.closest(x, y)
        interface = self.sampler(*point, 0)[:2]
        if self.water_only:
            return interface
        h = self.spacing[(x, y)]
        fraction = max(0.0, min(1.0, distance / h - 5.0))
        if fraction == 0.0:
            return interface
        bulk = self.sampler(x, y, 1)
        return tuple((1.0 - fraction) * interface[d] + fraction * bulk[d] for d in range(2))
