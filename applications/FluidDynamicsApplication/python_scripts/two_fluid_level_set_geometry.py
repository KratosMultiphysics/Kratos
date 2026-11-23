#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   License: BSD License (kratos/license.txt)
#
"""Extract an open height-function interface from a P1 level-set mesh."""
import bisect
import math
import time as wall_time

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD

_MAX_CONTOUR_CORRECTION_FRACTION = 0.10


def extract_general_contour(model_part, tolerance=1e-10, *, validation_backend="indexed"):
    """Extract an unmodified wall-to-wall P1 contour, oriented left to right.

    Water is the negative-distance region bounded by the contour and the
    lower tank boundary; the left-hand normal of each segment points into air.
    This utility does not construct fluid or Gap-SBM geometry.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be finite and positive")
    if validation_backend not in ("indexed", "direct", "python"):
        raise ValueError("Unknown general-contour validation backend")
    try:
        point_data, edge_data, isolated_data, sign_data, bounds = (
            CFD.HeightContourExtractionUtilities.Collect(model_part, tolerance))
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    points = {(a, b): (x, y) for a, b, x, y in point_data}
    adjacency = {}
    for a, b, c, d in edge_data:
        first, second = (a, b), (c, d)
        adjacency.setdefault(first, set()).add(second)
        adjacency.setdefault(second, set()).add(first)
    signs = dict(sign_data)
    for key in map(tuple, isolated_data):
        if key not in adjacency and signs.get(key[0], 0) not in (1, 2):
            raise ValueError(f"Ambiguous isolated level-set zero at {points[key]}")
    endpoints = [key for key, neighbors in adjacency.items() if len(neighbors) == 1]
    if len(endpoints) != 2 or any(len(neighbors) > 2 for neighbors in adjacency.values()):
        raise ValueError("General interface must be one open unbranched contour")
    xmin, xmax, ymin, ymax = bounds
    left = [key for key in endpoints if abs(points[key][0]-xmin) <= tolerance]
    right = [key for key in endpoints if abs(points[key][0]-xmax) <= tolerance]
    if len(left) != 1 or len(right) != 1 or left[0] == right[0]:
        raise ValueError("General interface must connect the left and right walls")
    ordered, previous, current = [], None, left[0]
    while current is not None:
        ordered.append(current)
        remaining = adjacency[current] - ({previous} if previous is not None else set())
        previous, current = current, next(iter(remaining)) if remaining else None
        if len(ordered) > len(adjacency):
            raise ValueError("General interface contains a loop")
    if len(ordered) != len(adjacency) or ordered[-1] != right[0]:
        raise ValueError("General interface contains disconnected components")
    contour = [points[key] for key in ordered]
    if validation_backend != "python":
        try:
            CFD.ValidateGeneralContour(model_part, contour, bounds, tolerance, validation_backend == "indexed")
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        return contour
    for x, y in contour[1:-1]:
        if min(abs(x-xmin), abs(x-xmax), abs(y-ymin), abs(y-ymax)) <= tolerance:
            raise ValueError(f"General interface has an additional boundary contact at ({x}, {y})")

    def cross(a, b, c):
        return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])

    def on_segment(a, b, p):
        scale = max(math.hypot(b[0]-a[0], b[1]-a[1]), tolerance)
        return (abs(cross(a, b, p)) <= tolerance*scale and
                min(a[0], b[0])-tolerance <= p[0] <= max(a[0], b[0])+tolerance and
                min(a[1], b[1])-tolerance <= p[1] <= max(a[1], b[1])+tolerance)

    for i, (a, b) in enumerate(zip(contour, contour[1:])):
        if math.dist(a, b) <= tolerance:
            raise ValueError(f"Degenerate general-interface segment at {a}")
        for j in range(i+2, len(contour)-1):
            c, d = contour[j:j+2]
            if (max(a[0], b[0])+tolerance < min(c[0], d[0]) or
                    max(c[0], d[0])+tolerance < min(a[0], b[0]) or
                    max(a[1], b[1])+tolerance < min(c[1], d[1]) or
                    max(c[1], d[1])+tolerance < min(a[1], b[1])):
                continue
            p, q, r, s = cross(a, b, c), cross(a, b, d), cross(c, d, a), cross(c, d, b)
            if ((p*q < 0.0 and r*s < 0.0) or on_segment(a, b, c) or on_segment(a, b, d) or
                    on_segment(c, d, a) or on_segment(c, d, b)):
                raise ValueError(f"General interface self-intersects between segments {i} and {j}")

    # Closing the oriented chain along the bottom makes a clockwise water
    # polygon. Classify nodes by parity, with exact contour points exempt.
    polygon = contour + [(xmax, ymin), (xmin, ymin)]
    for node in model_part.Nodes:
        phi = node.GetSolutionStepValue(KM.DISTANCE)
        if abs(phi) <= tolerance:
            continue
        # A ray originating exactly on the tank boundary is ambiguous. Use
        # the adjacent interior point for classification, while retaining the
        # original node and DISTANCE value for validation and assembly.
        query_x = (math.nextafter(node.X, 0.5*(xmin+xmax))
                   if node.X <= xmin or node.X >= xmax else node.X)
        query_y = (math.nextafter(node.Y, 0.5*(ymin+ymax))
                   if node.Y <= ymin or node.Y >= ymax else node.Y)
        inside = False
        for a, b in zip(polygon, polygon[1:] + polygon[:1]):
            if (a[1] > query_y) != (b[1] > query_y):
                crossing = a[0] + (query_y-a[1])*(b[0]-a[0])/(b[1]-a[1])
                if crossing > query_x:
                    inside = not inside
        if inside != (phi < 0.0) and _distance_to_chain(node.X, node.Y, contour) > tolerance:
            raise ValueError(f"Level-set phase does not match the oriented contour at ({node.X}, {node.Y})")
    return contour


def _repair_height_contour(contour, local_sizes, tolerance, tank_area):
    """Project a stitched chain to increasing x without changing its order."""
    original_area = sum((b[0]-a[0])*(a[1]+b[1])*0.5 for a, b in zip(contour, contour[1:]))
    retained = [0]
    removed = []
    for i in range(1, len(contour)-1):
        previous = contour[retained[-1]]
        if math.hypot(contour[i][0]-previous[0], contour[i][1]-previous[1]) <= tolerance:
            removed.append(i)
        else:
            retained.append(i)
    last = len(contour)-1
    if len(retained) > 1 and math.hypot(contour[last][0]-contour[retained[-1]][0],
                                       contour[last][1]-contour[retained[-1]][1]) <= tolerance:
        removed.append(retained.pop())
    retained.append(last)
    points = [contour[i] for i in retained]
    scale = max(1.0, *(abs(point[0]) for point in points))
    separation = max(2.0*tolerance, 16.0*math.ulp(scale))
    lower = points[0][0]
    upper = points[-1][0] - (len(points)-1)*separation
    if upper < lower:
        raise ValueError("Contour cannot be made strictly increasing without moving a wall endpoint")

    # Pool-adjacent-violators regression on x_i-i*separation. Clipping the
    # interior to the endpoint bounds keeps both wall endpoints fixed.
    blocks = []
    for i in range(1, len(points)-1):
        value = min(upper, max(lower, points[i][0]-i*separation))
        blocks.append([i, i+1, value, 1])
        while len(blocks) > 1 and blocks[-2][2] > blocks[-1][2]:
            right = blocks.pop()
            left = blocks.pop()
            count = left[3]+right[3]
            blocks.append([left[0], right[1], (left[2]*left[3]+right[2]*right[3])/count, count])
    repaired = list(points)
    for first, end, value, _ in blocks:
        for i in range(first, end):
            repaired[i] = (value+i*separation, points[i][1])
    if any(b[0]-a[0] <= tolerance for a, b in zip(repaired, repaired[1:])):
        raise ValueError("Contour cannot be made strictly increasing at the requested tolerance")
    changed = [(retained[i], abs(new[0]-old[0]))
               for i, (old, new) in enumerate(zip(points, repaired)) if new[0] != old[0]]
    for i in removed:
        distance = min(math.hypot(contour[i][0]-point[0], contour[i][1]-point[1]) for point in repaired)
        changed.append((i, distance))
    for index, displacement in changed:
        if displacement > _MAX_CONTOUR_CORRECTION_FRACTION*local_sizes[index]:
            x, y = contour[index]
            raise ValueError(f"Contour defect near ({x:.12g}, {y:.12g}) requires displacement {displacement:.6g}, "
                             f"exceeding 10% of local mesh size {local_sizes[index]:.6g}; "
                             "genuine overturning is not supported")
    new_area = sum((b[0]-a[0])*(a[1]+b[1])*0.5 for a, b in zip(repaired, repaired[1:]))
    area_change = new_area-original_area
    maximum = max(changed, key=lambda item: item[1]) if changed else (0, 0.0)
    if abs(area_change) > 1e-6*tank_area:
        raise ValueError(f"Contour repair near {contour[maximum[0]]} would change water area by {area_change:+.6g}, "
                         f"exceeding the limit {1e-6*tank_area:.6g}")
    affected = [contour[index][0] for index, _ in changed]
    return repaired, {"count": len(changed), "max_displacement": maximum[1],
                      "location": contour[maximum[0]], "area_change": area_change,
                      "extent": (min(affected), max(affected)) if affected else None}


def _distance_to_chain(x, y, contour):
    best = math.inf
    for a, b in zip(contour, contour[1:]):
        dx, dy = b[0]-a[0], b[1]-a[1]
        length2 = dx*dx+dy*dy
        if length2 == 0.0:
            continue
        fraction = max(0.0, min(1.0, ((x-a[0])*dx+(y-a[1])*dy)/length2))
        best = min(best, math.hypot(x-a[0]-fraction*dx, y-a[1]-fraction*dy))
    return best


def extract_height_contour(model_part, tolerance=1e-10):
    """Return ordered (x, y) intersections of DISTANCE=0 with a triangle mesh.

    The level set is negative below the interface and positive above. Only one
    continuous wall-to-wall height function is supported. Keys identify mesh
    vertices or edges, so matching triangle intersections are shared exactly.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be finite and positive")
    try:
        point_data, edge_data, isolated_data, sign_data, bounds = (
            CFD.HeightContourExtractionUtilities.Collect(model_part, tolerance))
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    points = {(a, b): (x, y) for a, b, x, y in point_data}
    segments = {((a, b), (c, d)) for a, b, c, d in edge_data}
    isolated = {tuple(key) for key in isolated_data}

    adjacency = {}
    for a, b in segments:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    isolated_only = isolated.difference(adjacency)
    if isolated_only:
        nearby_signs = dict(sign_data)
        if any(nearby_signs.get(key[0], 0) not in (1, 2) for key in isolated_only):
            raise ValueError("The level set has an ambiguous isolated zero away from the interface; restart from "
                             "an accepted checkpoint or rerun with a smaller fixed time step")
        locations = [points[key] for key in sorted(isolated_only)]
        KM.Logger.PrintWarning("HeightContour", f"Ignored {len(locations)} isolated same-phase zero nodes at "
                               f"{locations}; contour displacement=0 and water area change=+0.")
    endpoints = [key for key, neighbours in adjacency.items() if len(neighbours) == 1]
    if len(endpoints) != 2 or any(len(neighbours) > 2 for neighbours in adjacency.values()):
        raise ValueError("The level set must have one open, unbranched interface; genuine overturning or "
                         "ambiguous topology is not supported. Restart from an accepted checkpoint or rerun "
                         "with a smaller fixed time step")
    xmin, xmax, ymin, ymax = bounds
    endpoints.sort(key=lambda key: points[key][0])
    if abs(points[endpoints[0]][0] - xmin) > tolerance or abs(points[endpoints[1]][0] - xmax) > tolerance:
        raise ValueError("The level-set interface must reach both lateral walls")
    ordered, previous, current = [], None, endpoints[0]
    while current is not None:
        ordered.append(current)
        remaining = adjacency[current] - ({previous} if previous is not None else set())
        previous, current = current, next(iter(remaining)) if remaining else None
        if len(ordered) > len(adjacency):
            raise ValueError("The level-set interface contains a loop")
    if len(ordered) != len(adjacency) or ordered[-1] != endpoints[1]:
        raise ValueError("The level set contains disconnected interfaces")
    contour = [points[key] for key in ordered]
    correction = None
    node_sizes = {}
    if any(b[0] - a[0] <= tolerance for a, b in zip(contour, contour[1:])):
        for element in model_part.Elements:
            geometry = list(element.GetGeometry())
            for a, b in zip(geometry, geometry[1:] + geometry[:1]):
                length = math.hypot(a.X-b.X, a.Y-b.Y)
                if length > 0.0:
                    for node in (a, b):
                        node_sizes[node.Id] = min(node_sizes.get(node.Id, length), length)
        try:
            sizes = [min(node_sizes[node_id] for node_id in key) for key in ordered]
            tank_area = (xmax-xmin)*(ymax-ymin)
            contour, correction = _repair_height_contour(contour, sizes, tolerance, tank_area)
        except (ValueError, KeyError) as error:
            raise ValueError(f"Unable to repair the height contour: {error}. "
                             "Restart from an accepted checkpoint or rerun with a smaller fixed time step; "
                             "genuine overturning is not supported.") from error
    for node_id, x, y in CFD.HeightContourExtractionUtilities.FindSignMismatches(model_part, contour, tolerance):
        if (correction is None or node_id not in node_sizes or
                _distance_to_chain(x, y, contour) > _MAX_CONTOUR_CORRECTION_FRACTION*node_sizes[node_id] + tolerance):
            raise ValueError(f"DISTANCE has an inconsistent phase sign at ({x:.12g}, {y:.12g}); "
                             "restart from an accepted checkpoint or rerun with a smaller fixed time step. "
                             "Genuine overturning is not supported.")
    if correction is not None and correction["count"]:
        KM.Logger.PrintWarning("HeightContour", f"Corrected {correction['count']} points over x={correction['extent']}; "
                               f"maximum displacement={correction['max_displacement']:.6g} at {correction['location']}; "
                               f"water area change={correction['area_change']:+.6g}.")
    return contour


def create_transport_mesh(model, name, lower, upper, divisions):
    """Create an independent triangular P1 level-set mesh on a Cartesian grid."""
    if (len(lower) != 2 or len(upper) != 2 or len(divisions) != 2 or
            not all(math.isfinite(value) for value in (*lower, *upper)) or
            any(upper[d] <= lower[d] for d in range(2)) or
            any(not isinstance(n, int) or isinstance(n, bool) or n < 1 for n in divisions)):
        raise ValueError("Expected finite 2D bounds and positive integer grid divisions")
    part = model.CreateModelPart(name)
    for variable in (KM.DISTANCE, KM.VELOCITY, KM.MESH_VELOCITY, KM.DISTANCE_GRADIENT, KM.NODAL_AREA):
        part.AddNodalSolutionStepVariable(variable)
    part.SetBufferSize(3)
    part.ProcessInfo[KM.DOMAIN_SIZE] = 2
    nx, ny = divisions
    for j in range(ny + 1):
        for i in range(nx + 1):
            part.CreateNewNode(j * (nx + 1) + i + 1,
                               lower[0] + (upper[0] - lower[0]) * i / nx,
                               lower[1] + (upper[1] - lower[1]) * j / ny, 0.0)
    properties = part.CreateNewProperties(1)
    for j in range(ny):
        for i in range(nx):
            node = j * (nx + 1) + i + 1
            part.CreateNewElement("Element2D3N", 2 * (j * nx + i) + 1,
                                  [node, node + 1, node + nx + 2], properties)
            part.CreateNewElement("Element2D3N", 2 * (j * nx + i) + 2,
                                  [node, node + nx + 2, node + nx + 1], properties)
    return part


def create_complete_phase_view(patch, name, contour, negative_side, tolerance=1e-10):
    """Select complete Cartesian Q1 cells on one side of a height contour.

    The view references the patch's existing elements and nodes. The caller
    owns its lifecycle and must discard the old view before rebuilding it.
    """
    if patch.HasSubModelPart(name):
        raise ValueError(f"Phase view {name!r} already exists")
    if len(contour) < 2 or any(b[0] - a[0] <= tolerance for a, b in zip(contour, contour[1:])):
        raise ValueError("Expected a strictly increasing-x contour")
    xs = [point[0] for point in contour]

    def height(x):
        if x < xs[0] - tolerance or x > xs[-1] + tolerance:
            raise ValueError("The contour must span every phase cell")
        index = min(max(bisect.bisect_right(xs, x) - 1, 0), len(xs) - 2)
        a, b = contour[index:index + 2]
        return a[1] + (x - a[0]) * (b[1] - a[1]) / (b[0] - a[0])

    selected = []
    for element in patch.Elements:
        nodes = list(element.GetGeometry())
        if len(nodes) != 4:
            raise ValueError("Complete phase classification requires Q1 cells")
        xmin, xmax = min(node.X for node in nodes), max(node.X for node in nodes)
        ymin, ymax = min(node.Y for node in nodes), max(node.Y for node in nodes)
        heights = [height(xmin), height(xmax)]
        heights.extend(y for x, y in contour if xmin < x < xmax)
        complete = ymax <= min(heights) + tolerance if negative_side else ymin >= max(heights) - tolerance
        if complete:
            selected.append(element)
    if not selected:
        raise ValueError("The phase has no complete Q1 cells")
    view = patch.CreateSubModelPart(name)
    view.AddElements([element.Id for element in selected])
    view.AddNodes(sorted({node.Id for element in selected for node in element.GetGeometry()}))
    return view


class TwoFluidLevelSetTransport:
    """Advect one level set on a fixed triangle mesh using Kratos processes.

    The caller supplies a numerical phase-velocity sampler; it must evaluate a
    phase's bulk or gap extension at the requested physical point. This class
    does not construct the fluid domain or prescribe a fallback for missing
    phase data. A failed step requires the caller to restore a checkpoint.
    """

    def __init__(self, model, name, lower, upper, divisions, linear_solver, *, tolerance=1e-10,
                 level_set_computational_domain="full", level_set_band_width_elements=10,
                 level_set_band_buffer_elements=3, redistance_frequency=None,
                 redistancing_strategy=None, redistancing_gradient_tolerance=0.1,
                 redistancing_neighborhood_elements=3, contour_mode="height"):
        if contour_mode not in ("height", "general"):
            raise ValueError("contour_mode must be height or general")
        if contour_mode == "general" and level_set_computational_domain != "full":
            raise ValueError("General-contour transport currently requires the full domain")
        if level_set_computational_domain not in ("full", "narrow_band"):
            raise ValueError("level_set_computational_domain must be full or narrow_band")
        for value in (level_set_band_width_elements, level_set_band_buffer_elements):
            if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
                raise ValueError("Level-set band widths must be positive integers")
        if redistance_frequency is not None and (isinstance(redistance_frequency, bool) or
                not isinstance(redistance_frequency, int) or redistance_frequency < 0):
            raise ValueError("redistance_frequency must be a nonnegative integer")
        if redistancing_strategy not in (None, "always", "conditional", "never"):
            raise ValueError("Invalid redistancing_strategy")
        if redistancing_strategy is not None and redistance_frequency is not None and not (
                (redistancing_strategy == "always" and redistance_frequency == 1) or
                (redistancing_strategy == "never" and redistance_frequency == 0)):
            raise ValueError("Conflicting redistancing_strategy and redistance_frequency")
        if isinstance(redistancing_gradient_tolerance, bool) or not isinstance(redistancing_gradient_tolerance, (int, float)) or not math.isfinite(redistancing_gradient_tolerance) or redistancing_gradient_tolerance < 0:
            raise ValueError("redistancing_gradient_tolerance must be finite and nonnegative")
        if isinstance(redistancing_neighborhood_elements, bool) or not isinstance(redistancing_neighborhood_elements, int) or redistancing_neighborhood_elements <= 0:
            raise ValueError("redistancing_neighborhood_elements must be a positive integer")
        self.model = model
        self.part = create_transport_mesh(model, name, lower, upper, divisions)
        self.linear_solver = linear_solver
        self.tolerance = tolerance
        self.level_set_computational_domain = level_set_computational_domain
        self.contour_mode = contour_mode
        self.level_set_band_width_elements = level_set_band_width_elements
        self.level_set_band_buffer_elements = level_set_band_buffer_elements
        self.redistance_frequency = (0 if redistancing_strategy == "never" else 1) if redistance_frequency is None else redistance_frequency
        self.redistancing_strategy = redistancing_strategy
        self.redistancing_gradient_tolerance = float(redistancing_gradient_tolerance)
        self.redistancing_neighborhood_elements = redistancing_neighborhood_elements
        self._redistance_step = 0
        self.band_diagnostics = None
        self._band_selector = None
        self._convection = None
        self._redistance = None
        self._failed = False
        self._initialized = False

    def initialize(self, distance, initial_time=0.0):
        if self._initialized:
            raise RuntimeError("Level-set transport is already initialized")
        if not callable(distance) or not math.isfinite(initial_time):
            raise ValueError("Provide a distance function and finite initial time")
        for node in self.part.Nodes:
            value = float(distance(node.X, node.Y))
            if not math.isfinite(value):
                raise ValueError("Initial level-set values must be finite")
            for step in range(3):
                node.SetSolutionStepValue(KM.DISTANCE, step, value)
        contour = self.extract_contour()
        if self.level_set_computational_domain == "narrow_band":
            from KratosMultiphysics.FluidDynamicsApplication.level_set_narrow_band import LevelSetNarrowBand
            self._band_selector = LevelSetNarrowBand(self.part)
        self.part.ProcessInfo[KM.TIME] = initial_time
        self.part.ProcessInfo[KM.DELTA_TIME] = 1.0
        if self.level_set_computational_domain == "narrow_band":
            self._initialized = True
            return contour
        settings = KM.Parameters('''{
            "convection_model_part_name": "",
            "levelset_gradient_variable_name": "DISTANCE_GRADIENT",
            "max_CFL": 1.0,
            "eulerian_error_compensation": true,
            "element_type": "levelset_convection_supg"
        }''')
        settings["convection_model_part_name"].SetString(self.part.Name + "_Convection")
        self._convection = KM.LevelSetConvectionProcess2D(self.part, self.linear_solver, settings)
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

    def extract_contour(self):
        extractor = extract_general_contour if self.contour_mode == "general" else extract_height_contour
        return extractor(self.part, self.tolerance)

    def close(self):
        """Release auxiliary processes while their Model still exists."""
        self._redistance = None
        self._convection = None
        self._initialized = False

    def advance(self, time, sample_phase_velocity, *, redistance=None, stage_callback=None):
        """Advance; by default redistance every configured number of steps (0 disables it)."""
        if not self._initialized or self._failed:
            raise RuntimeError("Initialize transport or restore a failed step first")
        previous_time = self.part.ProcessInfo[KM.TIME]
        if not math.isfinite(time) or time <= previous_time or not callable(sample_phase_velocity):
            raise ValueError("Provide an increasing finite time and a velocity sampler")
        next_step = getattr(self, "_redistance_step", 0) + 1
        frequency = getattr(self, "redistance_frequency", 1)
        strategy = getattr(self, "redistancing_strategy", None)
        do_redistance = (frequency > 0 and next_step % frequency == 0) if redistance is None else redistance
        if redistance is None and strategy == "conditional":
            do_redistance = None
        if self.level_set_computational_domain == "narrow_band":
            contour = self._advance_narrow(time, sample_phase_velocity, do_redistance, stage_callback)
            self._redistance_step = next_step
            if "redistance_applied" not in self.band_diagnostics:
                self.band_diagnostics["redistance_applied"] = bool(do_redistance)
            return contour
        started = wall_time.perf_counter()
        # Complete sampling before changing any nodal values, even when the
        # C++ batch path is available. Other velocity extensions remain callable.
        if hasattr(sample_phase_velocity, "sample_nodes"):
            values = sample_phase_velocity.sample_nodes(self.part, self.tolerance)
            samples = {node.Id: value for node, value in zip(self.part.Nodes, values)}
        else:
            samples = {}
            for node in self.part.Nodes:
                distance = node.GetSolutionStepValue(KM.DISTANCE)
                phases = (0, 1) if abs(distance) <= self.tolerance else ((0,) if distance < 0.0 else (1,))
                velocities = [sample_phase_velocity(node.X, node.Y, phase) for phase in phases]
                if any(len(velocity) < 2 or not all(math.isfinite(v) for v in velocity[:2]) for velocity in velocities):
                    raise ValueError(f"Invalid phase velocity at node {node.Id}")
                samples[node.Id] = [sum(v[d] for v in velocities) / len(velocities) for d in range(2)] + [0.0]
        sampling_seconds = wall_time.perf_counter() - started
        self._failed = True
        import KratosMultiphysics.FluidDynamicsApplication as CFD
        before_area = CFD.LevelSetGradientDiagnostics.WaterArea(self.part)
        if stage_callback is not None:
            stage_callback("before_advection", self.part)
        for node in self.part.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, samples[node.Id])
        self.part.CloneTimeStep(time)
        t0 = wall_time.perf_counter()
        self._convection.Execute()
        convection_seconds = wall_time.perf_counter() - t0
        advected_area = CFD.LevelSetGradientDiagnostics.WaterArea(self.part)
        stats = self._gradient_diagnostics(self.part, [])
        if do_redistance is None:
            do_redistance = stats["gradient_max_deviation"] > self.redistancing_gradient_tolerance
        if stage_callback is not None:
            stage_callback("after_advection", self.part)
        t0 = wall_time.perf_counter()
        if do_redistance:
            self._redistance.Execute()
        redistance_seconds = wall_time.perf_counter() - t0 if do_redistance else 0.0
        final_area = CFD.LevelSetGradientDiagnostics.WaterArea(self.part) if do_redistance else advected_area
        if stage_callback is not None:
            stage_callback("after_redistancing", self.part)
        contour = self.extract_contour() if hasattr(self, "contour_mode") else extract_height_contour(self.part, self.tolerance)
        self.band_diagnostics = {"velocity_sampling_seconds": sampling_seconds,
                                 "convection_seconds": convection_seconds,
                                 "redistance_seconds": redistance_seconds,
                                 "total_seconds": wall_time.perf_counter() - started,
                                 "active_nodes": self.part.NumberOfNodes(),
                                 "active_elements": self.part.NumberOfElements(),
                                 "active_dofs": self.part.NumberOfNodes(),
                                 "full_dofs": self.part.NumberOfNodes(),
                                 "redistance_applied": bool(do_redistance),
                                 "convection_water_area_change": advected_area-before_area,
                                 "redistancing_water_area_change": final_area-advected_area}
        self.band_diagnostics.update(stats)
        self._failed = False
        self._redistance_step = next_step
        return contour

    def _gradient_diagnostics(self, part, boundary_nodes):
        import KratosMultiphysics.FluidDynamicsApplication as CFD
        maximum, mean, count, touches = CFD.LevelSetGradientDiagnostics.Calculate(
            part, getattr(self, "redistancing_neighborhood_elements", 3), boundary_nodes)
        return {"gradient_max_deviation": maximum, "gradient_mean_deviation": mean,
                "gradient_element_count": count, "gradient_touches_boundary": touches}

    def _advance_narrow(self, time, sampler, redistance, stage_callback):
        from KratosMultiphysics.FluidDynamicsApplication.buffered_level_set_trial import solve_buffered_trial, UnsafeBandError
        import KratosMultiphysics.FluidDynamicsApplication as CFD

        started = wall_time.perf_counter()
        before_area = CFD.LevelSetGradientDiagnostics.WaterArea(self.part)
        buffer = self.level_set_band_buffer_elements
        expansion_count = 0
        band_seconds = 0.0
        exterior_seconds = 0.0
        trial_seconds = 0.0
        trial_timings = {}
        boundary_seconds = 0.0
        validation_snapshot_seconds = 0.0
        validation_stage_seconds = 0.0
        validation_contour_seconds = 0.0
        validation_restore_seconds = 0.0

        def make_index(contour):
            points = [(x, y, 0.0) for x, y in contour]
            return CFD.PiecewiseLinearInterfaceSearch(list(zip(points, points[1:])))

        def complete_field(values, contour, index):
            nonlocal exterior_seconds
            t0 = wall_time.perf_counter()
            xs = [point[0] for point in contour]
            result = dict(values)
            for node_id, (distance, _) in index.ClosestNodes(self.part, list(values)):
                node = self.part.GetNode(node_id)
                i = min(max(bisect.bisect_right(xs, node.X) - 1, 0), len(xs) - 2)
                a, b = contour[i], contour[i + 1]
                height = a[1] + (node.X - a[0]) * (b[1] - a[1]) / (b[0] - a[0])
                result[node.Id] = math.copysign(distance, node.Y - height)
            exterior_seconds += wall_time.perf_counter() - t0
            return result

        while True:
            t0 = wall_time.perf_counter()
            band = self._band_selector.select(self.level_set_band_width_elements, buffer)
            band_seconds += wall_time.perf_counter() - t0
            if not band["artificial_edges"]:
                raise RuntimeError("Narrow-band selection covers the full mesh; use full transport or a finer mesh")
            t0 = wall_time.perf_counter()
            try:
                trial = solve_buffered_trial(self.part, band, sampler, time, self.linear_solver,
                                             redistance=redistance, tolerance=self.tolerance,
                                             gradient_diagnostics=self._gradient_diagnostics,
                                             gradient_tolerance=getattr(self, "redistancing_gradient_tolerance", 0.1),
                                             phase_timings=trial_timings)
            except UnsafeBandError:
                if not band["artificial_edges"]:
                    raise
                buffer += max(2, self.level_set_band_buffer_elements)
                expansion_count += 1
                continue
            finally:
                trial_seconds += wall_time.perf_counter() - t0
            t0 = wall_time.perf_counter()
            contours = (trial["advected_contour"], trial["contour"])
            boundary_nodes = {node_id for edge in band["artificial_edges"] for node_id in edge}
            clearance = math.inf
            safe = True
            first_index = make_index(contours[0])
            indices = [first_index, first_index if contours[1] == contours[0] else make_index(contours[1])]
            boundary = [self.part.GetNode(node_id) for node_id in boundary_nodes]
            for contour, values, index in zip(contours, (trial["advected"], trial["distance"]), indices):
                xs = [point[0] for point in contour]
                distances = index.ClosestPoints([(node.X, node.Y, node.Z) for node in boundary])
                for node, (distance, _) in zip(boundary, distances):
                    node_id = node.Id
                    clearance = min(clearance, distance)
                    if distance < 3.0 * self._band_selector.node_sizes[node_id]:
                        safe = False
                    i = min(max(bisect.bisect_right(xs, node.X) - 1, 0), len(xs)-2)
                    a, b = contour[i], contour[i+1]
                    height = a[1] + (node.X-a[0])*(b[1]-a[1])/(b[0]-a[0])
                    if (node.Y-height) * values[node_id] < -self.tolerance:
                        safe = False
            boundary_seconds += wall_time.perf_counter() - t0
            if safe:
                advected = complete_field(trial["advected"], trial["advected_contour"], indices[0])
                final = (advected if contours[0] == contours[1] and trial["advected"] == trial["distance"] else
                         complete_field(trial["distance"], trial["contour"], indices[1]))
                t0 = wall_time.perf_counter()
                previous = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in self.part.Nodes}
                validation_snapshot_seconds += wall_time.perf_counter() - t0
                try:
                    areas = []
                    for values in ((advected,) if final is advected else (advected, final)):
                        t0 = wall_time.perf_counter()
                        for node in self.part.Nodes:
                            node.SetSolutionStepValue(KM.DISTANCE, values[node.Id])
                        validation_stage_seconds += wall_time.perf_counter() - t0
                        t0 = wall_time.perf_counter()
                        extract_height_contour(self.part, self.tolerance)
                        areas.append(CFD.LevelSetGradientDiagnostics.WaterArea(self.part))
                        validation_contour_seconds += wall_time.perf_counter() - t0
                except ValueError:
                    validation_contour_seconds += wall_time.perf_counter() - t0
                    safe = False
                finally:
                    t0 = wall_time.perf_counter()
                    for node in self.part.Nodes:
                        node.SetSolutionStepValue(KM.DISTANCE, previous[node.Id])
                    validation_restore_seconds += wall_time.perf_counter() - t0
                if safe:
                    break
            if not boundary_nodes:
                raise RuntimeError("Unable to construct a safe level-set band")
            buffer += max(2, self.level_set_band_buffer_elements)
            expansion_count += 1

        t0 = wall_time.perf_counter()
        if stage_callback is not None:
            stage_callback("before_advection", self.part)
        for node_id, velocity in trial["velocity"].items():
            self.part.GetNode(node_id).SetSolutionStepValue(KM.VELOCITY, velocity)
        self.part.CloneTimeStep(time)
        if stage_callback is not None:
            for node in self.part.Nodes:
                node.SetSolutionStepValue(KM.DISTANCE, advected[node.Id])
            stage_callback("after_advection", self.part)
        for node in self.part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, final[node.Id])
        if stage_callback is not None:
            stage_callback("after_redistancing", self.part)
        commit_seconds = wall_time.perf_counter() - t0
        t0 = wall_time.perf_counter()
        contour = extract_height_contour(self.part, self.tolerance)
        final_contour_seconds = wall_time.perf_counter() - t0
        self.band_diagnostics = {key: trial[key] for key in ("velocity_sampling_seconds", "convection_seconds",
                                                            "redistance_seconds", "active_nodes", "active_elements")}
        self.band_diagnostics.update(full_nodes=self.part.NumberOfNodes(), full_elements=self.part.NumberOfElements(),
                                     active_dofs=trial["active_nodes"], full_dofs=self.part.NumberOfNodes(),
                                     band_construction_seconds=band_seconds, boundary_clearance=clearance,
                                     exterior_reconstruction_seconds=exterior_seconds,
                                     expansion_count=expansion_count, covers_full_domain=not boundary_nodes,
                                     total_seconds=wall_time.perf_counter() - started)
        self.band_diagnostics.update(trial["gradient_diagnostics"])
        self.band_diagnostics.update(redistance_applied=trial["redistance_applied"],
                                     convection_water_area_change=areas[0]-before_area,
                                     redistancing_water_area_change=areas[-1]-areas[0] if trial["redistance_applied"] else 0.0)
        phases = dict(trial_timings)
        phases.update(band_selection=band_seconds, boundary_check_and_indices=boundary_seconds,
                      exterior_reconstruction=exterior_seconds, validation_snapshot=validation_snapshot_seconds,
                      validation_stage=validation_stage_seconds, validation_contour=validation_contour_seconds,
                      validation_restore=validation_restore_seconds, accepted_commit=commit_seconds,
                      accepted_contour=final_contour_seconds,
                      trial_other_and_model_cleanup=max(0.0, trial_seconds - sum(trial_timings.values())))
        phases["other"] = max(0.0, self.band_diagnostics["total_seconds"] - sum(phases.values()))
        self.band_diagnostics["timing_breakdown_seconds"] = phases
        return contour
