#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   License: BSD License (kratos/license.txt)
#
"""Same-phase Q1 history snapshots for fixed Cartesian two-fluid patches."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD

_MAX_HISTORY_SEARCH_WIDTHS = 10.0
_HISTORY_TRACE_RELATIVE_TOLERANCE = 1e-6
ACCEPTED_P1_HISTORY_STRATEGIES = ("accepted_p1_harmonic", "projected_accepted_p1_harmonic")


class _ConflictingClosestTraces(RuntimeError):
    """Finite closest-support traces disagree and may need more overlap evidence."""


def _warn_distant_history(phase, slot, time, x, y, distance, h):
    if distance > 2.0*h:
        KM.Logger.PrintWarning("PhaseHistory", f"{phase} history slot {slot} at time {time}: "
            f"point ({x}, {y}) is {distance/h:.6g} fluid cell widths from the selected historical support")


def _sample_parent(parent, x, y, gap_basis_settings=None):
    if gap_basis_settings is not None:
        x, y = CFD.MapGapQ1Point((parent[0][1], parent[0][2]), (parent[2][1], parent[2][2]),
                                 (x, y), gap_basis_settings[0], gap_basis_settings[1])
    a, b, _, d = parent
    ex, ey = b[1] - a[1], b[2] - a[2]
    fx, fy = d[1] - a[1], d[2] - a[2]
    determinant = ex * fy - ey * fx
    if abs(determinant) <= 1e-30:
        raise RuntimeError("Degenerate phase-history parent")
    s = ((x - a[1]) * fy - (y - a[2]) * fx) / determinant
    t = (ex * (y - a[2]) - ey * (x - a[1])) / determinant
    shape = ((1 - s) * (1 - t), s * (1 - t), s * t, (1 - s) * t)
    return [sum(shape[i] * parent[i][3][d] for i in range(4)) for d in range(3)]


def _distance_to_polygon(polygon, x, y, tolerance):
    signs, distance = [], math.inf
    for a, b in zip(polygon, polygon[1:] + polygon[:1]):
        dx, dy = b[0] - a[0], b[1] - a[1]
        length2 = dx * dx + dy * dy
        if length2 <= 0.0:
            raise RuntimeError("Degenerate historical phase polygon")
        signs.append(dx * (y - a[1]) - dy * (x - a[0]))
        fraction = max(0.0, min(1.0, ((x - a[0]) * dx + (y - a[1]) * dy) / length2))
        distance = min(distance, math.hypot(x - a[0] - fraction * dx, y - a[1] - fraction * dy))
    if all(sign >= -tolerance for sign in signs) or all(sign <= tolerance for sign in signs):
        return 0.0
    return distance


def _closest_point_on_support(polygon, x, y, tolerance):
    """Return the nearest point on a convex historical support polygon."""
    if _distance_to_polygon(polygon, x, y, tolerance * tolerance) <= tolerance:
        return (x, y)
    closest, distance = None, math.inf
    for a, b in zip(polygon, polygon[1:] + polygon[:1]):
        dx, dy = b[0] - a[0], b[1] - a[1]
        length2 = dx * dx + dy * dy
        if length2 <= 0.0:
            raise RuntimeError("Degenerate historical phase polygon")
        fraction = max(0.0, min(1.0, ((x-a[0])*dx + (y-a[1])*dy) / length2))
        point = (a[0] + fraction*dx, a[1] + fraction*dy)
        current = math.hypot(point[0]-x, point[1]-y)
        if current < distance or (current == distance and (closest is None or point < closest)):
            closest, distance = point, current
    return closest


def _overlap_area_threshold(first, second, tolerance):
    """Bound roundoff in a shared edge without masking resolved overlaps.

    The overlay can compute a common intersection independently in adjacent
    level-set triangles. Only if both endpoints agree to coordinate roundoff
    do we allow the corresponding roundoff-width strip in the area test.
    """
    coordinate_scale = max(abs(value) for polygon in (first, second)
                           for point in polygon for value in point)
    coordinate_roundoff = 4.0 * math.ulp(coordinate_scale)
    def same_point(a, b):
        return (abs(a[0]-b[0]) <= coordinate_roundoff and
                abs(a[1]-b[1]) <= coordinate_roundoff)
    area_roundoff = 0.0
    for a, b in zip(first, first[1:] + first[:1]):
        for c, d in zip(second, second[1:] + second[:1]):
            if same_point(a, d) and same_point(b, c):
                length = max(math.hypot(b[0]-a[0], b[1]-a[1]),
                             math.hypot(d[0]-c[0], d[1]-c[1]))
                area_roundoff = max(area_roundoff, coordinate_roundoff * length)
    return max(tolerance*tolerance, area_roundoff)


class _HistoryCellIndex:
    """Index polygon bounds in Cartesian bins without changing geometric tests."""

    def __init__(self, cells):
        self.cells = cells
        self.bins = {}
        self.bounds = {}
        self.gap_by_parent = {}
        self.width = max((math.hypot(parent[(i + 1) % 4][1] - parent[i][1],
                                     parent[(i + 1) % 4][2] - parent[i][2])
                          for _, parent, _ in cells for i in range(4)), default=0.0)
        for index, (polygon, parent, source) in enumerate(cells):
            if source == "gap":
                key = tuple(node[0] for node in parent)
                self.gap_by_parent.setdefault(key, []).append((polygon, parent))
            if not self.width:
                continue
            bounds = (min(p[0] for p in polygon), max(p[0] for p in polygon),
                      min(p[1] for p in polygon), max(p[1] for p in polygon))
            self.bounds[id(polygon)] = bounds
            xmin, xmax, ymin, ymax = (math.floor(value / self.width) for value in bounds)
            for i in range(xmin, xmax + 1):
                for j in range(ymin, ymax + 1):
                    self.bins.setdefault((i, j), []).append(index)

    def contains(self, polygon, x, y, tolerance):
        """Apply the physical-support test, cheaply rejecting distant polygons.

        The signed-area test has its own tolerance, so a bounding box alone
        cannot reject all points outside it (notably for very small triangles).
        Only reject when the original sign test also proves the point outside.
        """
        bounds = self.bounds.get(id(polygon))
        if bounds is not None:
            xmin, xmax, ymin, ymax = bounds
            if x < xmin - tolerance or x > xmax + tolerance or y < ymin - tolerance or y > ymax + tolerance:
                positive = negative = False
                for a, b in zip(polygon, polygon[1:] + polygon[:1]):
                    dx, dy = b[0] - a[0], b[1] - a[1]
                    if dx * dx + dy * dy <= 0.0:
                        raise RuntimeError("Degenerate historical phase polygon")
                    cross = dx * (y - a[1]) - dy * (x - a[0])
                    positive = positive or cross > tolerance * tolerance
                    negative = negative or cross < -tolerance * tolerance
                if positive and negative:
                    return False
        return _distance_to_polygon(polygon, x, y, tolerance * tolerance) <= tolerance

    def candidates(self, x, y, tolerance, search_widths=1.0):
        if not self.width:
            # Preserve the original errors for a degenerate parent.
            return self.cells
        radius = search_widths*self.width + tolerance
        xmin = math.floor((x - radius) / self.width)
        xmax = math.floor((x + radius) / self.width)
        ymin = math.floor((y - radius) / self.width)
        ymax = math.floor((y + radius) / self.width)
        indices = set()
        for i in range(xmin, xmax + 1):
            for j in range(ymin, ymax + 1):
                indices.update(self.bins.get((i, j), ()))
        return (self.cells[index] for index in sorted(indices))


class PhaseHistory:
    """Store physical bulk/gap support and Q1 velocities at prior times."""

    def __init__(self, phase_name):
        self.phase_name = phase_name
        # The lifecycle rejects restart with different settings, so this
        # immutable configuration applies to all captured BDF slots.
        self.gap_basis_settings = None
        self.fixed_solids = ()
        self.slots = [None, None, None]
        self.general_geometry_slots = [None, None, None]
        self._indices = {}
        self._nodal_indices = {}

    def advance(self):
        self.slots = [None, self.slots[0], self.slots[1]]
        self.general_geometry_slots = [None, self.general_geometry_slots[0], self.general_geometry_slots[1]]
        retained = {id(snapshot[1]) for snapshot in self.slots if snapshot is not None}
        self._indices = {key: value for key, value in self._indices.items() if key in retained}
        self._nodal_indices = {key: value for key, value in self._nodal_indices.items() if key in retained}

    def _index(self, cells):
        key = id(cells)
        index = self._indices.get(key)
        if index is None or index.cells is not cells:
            index = _HistoryCellIndex(cells)
            self._indices[key] = index
        return index

    def exact_nodal_value(self, slot, time, node):
        """Find an accepted Q1 nodal value without sampling parent extensions."""
        if slot not in (1, 2) or self.slots[slot] is None:
            raise RuntimeError(f"Missing {self.phase_name} history in slot {slot}")
        recorded_time, cells = self.slots[slot]
        if not math.isclose(recorded_time, time, rel_tol=1e-12, abs_tol=1e-12):
            raise RuntimeError(f"{self.phase_name} history time mismatch: {time} versus {recorded_time}")
        key = id(cells)
        cached = self._nodal_indices.get(key)
        if cached is None or cached[0] is not cells:
            nodal_values = {}
            for _, parent, _ in cells:
                for node_id, x, y, velocity in parent:
                    value = (x, y, tuple(velocity))
                    if node_id in nodal_values and nodal_values[node_id] != value:
                        raise RuntimeError(f"Conflicting accepted nodal history for node {node_id}")
                    nodal_values[node_id] = value
            cached = (cells, nodal_values)
            self._nodal_indices[key] = cached
        exact = cached[1].get(node.Id)
        return list(exact[2]) if exact is not None and exact[:2] == (node.X, node.Y) else None

    def capture(self, phase, gap_geometry, time):
        if not math.isfinite(time):
            raise ValueError("History time must be finite")

        def parent_snapshot(nodes):
            if len(nodes) != 4:
                raise ValueError("Phase history requires Q1 parent elements")
            return tuple((node.Id, node.X, node.Y, tuple(node.GetSolutionStepValue(KM.VELOCITY))) for node in nodes)

        cells = []
        for element in phase.Elements:
            if element.IsDefined(KM.ACTIVE) and element.IsNot(KM.ACTIVE):
                continue
            nodes = list(element.GetGeometry())
            cells.append((tuple((node.X, node.Y) for node in nodes), parent_snapshot(nodes), "bulk"))
        volumes = {geometry.Id: geometry for geometry in gap_geometry.GetSubModelPart("GapVolumes").Geometries}
        triangles = list(gap_geometry.GetSubModelPart("GapTriangles").Geometries)
        if len(volumes) != len(triangles):
            raise RuntimeError("Gap triangle and quadrature counts differ")
        for triangle in triangles:
            if triangle.Id - 1 not in volumes:
                raise RuntimeError("Gap triangle has no parent quadrature geometry")
            parent = parent_snapshot(list(volumes[triangle.Id - 1]))
            cells.append((tuple((node.X, node.Y) for node in triangle), parent, "gap"))
        self.slots[0] = (float(time), cells)

    def capture_water_overlay(self, phase, overlay, ownership, time):
        """Capture the exact bulk and gap support of a water overlay assembly."""
        if not math.isfinite(time):
            raise ValueError("History time must be finite")
        parents = ownership["parents"]
        pieces = ownership["pieces"]
        if len(parents) != len(pieces) or any(i not in parents for i in range(len(pieces))):
            raise ValueError("Every water overlay piece requires a parent")
        bulk_cells = ownership["bulk_cells"]
        bulk_ids = sorted(cell_id for cell_id in bulk_cells if overlay["water_areas"][cell_id] > 0.0)
        gap_pieces = [(cell_id, parents[index], tuple(tuple(point) for point in polygon))
                      for index, (cell_id, polygon) in enumerate(pieces) if cell_id not in bulk_cells]
        parent_ids = set(bulk_ids)
        parent_ids.update(parent_id for _, parent_id, _ in gap_pieces)
        snapshots = CFD.TwoFluidPhaseVelocitySampler.CaptureParents(phase, parent_ids, KM.VELOCITY)
        cells = [(tuple((node[1], node[2]) for node in snapshots[cell_id]), snapshots[cell_id], "bulk")
                 for cell_id in bulk_ids]
        cells.extend((polygon, snapshots[parent_id], "gap") for _, parent_id, polygon in gap_pieces)
        self.slots[0] = (float(time), cells)
        # Preserve the actual overlay and the triangles supplied to the gap
        # element factory at this accepted time. A later BDF-slot failure must
        # not diagnose itself using the newly rebuilt geometry.
        self.general_geometry_slots[0] = {
            "pieces": gap_pieces,
            "triangles": [(parent_id, tuple(tuple(point) for point in triangle))
                          for parent_id, triangle in ownership.get("gap_triangles", ())],
        }

    def _general_overlap_provenance(self, slot, parent_key, parent_element_ids, polygons):
        geometry = self.general_geometry_slots[slot]
        if geometry is None:
            return "integration geometry was not retained for this history slot"
        parent_id = (parent_element_ids or {}).get(parent_key)
        if parent_id is None:
            return "parent element ID is unavailable for this history slot"
        pieces = [(cell_id, polygon) for cell_id, owner, polygon in geometry["pieces"]
                  if owner == parent_id and polygon in polygons]
        triangles = [triangle for owner, triangle in geometry["triangles"] if owner == parent_id]
        return f"integration_parent={parent_id}, overlay_pieces={pieces}, integration_triangles={triangles}"

    def sample_general(self, slot, time, node, destination_regions, tolerance=1e-10, *,
                       parent_element_ids=None, diagnostic_records=None):
        """Sample accepted phase history using the destination's physical support.

        Water bulk cells and gap polygons may meet on edges where their parent
        extensions are discontinuous. The current bulk and gap regions owned
        by parents incident on the node disambiguate traces by overlap area.
        """
        if slot not in (1, 2) or self.slots[slot] is None:
            raise RuntimeError(f"Missing {self.phase_name} history in slot {slot}")
        recorded_time, cells = self.slots[slot]
        if not math.isclose(recorded_time, time, rel_tol=1e-12, abs_tol=1e-12):
            raise RuntimeError(f"{self.phase_name} history time mismatch: {time} versus {recorded_time}")
        solids = getattr(self, "fixed_solids", ())
        point = (node.X, node.Y)
        if solids and CFD.FixedSolidContainsInteriorPoint(solids, point):
            raise RuntimeError(f"Cannot transfer {self.phase_name} history inside a fixed solid at {point}")
        exact = self.exact_nodal_value(slot, time, node)
        if exact is not None:
            return exact, "existing"

        candidates = []
        index = self._index(cells)
        for polygon, parent, source in index.candidates(
                node.X, node.Y, tolerance, search_widths=_MAX_HISTORY_SEARCH_WIDTHS):
            if solids:
                center = (sum(item[1] for item in parent) / 4.0, sum(item[2] for item in parent) / 4.0)
                closest = _closest_point_on_support(polygon, node.X, node.Y, tolerance)
                if any(CFD.FixedSolidSegmentCrossesInterior(center, point, solid) or
                       CFD.FixedSolidSegmentCrossesInterior(closest, point, solid) for solid in solids):
                    continue
                if source == "gap" and self.gap_basis_settings is not None:
                    lower, upper = (parent[0][1], parent[0][2]), (parent[2][1], parent[2][2])
                    mapped = [CFD.MapGapQ1Point(lower, upper, sample, *self.gap_basis_settings)
                              for sample in (point, closest)]
                    if any(CFD.FixedSolidContainsInteriorPoint(solids, value) for value in mapped) or any(
                            CFD.FixedSolidSegmentCrossesInterior(sample, value, solid)
                            for sample, value in zip((point, closest), mapped) for solid in solids):
                        continue
            distance = _distance_to_polygon(polygon, node.X, node.Y, tolerance*tolerance)
            h = min(math.hypot(parent[(i+1)%4][1]-parent[i][1],
                               parent[(i+1)%4][2]-parent[i][2]) for i in range(4))
            if distance <= _MAX_HISTORY_SEARCH_WIDTHS*h+tolerance:
                candidates.append((polygon, parent, source, distance))
        if not candidates:
            raise RuntimeError(f"No same-phase history for {self.phase_name}, slot {slot}, time {time}, "
                               f"point ({node.X}, {node.Y}) within ten fluid cell widths")
        from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import _convex_overlap, _shared_edge
        def polygon_key(polygon):
            points = tuple(tuple(point) for point in polygon)
            rotations = [points[i:]+points[:i] for i in range(len(points))]
            reverse = points[::-1]
            rotations.extend(reverse[i:]+reverse[:i] for i in range(len(reverse)))
            return min(rotations)

        supported = [item for item in candidates if item[3] <= tolerance]
        for i, first in enumerate(supported):
            for second in supported[i+1:]:
                if (tuple(item[0] for item in first[1]) == tuple(item[0] for item in second[1]) and
                        polygon_key(first[0]) == polygon_key(second[0])):
                    continue
                overlap = _convex_overlap(list(first[0]), list(second[0]))
                area_threshold = _overlap_area_threshold(first[0], second[0], tolerance)
                if overlap > area_threshold:
                    def describe(item):
                        key = tuple(entry[0] for entry in item[1])
                        return {"parent_id": (parent_element_ids or {}).get(key), "parent_nodes": key,
                                "source": item[2], "polygon": item[0]}
                    first_key = tuple(entry[0] for entry in first[1])
                    second_key = tuple(entry[0] for entry in second[1])
                    provenance = (self._general_overlap_provenance(
                        slot, first_key, parent_element_ids, (first[0], second[0]))
                        if first_key == second_key else
                        "; ".join(self._general_overlap_provenance(slot, key, parent_element_ids, (polygon,))
                                  for key, polygon in ((first_key, first[0]), (second_key, second[0]))))
                    raise RuntimeError(f"Overlapping {self.phase_name} history regions at ({node.X}, {node.Y}), "
                                       f"time {time}: area={overlap:.17g}, threshold={area_threshold:.17g}, "
                                       f"first={describe(first)}, second={describe(second)}; {provenance}")
        bulk = [item for item in candidates if item[2] == "bulk" and item[3] <= tolerance]
        if bulk:
            values = [_sample_parent(item[1], node.X, node.Y) for item in bulk]
            if any(max(abs(a-b) for a, b in zip(values[0], value)) > tolerance for value in values[1:]):
                raise RuntimeError(f"Ambiguous {self.phase_name} bulk history at ({node.X}, {node.Y}), time {time}")
            return values[0], "bulk"

        gap = [item for item in candidates if item[2] == "gap"]
        if not gap:
            # No bulk contains the destination. The zero-overlap fallback
            # below can still extend from the nearest historical bulk support.
            gap = candidates
        nearest = min(item[3] for item in gap)
        gap = [item for item in gap if item[3] <= nearest+tolerance]
        nearest_parents = {tuple(item[0] for item in parent): parent for _, parent, _, _ in gap}

        def warn_parent(parent_key, supports):
            matching = [item for item in supports if tuple(entry[0] for entry in item[1]) == parent_key]
            parent = matching[0][1]
            h = min(math.hypot(parent[(i+1)%4][1]-parent[i][1], parent[(i+1)%4][2]-parent[i][2])
                    for i in range(4))
            _warn_distant_history(self.phase_name, slot, time, node.X, node.Y,
                                  min(item[3] for item in matching), h)

        def extend_from_closest_support():
            supports = []
            for polygon, parent, source, _ in candidates:
                point = _closest_point_on_support(polygon, node.X, node.Y, tolerance)
                supports.append((polygon, parent, point, math.dist(point, (node.X, node.Y)), source))
            nearest_support = min(item[3] for item in supports)
            supports = [item for item in supports if item[3] <= nearest_support + tolerance]
            # Near a tangential projection, an O(tolerance) difference in
            # distance can correspond to an O(sqrt(distance*tolerance))
            # separation of closest points. Choose the actual nearest point,
            # and only reconcile points within that geometric uncertainty.
            nearest_item = min(supports, key=lambda item: (item[3], item[2],
                               tuple(entry[0] for entry in item[1])))
            source_point = nearest_item[2]
            point_tolerance = max(tolerance, math.sqrt(tolerance * (2.0*nearest_support + tolerance)))
            if any(math.dist(source_point, item[2]) > point_tolerance for item in supports):
                raise RuntimeError(f"Ambiguous {self.phase_name} history: multiple closest support points "
                                   f"at ({node.X}, {node.Y}), slot {slot}, time {time}: "
                                   f"{[(item[2], item[3]) for item in supports]}; "
                                   f"point_tolerance={point_tolerance:.17g}")
            # A shared vertex alone does not connect two water regions.
            reached, pending = {0}, [0]
            while pending:
                current = pending.pop()
                for index in range(len(supports)):
                    if index not in reached and (polygon_key(supports[current][0]) == polygon_key(supports[index][0]) or
                            _shared_edge(supports[current][0], supports[index][0], tolerance)):
                        reached.add(index)
                        pending.append(index)
            if len(reached) != len(supports):
                raise RuntimeError(f"Ambiguous {self.phase_name} history: disconnected closest supports "
                                   f"at ({node.X}, {node.Y}), slot {slot}, time {time}, source {source_point}")
            parents = {}
            for _, parent, _, _, source in supports:
                key = tuple(item[0] for item in parent)
                if key not in parents or source == "bulk":
                    parents[key] = (parent, source)
            destination_values = [_sample_parent(parent, node.X, node.Y,
                                  self.gap_basis_settings if source == "gap" else None)
                                  for parent, source in parents.values()]
            source_parents = {key: item for key, item in parents.items() if item[1] == "bulk"}
            if not source_parents:
                source_parents = parents
            source_values = [_sample_parent(parent, *source_point,
                             self.gap_basis_settings if source == "gap" else None)
                             for _, (parent, source) in sorted(source_parents.items())]
            jump = max((math.dist(a, b) for i, a in enumerate(destination_values)
                        for b in destination_values[i+1:]), default=0.0)
            source_jump = max((math.dist(a, b) for i, a in enumerate(source_values)
                               for b in source_values[i+1:]), default=0.0)
            scale = max((math.hypot(*value) for value in source_values), default=0.0)
            trace_tolerance = _HISTORY_TRACE_RELATIVE_TOLERANCE * scale
            finite_traces = math.isfinite(source_jump) and math.isfinite(scale)
            if not finite_traces or source_jump > trace_tolerance:
                error = _ConflictingClosestTraces if finite_traces else RuntimeError
                raise error(f"Ambiguous {self.phase_name} history: zero destination intersection; "
                            f"conflicting closest support traces at {source_point}, slot {slot}, time {time}; "
                            f"parents={sorted(parents)}, source_velocities={source_values}, "
                            f"max_velocity_jump={jump:.17g}, source_jump={source_jump:.17g}, "
                            f"source_velocity_scale={scale:.17g}, trace_tolerance={trace_tolerance:.17g}, accepted=False")
            key = min(source_parents)
            parent = source_parents[key][0]
            # Fixed-solid transfer uses a visible parent extension at the
            # destination, preserving affine fields on newly activated nodes.
            # The old zero-overlap fallback remains unchanged without solids.
            velocity = (_sample_parent(parent, node.X, node.Y,
                        self.gap_basis_settings if source_parents[key][1] == "gap" else None)
                        if solids else source_values[0])
            h = min(math.hypot(parent[(i+1)%4][1]-parent[i][1], parent[(i+1)%4][2]-parent[i][2])
                    for i in range(4))
            _warn_distant_history(self.phase_name, slot, time, node.X, node.Y, nearest_support, h)
            record = {"method": "closest_historical_support", "node_id": node.Id,
                      "point": (node.X, node.Y), "slot": slot, "time": time,
                      "source_point": source_point, "source_distance": nearest_support,
                      "candidate_source_points": [item[2] for item in supports],
                      "source_distance_over_h": nearest_support / h,
                      "parent_id": (parent_element_ids or {}).get(key), "parent_node_ids": key,
                      "velocity": velocity, "max_velocity_jump": jump, "source_velocity_jump": source_jump,
                      "source_velocity_scale": scale, "source_trace_tolerance": trace_tolerance,
                      "parents": [{"parent_id": (parent_element_ids or {}).get(parent_key),
                                   "parent_node_ids": parent_key} for parent_key in sorted(parents)]}
            if diagnostic_records is not None:
                diagnostic_records.append(record)
            return velocity, "gap" if nearest_support <= tolerance else "extrapolation"

        def extend_from_closest_full_parent(conflict):
            # Only historical bulk cells are full phase elements. Candidates
            # have already passed the same-phase, distance and solid checks.
            bulk_candidates = [item for item in candidates if item[2] == "bulk"]
            if not bulk_candidates:
                raise conflict
            nearest_distance = min(item[3] for item in bulk_candidates)
            nearest_cells = [item for item in bulk_candidates if item[3] <= nearest_distance + tolerance]
            projections = [(_closest_point_on_support(polygon, node.X, node.Y, tolerance), parent)
                           for polygon, parent, _, _ in nearest_cells]
            projections.sort(key=lambda item: (math.dist(item[0], point), item[0],
                                                tuple(entry[0] for entry in item[1])))
            source_point, parent = projections[0]
            point_tolerance = max(tolerance, math.sqrt(tolerance * (2.0 * nearest_distance + tolerance)))
            if any(math.dist(source_point, other_point) > point_tolerance for other_point, _ in projections):
                raise RuntimeError(f"Ambiguous {self.phase_name} history: multiple closest full-parent points "
                                   f"at {point}, slot {slot}, time {time}") from conflict
            velocities = [_sample_parent(other_parent, *source_point) for _, other_parent in projections]
            scale = max(math.hypot(*velocity) for velocity in velocities)
            jump = max((math.dist(a, b) for i, a in enumerate(velocities)
                        for b in velocities[i+1:]), default=0.0)
            if not math.isfinite(scale) or not math.isfinite(jump) or jump > _HISTORY_TRACE_RELATIVE_TOLERANCE * scale:
                raise RuntimeError(f"Ambiguous {self.phase_name} history: conflicting closest full-parent traces "
                                   f"at {source_point}, slot {slot}, time {time}, jump={jump}") from conflict
            key = tuple(entry[0] for entry in parent)
            h = min(math.hypot(parent[(i+1)%4][1]-parent[i][1], parent[(i+1)%4][2]-parent[i][2])
                    for i in range(4))
            _warn_distant_history(self.phase_name, slot, time, node.X, node.Y, nearest_distance, h)
            if diagnostic_records is not None:
                diagnostic_records.append({"method": "closest_full_parent", "node_id": node.Id,
                    "point": point, "slot": slot, "time": time, "source_point": source_point,
                    "source_distance": nearest_distance, "source_distance_over_h": nearest_distance / h,
                    "parent_id": (parent_element_ids or {}).get(key), "parent_node_ids": key,
                    "velocity": velocities[0], "full_parent_trace_jump": jump,
                    "conflicting_gap_traces": str(conflict)})
            return velocities[0], "extrapolation"

        if len(nearest_parents) == 1:
            parent_key, parent = next(iter(nearest_parents.items()))
            has_overlap = any(_convex_overlap(list(polygon), list(region)) > 0.0
                              for polygon, _ in index.gap_by_parent.get(parent_key, ())
                              for region in destination_regions)
            if has_overlap:
                warn_parent(parent_key, gap)
                return _sample_parent(parent, node.X, node.Y, self.gap_basis_settings), "gap" if nearest <= tolerance else "extrapolation"
            if not destination_regions:
                try:
                    return extend_from_closest_support()
                except _ConflictingClosestTraces as conflict:
                    return extend_from_closest_full_parent(conflict)

        if not destination_regions:
            raise RuntimeError(f"Ambiguous {self.phase_name} history at ({node.X}, {node.Y}): missing destination ownership")
        unique_regions = {polygon_key(region): region for region in destination_regions}
        regions = [unique_regions[key] for key in sorted(unique_regions)]

        def add_overlap(polygon, parent, source, check_roundoff=False):
            areas = []
            for region in regions:
                area = _convex_overlap(polygon, region)
                if area > 0.0 and (not check_roundoff or area > _overlap_area_threshold(polygon, region, tolerance)):
                    areas.append(area)
            if areas:
                parent_key = tuple(item[0] for item in parent)
                overlaps.setdefault((parent_key, source), {}).setdefault(
                    polygon_key(polygon), (polygon, parent, areas))

        overlaps = {}
        expanded_search = False
        if len(nearest_parents) > 1:
            # Include every intersecting piece of a shortlisted historical gap parent.
            for parent_key in nearest_parents:
                for polygon, parent in index.gap_by_parent.get(parent_key, ()):
                    add_overlap(polygon, parent, "gap")
        used_supports = gap
        if not overlaps:
            try:
                return extend_from_closest_support()
            except _ConflictingClosestTraces as conflict:
                # The destination can overlap water outside the closest
                # parents' support. Use it to resolve conflicting traces.
                for polygon, parent, source, _ in candidates:
                    add_overlap(polygon, parent, source, check_roundoff=True)
                if not overlaps:
                    return extend_from_closest_full_parent(conflict)
                used_supports = candidates
                expanded_search = True

        groups = []
        for parent_key, source in sorted(overlaps):
            polygons = overlaps[parent_key, source]
            unique_polygons = [polygons[key] for key in sorted(polygons)]
            for i, first in enumerate(unique_polygons):
                for second in unique_polygons[i+1:]:
                    overlap = _convex_overlap(list(first[0]), list(second[0]))
                    area_threshold = _overlap_area_threshold(first[0], second[0], tolerance)
                    if overlap > area_threshold:
                        parent_id = (parent_element_ids or {}).get(parent_key)
                        raise RuntimeError(f"Overlapping {self.phase_name} history regions for parent "
                                           f"{parent_id} with nodes {parent_key} at ({node.X}, {node.Y}), "
                                           f"slot {slot}, time {time}: area={overlap:.17g}, "
                                           f"threshold={area_threshold:.17g}, "
                                           f"first_polygon={first[0]}, second_polygon={second[0]}; "
                                           f"{self._general_overlap_provenance(slot, parent_key, parent_element_ids, (first[0], second[0]))}")
            groups.append((parent_key, source, unique_polygons))
        for i, first in enumerate(groups):
            for second in groups[i+1:]:
                if any(_convex_overlap(list(a[0]), list(b[0])) > _overlap_area_threshold(a[0], b[0], tolerance)
                       for a in first[2] for b in second[2]):
                    raise RuntimeError(f"Overlapping {self.phase_name} history regions at ({node.X}, {node.Y}), time {time}")
        weighted = []
        for parent_key, source, group in groups:
            area = math.fsum(area for _, _, areas in group for area in areas)
            parent = group[0][1]
            basis = self.gap_basis_settings if source == "gap" else None
            # Preserve a constant field exactly outside its parent element.
            value = (list(parent[0][3]) if all(item[3] == parent[0][3] for item in parent[1:]) else
                     _sample_parent(parent, node.X, node.Y, basis))
            weighted.append((parent_key, area, value))
        total = math.fsum(item[1] for item in weighted)
        for parent_key, _, _ in weighted:
            warn_parent(parent_key, used_supports)
        velocities = [item[2] for item in weighted]
        velocity = (list(velocities[0]) if all(value == velocities[0] for value in velocities[1:]) else
                    [math.fsum(area*value[d] for _, area, value in weighted)/total for d in range(3)])
        if diagnostic_records is not None and (len(weighted) > 1 or expanded_search):
            jump = max((math.dist(first, second) for i, first in enumerate(velocities)
                        for second in velocities[i+1:]), default=0.0)
            record = {"node_id": node.Id, "point": (node.X, node.Y), "slot": slot, "time": time,
                "parents": [{"parent_id": (parent_element_ids or {}).get(key), "parent_node_ids": key,
                             "weight": area/total} for key, area, _ in weighted], "max_velocity_jump": jump}
            if expanded_search:
                record.update(method="destination_overlap", overlap_area=total)
            diagnostic_records.append(record)
        return velocity, "gap" if not expanded_search and nearest <= tolerance else "extrapolation"

    def sample(self, slot, time, x, y, tolerance=1e-10):
        if slot not in (1, 2) or self.slots[slot] is None:
            raise RuntimeError(f"Missing {self.phase_name} history in slot {slot}")
        recorded_time, cells = self.slots[slot]
        if not math.isclose(recorded_time, time, rel_tol=1e-12, abs_tol=1e-12):
            raise RuntimeError(f"{self.phase_name} history time mismatch: {time} versus {recorded_time}")
        candidates = []
        for polygon, parent, source in self._index(cells).candidates(
                x, y, tolerance, search_widths=_MAX_HISTORY_SEARCH_WIDTHS):
            distance = _distance_to_polygon(polygon, x, y, tolerance * tolerance)
            h = min(math.hypot(parent[(i + 1) % 4][1] - parent[i][1],
                               parent[(i + 1) % 4][2] - parent[i][2]) for i in range(4))
            if distance <= _MAX_HISTORY_SEARCH_WIDTHS*h + tolerance:
                parent_polygon = tuple((node[1], node[2]) for node in parent)
                parent_distance = _distance_to_polygon(parent_polygon, x, y, tolerance * tolerance)
                # Physical gap support may contain a point outside its Q1
                # parent; only the parent determines interpolation versus
                # extrapolation. Prefer a containing parent when available.
                extrapolates = parent_distance > tolerance
                candidates.append((extrapolates, distance, tuple(node[0] for node in parent), source,
                                   _sample_parent(parent, x, y, self.gap_basis_settings if source == "gap" else None), h))
        if not candidates:
            raise RuntimeError(f"No same-phase history for {self.phase_name}, slot {slot}, "
                               f"time {time}, point ({x}, {y}) within ten fluid cell widths")
        candidates.sort(key=lambda candidate: (candidate[0], candidate[1], candidate[2]))
        nearest = candidates[0]
        for candidate in candidates[1:]:
            if candidate[0] != nearest[0] or candidate[1] > nearest[1] + tolerance:
                break
            if max(abs(a - b) for a, b in zip(candidate[4], nearest[4])) > tolerance:
                raise RuntimeError(f"Ambiguous {self.phase_name} history at ({x}, {y}), time {time}")
        _warn_distant_history(self.phase_name, slot, time, x, y, nearest[1], nearest[5])
        return nearest[4], nearest[3] if not nearest[0] and nearest[1] <= tolerance else "extrapolation"


def _make_current_phase_velocity_sampler_python(water_history, air_history, tolerance=1e-10):
    """Sample captured physical phase support for level-set convection.

    At an internal seam the extension has two traces; use their arithmetic
    mean, counting each parent only once. The transport process separately
    averages the water and air values on the physical interface.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be finite and positive")
    histories = (water_history, air_history)
    if any(history.slots[0] is None for history in histories):
        raise ValueError("Capture both phase fields before constructing a velocity sampler")
    if not math.isclose(water_history.slots[0][0], air_history.slots[0][0], rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError("Water and air velocity snapshots must have the same time")
    indices = tuple(history._index(history.slots[0][1]) for history in histories)

    def sample(x, y, phase):
        if phase not in (0, 1) or not math.isfinite(x) or not math.isfinite(y):
            raise ValueError("Expected a finite point and phase 0 (water) or 1 (air)")
        parents = {}
        for polygon, parent, source in indices[phase].candidates(x, y, tolerance):
            if indices[phase].contains(polygon, x, y, tolerance):
                key = tuple(node[0] for node in parent)
                parents[key] = (parent, source)
        if not parents:
            raise RuntimeError(f"No physical {histories[phase].phase_name} velocity support at ({x}, {y})")
        values = [_sample_parent(parent, x, y, histories[phase].gap_basis_settings if source == "gap" else None)
                  for parent, source in parents.values()]
        return [sum(value[d] for value in values) / len(values) for d in range(3)]

    return sample



def make_current_phase_velocity_sampler(water_history, air_history, tolerance=1e-10,
                                        regularize_water=False, max_transport_distance=1.0):
    """Sample captured Q1 phase fields using the C++ physical-support index.

    The captured phase data remain immutable for the lifetime of this sampler.
    The attached batch method is used by level-set transport; individual point
    sampling is retained for interface extensions and predictor coupling.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be finite and positive")
    histories = (water_history, air_history)
    if any(history.slots[0] is None for history in histories):
        raise ValueError("Capture both phase fields before constructing a velocity sampler")
    if not math.isclose(water_history.slots[0][0], air_history.slots[0][0], rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError("Water and air velocity snapshots must have the same time")
    samplers = tuple(CFD.TwoFluidPhaseVelocitySampler(history.slots[0][1], history.phase_name, tolerance)
                     for history in histories)
    for sampler, history in zip(samplers, histories):
        if history.gap_basis_settings is not None:
            sampler.SetGapBasisRegularization(True, *history.gap_basis_settings)
    if regularize_water:
        samplers[0].SetTransportRegularization(True, max_transport_distance)

    def sample(x, y, phase):
        if phase not in (0, 1) or not math.isfinite(x) or not math.isfinite(y):
            raise ValueError("Expected a finite point and phase 0 (water) or 1 (air)")
        return samplers[phase].Sample(x, y)

    def sample_nodes(part, interface_tolerance):
        return CFD.TwoFluidPhaseVelocitySampler.SampleNodes(part, *samplers, interface_tolerance)

    sample.sample_nodes = sample_nodes
    sample.water_cpp_sampler = samplers[0]
    return sample

def transfer_physical_velocity_histories(histories, phase_nodes, time, dt, required_slots, tolerance=1e-10, *,
                                         general_transfer_options=None, historical_times=None):
    """Transfer the previous physical velocity at each current phase node.

    At a material interface both physical traces are averaged. With general
    geometry, a missing physical trace can use the target phase's validated
    historical support. All samples are prepared before modifying any nodal
    history.
    """
    if (len(histories) != 2 or len(phase_nodes) != 2 or not math.isfinite(time)
            or not math.isfinite(dt) or dt <= 0.0 or not math.isfinite(tolerance) or tolerance <= 0.0):
        raise ValueError("Expected two phase histories, finite time and positive dt and tolerance")
    for slot in required_slots:
        if slot not in (1, 2):
            raise ValueError("History slot must be 1 or 2")
        for history in histories:
            snapshot = history.slots[slot]
            history_time = historical_times[slot] if historical_times is not None else time - slot * dt
            if snapshot is None or not math.isclose(snapshot[0], history_time, rel_tol=1e-12, abs_tol=1e-12):
                raise RuntimeError(f"Missing {history.phase_name} physical velocity at time {history_time}")

    values = []
    counts = {"same_phase": 0, "other_phase": 0, "interface": 0}
    general_records = []
    for target_phase, nodes in enumerate(phase_nodes):
        for node in nodes:
            for slot in required_slots:
                history_time = historical_times[slot] if historical_times is not None else time - slot * dt
                phase_values = []
                for history in histories:
                    parents = {}
                    cells = history.slots[slot][1]
                    for polygon, parent, source in history._index(cells).candidates(node.X, node.Y, tolerance):
                        if _distance_to_polygon(polygon, node.X, node.Y, tolerance * tolerance) <= tolerance:
                            parents[tuple(item[0] for item in parent)] = (parent, source)
                    if parents:
                        samples = [_sample_parent(parent, node.X, node.Y,
                                   history.gap_basis_settings if source == "gap" else None)
                                   for parent, source in parents.values()]
                        phase_values.append([sum(sample[d] for sample in samples) / len(samples)
                                             for d in range(3)])
                    else:
                        phase_values.append(None)
                available = [value for value in phase_values if value is not None]
                if not available:
                    if general_transfer_options is not None:
                        options = general_transfer_options[target_phase]
                        value, _ = histories[target_phase].sample_general(
                            slot, history_time, node, options["destination_regions"].get(node.Id, ()),
                            tolerance, parent_element_ids=options["parent_element_ids"],
                            diagnostic_records=general_records)
                        counts["same_phase"] += 1
                        values.append((node, slot, value))
                        continue
                    raise RuntimeError(f"No previous physical velocity for node {node.Id}, phase "
                                       f"{histories[target_phase].phase_name}, time {history_time}, "
                                       f"point ({node.X}, {node.Y})")
                source = "interface" if len(available) == 2 else (
                    "same_phase" if phase_values[target_phase] is not None else "other_phase")
                counts[source] += 1
                values.append((node, slot, [sum(value[d] for value in available) / len(available)
                                             for d in range(3)]))
    for node, slot, velocity in values:
        node.SetSolutionStepValue(KM.VELOCITY, slot, velocity)
    if general_transfer_options is not None:
        counts["weighted_transfers"] = general_records
    return counts


def transfer_phase_histories(history, nodes, time, dt, required_slots, valid_slots, *,
                             destination_regions=None, parent_element_ids=None,
                             homogeneous_fixed_velocity=False, accepted_p1_sampler=None, historical_times=None):
    """Fill missing same-phase velocity slots atomically; return source counts."""
    if not math.isfinite(time) or not math.isfinite(dt) or dt <= 0.0:
        raise ValueError("History transfer requires finite time and positive dt")
    values, counts = {}, {"existing": 0, "bulk": 0, "gap": 0, "extrapolation": 0}
    if accepted_p1_sampler is not None:
        counts["accepted_p1_harmonic"] = 0
    if homogeneous_fixed_velocity:
        counts["prescribed"] = 0
    weighted_records = []
    for node in nodes:
        for slot in required_slots:
            if slot not in (1, 2):
                raise ValueError("History slot must be 1 or 2")
            fixed = (node.IsFixed(KM.VELOCITY_X), node.IsFixed(KM.VELOCITY_Y)) if homogeneous_fixed_velocity else (False, False)
            if all(fixed):
                values[node.Id, slot] = [0.0, 0.0, 0.0]
                counts["prescribed"] += 1
                continue
            if node.Id in valid_slots[slot]:
                if any(fixed):
                    velocity = list(node.GetSolutionStepValue(KM.VELOCITY, slot))
                    for d in range(2):
                        if fixed[d]:
                            velocity[d] = 0.0
                    values[node.Id, slot] = velocity
                counts["existing"] += 1
                continue
            try:
                history_time = historical_times[slot] if historical_times is not None else time - slot * dt
                if accepted_p1_sampler is not None:
                    velocity = history.exact_nodal_value(slot, history_time, node)
                    source = "existing"
                    if velocity is None:
                        velocity = accepted_p1_sampler(slot, history_time, node)
                        source = "accepted_p1_harmonic"
                        weighted_records.append({"method": source, "node_id": node.Id,
                                                 "point": (node.X, node.Y), "slot": slot,
                                                 "time": history_time, "velocity": list(velocity)})
                else:
                    velocity, source = (history.sample_general(slot, history_time, node, destination_regions.get(node.Id, ()),
                                                           parent_element_ids=parent_element_ids,
                                                           diagnostic_records=weighted_records)
                                    if destination_regions is not None else
                                    history.sample(slot, history_time, node.X, node.Y))
            except RuntimeError as exc:
                raise RuntimeError(f"Cannot transfer node {node.Id}, phase {history.phase_name}, slot {slot}: {exc}") from exc
            for d in range(2):
                if fixed[d]:
                    velocity[d] = 0.0
            values[node.Id, slot] = velocity
            counts[source] += 1
    for node in nodes:
        for slot in required_slots:
            if (node.Id, slot) in values:
                node.SetSolutionStepValue(KM.VELOCITY, slot, values[node.Id, slot])
    if destination_regions is not None or accepted_p1_sampler is not None:
        counts["weighted_transfers"] = weighted_records
    return counts
