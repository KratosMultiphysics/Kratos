"""Conservative intersection of a P1 water region and Cartesian Q1 cells.

The returned polygons are geometry only: no parent extension or connectors
are implied. They are not yet a Gap-SBM assembly domain.
"""
import bisect
import math
from collections import deque

import KratosMultiphysics as KM
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_transport_diagnostics import _clip

_MAX_PARENT_EXTENSION = 10.0


def _area(polygon):
    if len(polygon) < 3:
        return 0.0
    origin = polygon[0]
    return abs(sum((a[0]-origin[0])*(b[1]-origin[1])-(a[1]-origin[1])*(b[0]-origin[0])
                   for a, b in zip(polygon[1:-1], polygon[2:]))) / 2.0


def _convex_overlap(first, second):
    """Return the positive intersection area of two convex polygons."""
    origin = second[0]
    signed = sum((a[0]-origin[0])*(b[1]-origin[1])-(a[1]-origin[1])*(b[0]-origin[0])
                 for a, b in zip(second[1:-1], second[2:]))
    orientation = 1.0 if signed >= 0.0 else -1.0
    result = list(first)
    for edge_a, edge_b in zip(second, second[1:] + second[:1]):
        if not result:
            break
        def side(point):
            return orientation*((edge_b[0]-edge_a[0])*(point[1]-edge_a[1])-
                                (edge_b[1]-edge_a[1])*(point[0]-edge_a[0]))
        clipped = []
        for a, b in zip(result, result[1:] + result[:1]):
            da, db = side(a), side(b)
            if da >= 0.0:
                clipped.append(a)
            if (da < 0.0 < db) or (db < 0.0 < da):
                fraction = da/(da-db)
                clipped.append((a[0]+fraction*(b[0]-a[0]), a[1]+fraction*(b[1]-a[1])))
        result = clipped
    return _area(result)


def _clip_axis(polygon, axis, value, keep_greater):
    """Clip a convex polygon against one axis-aligned half-plane."""
    if not polygon:
        return []
    result = []
    for a, b in zip(polygon, polygon[1:] + polygon[:1]):
        da = (a[axis]-value) * (1.0 if keep_greater else -1.0)
        db = (b[axis]-value) * (1.0 if keep_greater else -1.0)
        if da >= 0.0:
            result.append(a)
        if (da < 0.0 < db) or (db < 0.0 < da):
            fraction = da/(da-db)
            point = [a[0]+fraction*(b[0]-a[0]), a[1]+fraction*(b[1]-a[1])]
            point[axis] = value
            result.append(tuple(point))
    return result


def _remove_duplicate_vertices(polygon):
    result = []
    for point in polygon:
        if not result or point != result[-1]:
            result.append(point)
    if len(result) > 1 and result[0] == result[-1]:
        result.pop()
    return result


def build_water_overlay(fluid_patch, level_set_part, tolerance=1e-10, *, use_cpp=True, positive_phase=False):
    """Return negative P1 polygons per Q1 cell and independently checked areas.

    Both model parts must cover the same rectangular domain; the fluid patch
    must be a complete Cartesian Q1 grid. Input geometry is never modified.
    Positive-area slivers are retained, rather than removed by a size cutoff.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("Overlay tolerance must be finite and positive")
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    if use_cpp and hasattr(CFD, "BuildGeneralContourWaterOverlay"):
        try:
            pieces, water, air, areas, total, tank, snapped, area_change = CFD.BuildGeneralContourWaterOverlay(
                fluid_patch, level_set_part, tolerance, positive_phase)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        if snapped:
            KM.Logger.PrintWarning("GeneralLevelSetOverlay",
                f"Classified {snapped} machine-roundoff DISTANCE values as zero; "
                f"water-area change={area_change:+.6g}. Nodal DISTANCE is unchanged.")
        return {"pieces": pieces, "water_areas": water, "air_areas": air, "cell_areas": areas,
                "water_area": total, "tank_area": tank, "roundoff_zero_nodes": snapped,
                "roundoff_area_change": area_change}
    cells = list(fluid_patch.Elements)
    triangles = list(level_set_part.Elements)
    if not cells or not triangles:
        raise ValueError("Overlay requires fluid cells and level-set triangles")
    xs = sorted({node.X for cell in cells for node in cell.GetGeometry()})
    ys = sorted({node.Y for cell in cells for node in cell.GetGeometry()})
    if len(xs) < 2 or len(ys) < 2:
        raise ValueError("Fluid patch must span a Cartesian grid")
    x_indices, y_indices = {x: i for i, x in enumerate(xs)}, {y: i for i, y in enumerate(ys)}
    grid = {}
    pieces = {}
    areas = {}
    covered_areas = {}
    covered_pieces = {}
    air_areas = {}
    for cell in cells:
        nodes = list(cell.GetGeometry())
        if len(nodes) != 4:
            raise ValueError("Fluid overlay requires Q1 quadrilateral cells")
        x0, x1 = min(n.X for n in nodes), max(n.X for n in nodes)
        y0, y1 = min(n.Y for n in nodes), max(n.Y for n in nodes)
        i, j = x_indices[x0], y_indices[y0]
        if (x0 == x1 or y0 == y1 or x_indices[x1] != i+1 or y_indices[y1] != j+1 or
                {(n.X, n.Y) for n in nodes} != {(x0, y0), (x1, y0), (x1, y1), (x0, y1)} or
                (i, j) in grid):
            raise ValueError(f"Fluid cell {cell.Id} is not a unique Cartesian Q1 cell")
        grid[i, j] = cell.Id
        pieces[cell.Id] = []
        areas[cell.Id] = (x1-x0)*(y1-y0)
        covered_areas[cell.Id] = 0.0
        covered_pieces[cell.Id] = []
        air_areas[cell.Id] = 0.0
    if len(grid) != (len(xs)-1)*(len(ys)-1):
        raise ValueError("Fluid patch must form a complete Cartesian grid")
    independent_area = 0.0
    raw_water_area = 0.0
    snapped_nodes = set()
    for triangle in triangles:
        nodes = list(triangle.GetGeometry())
        if len(nodes) != 3:
            raise ValueError("Level-set overlay requires P1 triangles")
        raw_vertices = [(n.X, n.Y, (-1.0 if positive_phase else 1.0)*n.GetSolutionStepValue(KM.DISTANCE)) for n in nodes]
        if not all(math.isfinite(value) for vertex in raw_vertices for value in vertex):
            raise ValueError("Level-set coordinates and distances must be finite")
        raw_water_area += _area([(x, y) for x, y, _ in _clip(raw_vertices, True)])
        vertices = []
        for node, (x, y, phi) in zip(nodes, raw_vertices):
            # Resolve only machine-roundoff zeroes. This also matches the
            # zero-node interpretation used by the contour extractor.
            roundoff = 16.0*math.ulp(max(abs(x), abs(y), abs(phi), 1.0))
            if 0.0 < abs(phi) <= roundoff:
                snapped_nodes.add(node.Id)
                phi = 0.0
            vertices.append((x, y, phi))
        if all(v[2] == 0.0 for v in vertices):
            raise ValueError(f"Ambiguous zero-distance triangle {triangle.Id}")
        whole = [(x, y) for x, y, _ in vertices]
        if _area(whole) == 0.0:
            raise ValueError(f"Degenerate level-set triangle {triangle.Id}")
        water = _remove_duplicate_vertices([(x, y) for x, y, _ in _clip(vertices, True)])
        air = _remove_duplicate_vertices([(x, y) for x, y, _ in _clip(vertices, False)])
        independent_area += _area(water)
        xmin, xmax = min(p[0] for p in whole), max(p[0] for p in whole)
        ymin, ymax = min(p[1] for p in whole), max(p[1] for p in whole)
        if xmin < xs[0]-tolerance or xmax > xs[-1]+tolerance or ymin < ys[0]-tolerance or ymax > ys[-1]+tolerance:
            raise ValueError(f"Level-set triangle {triangle.Id} extends outside the fluid patch")
        first_x = max(0, bisect.bisect_right(xs, xmin)-1)
        last_x = min(len(xs)-2, bisect.bisect_left(xs, xmax))
        first_y = max(0, bisect.bisect_right(ys, ymin)-1)
        last_y = min(len(ys)-2, bisect.bisect_left(ys, ymax))
        for i in range(first_x, last_x+1):
            for j in range(first_y, last_y+1):
                polygon = water
                air_polygon = air
                coverage = whole
                for axis, value, greater in ((0, xs[i], True), (0, xs[i+1], False),
                                             (1, ys[j], True), (1, ys[j+1], False)):
                    polygon = _clip_axis(polygon, axis, value, greater)
                    air_polygon = _clip_axis(air_polygon, axis, value, greater)
                    coverage = _clip_axis(coverage, axis, value, greater)
                polygon = _remove_duplicate_vertices(polygon)
                if len(coverage) >= 3:
                    coverage_area = _area(coverage)
                    if coverage_area > 0.0:
                        covered_areas[grid[i, j]] += coverage_area
                        covered_pieces[grid[i, j]].append(coverage)
                if len(polygon) >= 3 and _area(polygon) > 0.0:
                    pieces[grid[i, j]].append(tuple(polygon))
                if len(air_polygon) >= 3:
                    air_areas[grid[i, j]] += _area(air_polygon)
    water_areas = {cell_id: sum(_area(polygon) for polygon in polygons)
                   for cell_id, polygons in pieces.items()}
    tank_area = (xs[-1]-xs[0])*(ys[-1]-ys[0])
    for cell_id, area in water_areas.items():
        area_tolerance = max(1e-12*areas[cell_id], 100*tolerance*tolerance)
        polygons = covered_pieces[cell_id]
        for i, first in enumerate(polygons):
            for second in polygons[i+1:]:
                if _convex_overlap(first, second) > area_tolerance:
                    raise ValueError(f"Overlapping level-set triangles in fluid cell {cell_id}")
        if area > areas[cell_id] + area_tolerance:
            raise ValueError(f"Overlapping level-set triangles in fluid cell {cell_id}")
        if abs(covered_areas[cell_id]-areas[cell_id]) > area_tolerance:
            raise ValueError(f"Level-set mesh does not cover fluid cell {cell_id} exactly")
    if abs(sum(water_areas.values())-independent_area) > max(1e-12*tank_area, 100*tolerance*tolerance):
        raise ValueError("Overlay does not cover the independent negative level-set area")
    snap_area_change = independent_area-raw_water_area
    if snapped_nodes:
        KM.Logger.PrintWarning("GeneralLevelSetOverlay",
            f"Classified {len(snapped_nodes)} machine-roundoff DISTANCE values as zero; "
            f"water-area change={snap_area_change:+.6g}. Nodal DISTANCE is unchanged.")
    return {"pieces": pieces, "water_areas": water_areas, "air_areas": air_areas, "cell_areas": areas,
            "water_area": independent_area, "tank_area": tank_area,
            "roundoff_zero_nodes": len(snapped_nodes), "roundoff_area_change": snap_area_change}


def _shared_edge(first, second, tolerance):
    """Return positive-length shared polygon-edge intervals."""
    result = []
    for a, b in zip(first, first[1:] + first[:1]):
        dx, dy = b[0]-a[0], b[1]-a[1]
        length = math.hypot(dx, dy)
        if length == 0.0:
            continue
        for c, d in zip(second, second[1:] + second[:1]):
            # Topological adjacency must not use the much larger contour
            # tolerance: it would remove genuine short edges or join distinct
            # sides of a thin air gap. Allow only coordinate roundoff.
            scale = max(1.0, *(abs(value) for point in (a, b, c, d) for value in point))
            roundoff = min(tolerance, 16.0*math.ulp(scale))
            if (abs(dx*(c[1]-a[1])-dy*(c[0]-a[0])) > roundoff*length or
                    abs(dx*(d[1]-a[1])-dy*(d[0]-a[0])) > roundoff*length):
                continue
            tc = ((c[0]-a[0])*dx+(c[1]-a[1])*dy)/(length*length)
            td = ((d[0]-a[0])*dx+(d[1]-a[1])*dy)/(length*length)
            lo, hi = max(0.0, min(tc, td)), min(1.0, max(tc, td))
            if (hi-lo)*length > roundoff:
                result.append(((a[0]+lo*dx, a[1]+lo*dy), (a[0]+hi*dx, a[1]+hi*dy)))
    return result


def assign_water_parents(fluid_patch, overlay, tolerance=1e-10, *, use_cpp=True):
    """Assign connected water pieces to nearby complete Q1 parents.

    Connectivity requires a shared positive-length edge. A donor must lie
    within ten donor-cell widths and touch each tank wall touched by the
    piece. Failure is explicit; this does not create solver entities.
    """
    cells = {element.Id: element for element in fluid_patch.Elements}
    if set(cells) != set(overlay["pieces"]):
        raise ValueError("Overlay does not correspond to this fluid patch")
    nodes = list(fluid_patch.Nodes)
    xmin, xmax = min(n.X for n in nodes), max(n.X for n in nodes)
    ymin, ymax = min(n.Y for n in nodes), max(n.Y for n in nodes)
    bounds, scale = {}, {}
    for cell_id, cell in cells.items():
        geometry = list(cell.GetGeometry())
        x0, x1 = min(n.X for n in geometry), max(n.X for n in geometry)
        y0, y1 = min(n.Y for n in geometry), max(n.Y for n in geometry)
        bounds[cell_id] = (x0, x1, y0, y1)
        scale[cell_id] = max(x1-x0, y1-y0)
    entries = [(cell_id, polygon) for cell_id, polygons in overlay["pieces"].items() for polygon in polygons]
    neighbors = [[] for _ in entries]
    shared_edges = []
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    if use_cpp and hasattr(CFD, "FindGeneralContourSharedEdges"):
        try:
            records = CFD.FindGeneralContourSharedEdges(fluid_patch, entries, tolerance)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        for i, j, edge in records:
            if not neighbors[i] or neighbors[i][-1] != j:
                neighbors[i].append(j)
                neighbors[j].append(i)
            shared_edges.append((i, j, tuple(tuple(point) for point in edge)))
    else:
        for i, (first_id, first) in enumerate(entries):
            a = bounds[first_id]
            for j in range(i+1, len(entries)):
                second_id, second = entries[j]
                b = bounds[second_id]
                if a[1] < b[0]-tolerance or b[1] < a[0]-tolerance or a[3] < b[2]-tolerance or b[3] < a[2]-tolerance:
                    continue
                edges = _shared_edge(first, second, tolerance)
                if edges:
                    neighbors[i].append(j)
                    neighbors[j].append(i)
                    shared_edges.extend((i, j, edge) for edge in edges)
    if use_cpp and hasattr(CFD, "AssignGeneralContourWaterParents"):
        try:
            assigned = CFD.AssignGeneralContourWaterParents(fluid_patch, entries, overlay["air_areas"],
                                                            shared_edges, tolerance)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        return {"pieces": entries, "parents": dict(enumerate(assigned)), "shared_edges": shared_edges,
                "bulk_cells": {cell_id for cell_id in cells if overlay["air_areas"][cell_id] == 0.0}}
    roots = {i: cell_id for i, (cell_id, _) in enumerate(entries) if overlay["air_areas"][cell_id] == 0.0}
    if not roots:
        raise ValueError("No complete water parent cells; refine the fluid mesh")
    owners = {}
    for start, (cell_id, polygon) in enumerate(entries):
        if start in roots:
            owners[start] = roots[start]
            continue
        center = (sum(p[0] for p in polygon)/len(polygon), sum(p[1] for p in polygon)/len(polygon))
        walls = {wall for wall, axis, value in (("left", 0, xmin), ("right", 0, xmax),
                                                ("bottom", 1, ymin), ("top", 1, ymax))
                 if any(abs(p[axis]-value) <= tolerance for p in polygon)}
        visited, queue, candidates = {start}, deque([start]), set()
        while queue:
            index = queue.popleft()
            if index in roots:
                candidate = roots[index]
                x0, x1, y0, y1 = bounds[candidate]
                available = {wall for wall, coordinate, value in (("left", x0, xmin), ("right", x1, xmax),
                                                                   ("bottom", y0, ymin), ("top", y1, ymax))
                             if abs(coordinate-value) <= tolerance}
                def distance_to_parent(point):
                    return math.hypot(max(x0-point[0], 0.0, point[0]-x1),
                                      max(y0-point[1], 0.0, point[1]-y1))
                if (walls <= available and
                        max(distance_to_parent(point) for point in polygon) <= _MAX_PARENT_EXTENSION*scale[candidate]+tolerance):
                    candidates.add(candidate)
            for neighbor in neighbors[index]:
                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
        if not candidates:
            raise ValueError(f"No connected water parent within {_MAX_PARENT_EXTENSION:g} cell widths for piece at {center}; refine the mesh")
        def parent_distance(candidate):
            x0, x1, y0, y1 = bounds[candidate]
            def distance(point):
                return math.hypot(max(x0-point[0], 0.0, point[0]-x1),
                                  max(y0-point[1], 0.0, point[1]-y1))
            return max(distance(point) for point in polygon), distance(center), candidate
        owners[start] = min(candidates, key=parent_distance)
    return {"pieces": entries, "parents": owners, "shared_edges": shared_edges,
            "bulk_cells": {cell_id for cell_id in cells if overlay["air_areas"][cell_id] == 0.0}}


def water_parent_connectors(ownership, tolerance=1e-10, *, use_cpp=True):
    """Return shared edges between different parents, oriented first to second.

    Output is geometric metadata and must still be verified/materialized by
    the solver. Adjacent pieces with the same parent need no connector.
    """
    pieces, parents = ownership["pieces"], ownership["parents"]
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    if use_cpp and hasattr(CFD, "FindGeneralContourConnectors"):
        try:
            values = CFD.FindGeneralContourConnectors(pieces, [parents[i] for i in range(len(pieces))],
                                                       ownership["shared_edges"], ownership.get("bulk_cells", set()), tolerance)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        return [(first, second, tuple(a), tuple(b)) for first, second, a, b in values]
    connectors = []
    for first, second, (a, b) in ownership["shared_edges"]:
        parent_a, parent_b = parents[first], parents[second]
        if parent_a == parent_b:
            continue
        bulk_cells = ownership.get("bulk_cells", set())
        if pieces[first][0] in bulk_cells and pieces[second][0] in bulk_cells:
            # Standard conforming bulk assembly already couples these cells.
            continue
        polygon_a, polygon_b = pieces[first][1], pieces[second][1]
        center_a = tuple(sum(p[d] for p in polygon_a)/len(polygon_a) for d in range(2))
        center_b = tuple(sum(p[d] for p in polygon_b)/len(polygon_b) for d in range(2))
        dx, dy = b[0]-a[0], b[1]-a[1]
        orientation = dy*(center_b[0]-center_a[0])-dx*(center_b[1]-center_a[1])
        scale = max(1.0, *(abs(value) for point in (a, b, center_a, center_b) for value in point))
        roundoff = min(tolerance, 16.0*math.ulp(scale))
        if abs(orientation) <= roundoff*math.hypot(dx, dy):
            raise ValueError(f"Cannot orient connector at {a} to {b}")
        connectors.append((parent_a, parent_b, a if orientation > 0.0 else b,
                           b if orientation > 0.0 else a))
    return connectors


def water_physical_segments(contour, ownership, tolerance=1e-10, *, use_cpp=True):
    """Partition the physical contour by its water parent, normal water-to-air.

    The contour is oriented left-to-right with water on its right; the
    returned segment orientation is reversed for right-hand outward normals.
    """
    pieces, parents = ownership["pieces"], ownership["parents"]
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    if use_cpp and hasattr(CFD, "FindGeneralContourPhysicalSegments"):
        try:
            values = CFD.FindGeneralContourPhysicalSegments(contour, pieces,
                                                             [parents[i] for i in range(len(pieces))], tolerance)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        return [(parent, tuple(a), tuple(b)) for parent, a, b in values]
    result = []
    for a, b in zip(contour, contour[1:]):
        dx, dy = b[0]-a[0], b[1]-a[1]
        length = math.hypot(dx, dy)
        if length <= tolerance:
            raise ValueError("General physical interface contains a degenerate segment")
        intervals = []
        for index, (_, polygon) in enumerate(pieces):
            for c, d in zip(polygon, polygon[1:] + polygon[:1]):
                if (abs(dx*(c[1]-a[1])-dy*(c[0]-a[0])) > tolerance*length or
                        abs(dx*(d[1]-a[1])-dy*(d[0]-a[0])) > tolerance*length):
                    continue
                tc = ((c[0]-a[0])*dx+(c[1]-a[1])*dy)/(length*length)
                td = ((d[0]-a[0])*dx+(d[1]-a[1])*dy)/(length*length)
                lo, hi = max(0., min(tc, td)), min(1., max(tc, td))
                if (hi-lo)*length > tolerance:
                    intervals.append((lo, hi, parents[index]))
        intervals.sort()
        # Clipping at a zero-valued vertex can expose several coincident
        # edges of the same parent field. Their union is one physical trace;
        # integrating each edge would count the boundary more than once.
        merged = []
        for lo, hi, parent_id in intervals:
            if merged and lo <= merged[-1][1] and parent_id == merged[-1][2]:
                previous = merged[-1]
                merged[-1] = (previous[0], max(previous[1], hi), parent_id)
            else:
                merged.append((lo, hi, parent_id))
        covered = 0.0
        for index, (lo, hi, parent_id) in enumerate(merged):
            if (lo-covered)*length > tolerance:
                raise ValueError(f"Uncovered physical water interface near {a}")
            if (covered-lo)*length > tolerance:
                raise ValueError(f"Overlapping water support at physical interface near {a}")
            # Gaps or overlaps no larger than the geometric tolerance are
            # closed at the common endpoint so integration remains a
            # partition, not a double-counted interval.
            lo = covered
            if index == len(merged)-1 and (1.0-hi)*length <= tolerance:
                hi = 1.0
            start = (a[0]+lo*dx, a[1]+lo*dy)
            end = (a[0]+hi*dx, a[1]+hi*dy)
            if hi > lo:
                result.append((parent_id, end, start))
            covered = max(covered, hi)
        if (1.0-covered)*length > tolerance:
            raise ValueError(f"Uncovered physical water interface near {b}")
    return result


def _prepare_water_gap_triangles(fluid_patch, overlay, ownership, tolerance, use_cpp=True):
    """Validate and triangulate water pieces; retain the Python reference."""
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    pieces, parents = ownership["pieces"], ownership["parents"]
    if len(parents) != len(pieces) or any(i not in parents for i in range(len(pieces))):
        raise ValueError("Every overlay piece requires a water parent")
    if use_cpp and hasattr(CFD, "PrepareGeneralContourGapTriangles"):
        try:
            values = CFD.PrepareGeneralContourGapTriangles(fluid_patch, pieces,
                [parents[i] for i in range(len(pieces))], overlay["air_areas"], tolerance)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        return [(parent, tuple(tuple(point) for point in triangle)) for parent, triangle in values]
    triangles = []
    for index, (cell_id, polygon) in enumerate(pieces):
        parent_id = parents[index]
        if (parent_id not in overlay["air_areas"] or overlay["air_areas"][parent_id] != 0.0 or
                not fluid_patch.HasElement(parent_id)):
            raise ValueError(f"Piece {index} has no complete water parent")
        # Complete cells are already represented by their bulk element.
        if overlay["air_areas"][cell_id] == 0.0:
            if parent_id != cell_id:
                raise ValueError(f"Complete water cell {cell_id} must own its bulk pieces")
            continue
        vertices = list(polygon)
        if len(vertices) < 3:
            raise ValueError(f"Gap piece {index} has fewer than three vertices")
        parent_nodes = list(fluid_patch.GetElement(parent_id).GetGeometry())
        x0, x1 = min(n.X for n in parent_nodes), max(n.X for n in parent_nodes)
        y0, y1 = min(n.Y for n in parent_nodes), max(n.Y for n in parent_nodes)
        limit = _MAX_PARENT_EXTENSION*max(x1-x0, y1-y0)+tolerance
        if any(math.hypot(max(x0-x, 0.0, x-x1), max(y0-y, 0.0, y-y1)) > limit for x, y in vertices):
            raise ValueError(f"Gap piece {index} exceeds its parent extension bound")
        piece_area = _area(vertices)
        accumulated = 0.0
        for i in range(1, len(vertices)-1):
            a, b, c = vertices[0], vertices[i], vertices[i+1]
            determinant = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
            if determinant == 0.0:
                continue
            if determinant < 0.0:
                b, c = c, b
                determinant = -determinant
            accumulated += 0.5*determinant
            triangles.append((parent_id, (a, b, c)))
        if piece_area <= 0.0 or not math.isclose(accumulated, piece_area, rel_tol=1e-12, abs_tol=tolerance*tolerance):
            raise ValueError(f"Gap piece {index} cannot be triangulated without overlap")
    return triangles


def create_water_gap_elements(fluid_patch, destination, overlay, ownership, tolerance=1e-10):
    """Materialize gap triangles in a separate submodel part.

    This creates only volume integration elements. Connectors and physical
    interface validation must be completed before a fluid system uses them.
    """
    import KratosMultiphysics.FluidDynamicsApplication as CFD

    root = fluid_patch.GetRootModelPart()
    if destination.GetRootModelPart() != root or destination == root:
        raise ValueError("Gap destination must be a submodel part of the fluid root")
    if destination.NumberOfElements():
        raise ValueError("Gap destination must initially contain no elements")
    triangles = _prepare_water_gap_triangles(fluid_patch, overlay, ownership, tolerance)
    next_id = max((element.Id for element in root.Elements), default=0)+1
    # Construct all elements before inserting any, so a factory error does not
    # leave a partially populated destination.
    if hasattr(CFD, "CreateQSVMSGapTriangles"):
        elements = CFD.CreateQSVMSGapTriangles(fluid_patch, destination, next_id, triangles)
    else:
        elements = [CFD.CreateQSVMSGapTriangle(next_id+i, fluid_patch.GetElement(parent_id), triangle)
                    for i, (parent_id, triangle) in enumerate(triangles)]
        for element in elements:
            destination.AddElement(element)
    ownership["gap_triangles"] = triangles
    return elements


def create_water_gap_connectors(fluid_patch, destination, properties, ownership, tolerance=1e-10):
    """Materialize the oriented parent interfaces in a separate submodel part.

    The caller must validate coverage and weak coupling before using them in a
    fluid solve. Physical free-surface traction conditions are not created.
    """
    import KratosMultiphysics.FluidDynamicsApplication as CFD

    root = fluid_patch.GetRootModelPart()
    if destination.GetRootModelPart() != root or destination == root:
        raise ValueError("Connector destination must be a submodel part of the fluid root")
    if destination.NumberOfConditions():
        raise ValueError("Connector destination must initially contain no conditions")
    connectors = water_parent_connectors(ownership, tolerance)
    for first, second, a, b in connectors:
        if not fluid_patch.HasElement(first) or not fluid_patch.HasElement(second) or first == second:
            raise ValueError("Connector requires distinct water-patch parents")
        scale = max(1.0, *(abs(value) for point in (a, b) for value in point))
        if math.dist(a, b) <= min(tolerance, 16.0*math.ulp(scale)):
            raise ValueError("Connector has negligible length")
    next_id = max((condition.Id for condition in root.Conditions), default=0)+1
    ownership["connectors"] = connectors
    if hasattr(CFD, "CreateQSVMSGapConnectors"):
        records = [(first, second, (a, b)) for first, second, a, b in connectors]
        return CFD.CreateQSVMSGapConnectors(fluid_patch, destination, next_id, properties, records)
    return [CFD.CreateQSVMSGapConnector(destination, next_id+i, fluid_patch.GetElement(first),
                                        fluid_patch.GetElement(second), properties, (a, b))
            for i, (first, second, a, b) in enumerate(connectors)]


def assemble_water_overlay(fluid_patch, level_set_part, properties, name, tolerance=1e-10):
    """Build an isolated one-phase QSVMS computing part from the overlay.

    This assembles water bulk elements, gap triangles and parent connectors;
    it does not create a free-surface condition. The caller must verify
    material laws, boundary constraints and solution lifecycle separately.
    """
    root = fluid_patch.GetRootModelPart()
    if not name or root.HasSubModelPart(name):
        raise ValueError("Provide an unused computing submodel-part name")
    overlay = build_water_overlay(fluid_patch, level_set_part, tolerance)
    ownership = assign_water_parents(fluid_patch, overlay, tolerance)
    bulk_ids = sorted(cell_id for cell_id in ownership["bulk_cells"]
                      if overlay["water_areas"][cell_id] > 0.0)
    if not bulk_ids:
        raise ValueError("General-contour assembly requires complete water parents")
    computing = root.CreateSubModelPart(name)
    try:
        bulk = computing.CreateSubModelPart("WaterBulk")
        bulk.AddElements(bulk_ids)
        bulk.AddNodes(sorted({node.Id for element in bulk.Elements for node in element.GetGeometry()}))
        computing.AddElements(bulk_ids)
        gap = computing.CreateSubModelPart("GapVolumes")
        gap_elements = create_water_gap_elements(fluid_patch, gap, overlay, ownership, tolerance)
        connectors = computing.CreateSubModelPart("GapInterfaces")
        conditions = create_water_gap_connectors(fluid_patch, connectors, properties, ownership, tolerance)
        node_ids = sorted({node.Id for entity in (*bulk.Elements, *gap_elements, *conditions)
                           for node in entity.GetGeometry()})
        computing.AddNodes(node_ids)
        if any(node.IsFixed(KM.PRESSURE) for node in computing.Nodes):
            raise ValueError("One-phase free-surface assembly requires no fixed pressure DOF")
        return computing, overlay, ownership
    except Exception:
        for condition in list(computing.Conditions):
            root.RemoveConditionFromAllLevels(condition.Id)
        bulk_set = set(bulk_ids)
        for element in list(computing.Elements):
            if element.Id not in bulk_set:
                root.RemoveElementFromAllLevels(element.Id)
        root.RemoveSubModelPart(name)
        raise
