#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   License: BSD License (kratos/license.txt)
#
"""Extract general contours and construct P1 level-set meshes."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD


def remove_small_isolated_water(part, fluid_patch, tolerance, solids=(), contours_out=None, initial_contours=None,
                                remove_wall_attached=False, minimum_parent_water_fraction=0.7,
                                body_fitted=False, fluid_body_fitted=False,
                                remove_water=True, remove_enclosed_air=False, physical_overlay_out=None,
                                cleanup_area_factor=math.pi):
    """Remove eligible components with area below cleanup_area_factor*h_fluid**2.

    Wall-attached water also requires no qualifying component-specific parent.
    The local fluid-cell edge is its shortest edge; area changes are signed.
    """
    if (isinstance(cleanup_area_factor, bool) or not isinstance(cleanup_area_factor, (int, float)) or
            not math.isfinite(cleanup_area_factor) or cleanup_area_factor < 0.0):
        raise ValueError("cleanup_area_factor must be finite and nonnegative")
    if fluid_patch is None or fluid_patch.NumberOfElements() == 0:
        raise ValueError("Isolated-water cleanup requires a fluid patch")
    area_options = {} if cleanup_area_factor == math.pi else {"area_factor": cleanup_area_factor}
    latest = []
    def extract():
        contours = (extract_fixed_solid_contour_components(part, solids, tolerance) if solids else
                    extract_general_contour_components(part, tolerance))
        latest[:] = [list(chain) for chain in contour_components(contours)]
        return latest
    if initial_contours is None:
        initial = extract()
    else:
        latest[:] = [list(chain) for chain in contour_components(initial_contours)]
        initial = latest
    components, area_change = [], 0.0
    physical_overlay = None
    if remove_wall_attached and cleanup_area_factor > 0.0:
        if physical_overlay_out is None:
            wall_components, area_change = CFD.RemoveSmallWallAttachedWater2D(
                part, fluid_patch, solids, initial, tolerance, extract,
                minimum_parent_water_fraction, body_fitted, fluid_body_fitted, **area_options)
        else:
            physical_overlay = CFD.BuildFixedSolidPhaseOverlay(
                fluid_patch, part, solids, tolerance, body_fitted, fluid_body_fitted)
            wall_components, area_change = CFD.RemoveSmallWallAttachedWaterWithOverlay2D(
                part, fluid_patch, solids, initial, tolerance, extract,
                minimum_parent_water_fraction, body_fitted, fluid_body_fitted, physical_overlay, **area_options)
        components.extend((record, "water") for record in wall_components)
        if wall_components:
            initial = latest
            physical_overlay = None
    for enabled, phase in ((remove_water, "water"), (remove_enclosed_air, "air")):
        if not enabled or cleanup_area_factor == 0.0:
            continue
        closed_components, closed_change = CFD.RemoveSmallIsolatedWater2D(
            part, fluid_patch, solids, initial, tolerance, extract, phase == "water", **area_options)
        components.extend((record, phase) for record in closed_components)
        area_change += closed_change
        if closed_components:
            initial = latest
            physical_overlay = None
    records = [{"location": tuple(center), "diameter": diameter, "local_edge": edge,
                "nodes": list(nodes), "water_area_change": change, "phase": phase}
               for (center, diameter, edge, nodes, change), phase in components]
    for record in records:
        KM.Logger.PrintWarning("GeneralLevelSetContour", f"Removed isolated {record['phase']} component: {record}")
    if contours_out is not None:
        contours_out[:] = latest
    if physical_overlay_out is not None:
        physical_overlay_out[:] = [physical_overlay]
    return records, area_change






def extract_general_contour_components(model_part, tolerance=1e-10):
    """Extract oriented P1 interface chains without joining separate components.

    Closed components repeat their first point at the end. Each chain is
    oriented with positive distance on its left and negative distance on its
    right. Open endpoints must lie on the boundary of the transport mesh.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be finite and positive")
    try:
        (point_data, edge_data, isolated_data, sign_data, bounds), orientation_masks = (
            CFD.HeightContourExtractionUtilities.CollectOriented(model_part, tolerance))
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    points = {(a, b): (x, y) for a, b, x, y in point_data}
    adjacency, orientations = {}, {}
    for (a, b, c, d), mask in zip(edge_data, orientation_masks):
        first, second = (a, b), (c, d)
        adjacency.setdefault(first, set()).add(second)
        adjacency.setdefault(second, set()).add(first)
        orientations[(first, second)] = mask
    signs = dict(sign_data)
    for key in map(tuple, isolated_data):
        if key not in adjacency and signs.get(key[0], 0) not in (1, 2):
            raise ValueError(f"Ambiguous isolated level-set zero at {points[key]}")
    if not adjacency or any(len(neighbors) > 2 for neighbors in adjacency.values()):
        raise ValueError("General interface must contain unbranched contours")

    def orientation(first, second):
        edge = tuple(sorted((first, second)))
        mask = orientations[edge]
        if mask == 3:
            raise ValueError(f"Ambiguous phase orientation near {points[first]}")
        if mask == 0:
            raise ValueError(f"Cannot determine phase orientation near {points[first]}")
        direction = 1 if mask == 1 else -1
        return direction if first == edge[0] else -direction

    xmin, xmax, ymin, ymax = bounds
    unseen = set(adjacency)
    contours = []
    while unseen:
        component = set()
        pending = [min(unseen)]
        while pending:
            key = pending.pop()
            if key in component:
                continue
            component.add(key)
            pending.extend(adjacency[key] - component)
        unseen.difference_update(component)
        endpoints = sorted(key for key in component if len(adjacency[key]) == 1)
        if len(endpoints) not in (0, 2):
            raise ValueError("General interface must contain unbranched contours")
        for key in endpoints:
            x, y = points[key]
            if min(abs(x-xmin), abs(x-xmax), abs(y-ymin), abs(y-ymax)) > tolerance:
                raise ValueError(f"General interface endpoint is not on a boundary at {(x, y)}")
        start = endpoints[0] if endpoints else min(component)
        keys, previous, current = [start], None, start
        while True:
            choices = adjacency[current] - ({previous} if previous is not None else set())
            if not choices:
                break
            following = min(choices)
            keys.append(following)
            if following == start:
                break
            if following in keys[:-1]:
                raise ValueError("General interface contains a branch or invalid loop")
            previous, current = current, following
        if set(keys) != component or (not endpoints and keys[-1] != start):
            raise ValueError("Unable to traverse general interface component")
        directions = [orientation(a, b) for a, b in zip(keys, keys[1:])]
        if len(set(directions)) != 1:
            raise ValueError("Inconsistent phase orientation along general interface")
        if directions[0] < 0:
            keys.reverse()
        contours.append([points[key] for key in keys])
    return contours


def extract_fixed_solid_contour_components(model_part, solids, tolerance=1e-10):
    """Extract oriented physical chains before validating interface topology.

    Zero contours wholly inside solids do not participate in the physical
    topology. An ambiguous intersection with positive fluid area is rejected.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("tolerance must be finite and positive")
    excluded = set(CFD.FixedSolidOnlyLevelSetElements(model_part, solids))
    try:
        (point_data, edge_data, isolated_data, sign_data, bounds), orientation_masks = (
            CFD.HeightContourExtractionUtilities.CollectOriented(model_part, tolerance, sorted(excluded)))
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    points = {(a, b): (x, y) for a, b, x, y in point_data}
    signs = dict(sign_data)
    adjacency, orientation = {}, {}
    for (a, b, c, d), mask in zip(edge_data, orientation_masks):
        first, second = (a, b), (c, d)
        physical = CFD.ClipFixedSolidContours([[points[first], points[second]]], solids, tolerance)
        if not physical:
            continue
        p = points[first]
        if mask == 3:
            raise ValueError(f"Ambiguous physical phase orientation near {p}")
        if mask == 0:
            raise ValueError(f"Cannot determine physical phase orientation near {p}")
        direction = 1 if mask == 1 else -1
        for chain in physical:
            start, end = tuple(chain[0]), tuple(chain[-1])
            if direction < 0:
                start, end = end, start
            key = tuple(sorted((start, end)))
            if key in orientation and orientation[key] != (start, end):
                raise ValueError(f"Conflicting physical interface orientation near {start}")
            orientation[key] = (start, end)
            adjacency.setdefault(start, set()).add(end)
            adjacency.setdefault(end, set()).add(start)
    for key in map(tuple, isolated_data):
        point = points[key]
        if (not CFD.FixedSolidContainsPoint(solids, point) and point not in adjacency and
                signs.get(key[0], 0) not in (1, 2)):
            raise ValueError(f"Ambiguous isolated physical level-set zero at {point}")
    if any(len(neighbors) > 2 for neighbors in adjacency.values()):
        raise ValueError("Physical interface contains a branch")
    xmin, xmax, ymin, ymax = bounds
    unseen, contours = set(adjacency), []
    while unseen:
        component, pending = set(), [min(unseen)]
        while pending:
            point = pending.pop()
            if point not in component:
                component.add(point)
                pending.extend(adjacency[point]-component)
        unseen.difference_update(component)
        endpoints = sorted(point for point in component if len(adjacency[point]) == 1)
        if len(endpoints) not in (0, 2):
            raise ValueError("Physical interface is not an unbranched chain")
        for x, y in endpoints:
            tank_distance = min(abs(x-xmin), abs(x-xmax), abs(y-ymin), abs(y-ymax))
            solid_distance = min((_distance_to_chain(x, y, list(polygon)+[polygon[0]])
                                  for polygon in solids), default=math.inf)
            if min(tank_distance, solid_distance) > tolerance:
                raise ValueError(f"Physical interface endpoint is not on a boundary at {(x, y)}")
        start = endpoints[0] if endpoints else min(component)
        chain, previous, current = [start], None, start
        while True:
            choices = adjacency[current]-({previous} if previous is not None else set())
            if not choices:
                break
            following = min(choices)
            chain.append(following)
            if following == start:
                break
            if following in chain[:-1]:
                raise ValueError("Physical interface contains an invalid loop")
            previous, current = current, following
        if set(chain) != component or (not endpoints and chain[-1] != start):
            raise ValueError("Unable to traverse physical interface component")
        directions = [orientation[tuple(sorted((a, b)))] == (a, b) for a, b in zip(chain, chain[1:])]
        if len(set(directions)) != 1:
            raise ValueError("Inconsistent physical phase orientation")
        if not directions[0]:
            chain.reverse()
        contours.append(chain)
    return contours


def contour_components(contour):
    """Return chains for either the legacy single contour or a chain collection."""
    if contour and contour[0] and isinstance(contour[0][0], (int, float)):
        return (contour,)
    return contour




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


def fixed_solid_normal_axes(solids, x, y, tolerance=1e-10):
    """Return Cartesian normal axes of solid faces incident on a point.

    A corner belongs to both incident faces. This helper deliberately rejects
    oblique faces, for which component-wise constraints are not sufficient.
    """
    axes = set()
    for polygon in solids:
        for a, b in zip(polygon, polygon[1:]+polygon[:1]):
            if a[0] == b[0]:
                if abs(x-a[0]) <= tolerance and min(a[1], b[1])-tolerance <= y <= max(a[1], b[1])+tolerance:
                    axes.add(0)
            elif a[1] == b[1]:
                if abs(y-a[1]) <= tolerance and min(a[0], b[0])-tolerance <= x <= max(a[0], b[0])+tolerance:
                    axes.add(1)
            else:
                raise ValueError("Component-wise solid slip requires axis-aligned solid faces")
    return frozenset(axes)


def body_fitted_rectilinear_topology(lower, upper, divisions, solids, tolerance=1e-10):
    """Return fixed rectangular Q1 topology outside axis-aligned solids.

    Subdivide between exact geometry coordinates, rather than inserting a
    line into an existing cell and creating an arbitrarily narrow strip.
    """
    if (len(lower) != 2 or len(upper) != 2 or len(divisions) != 2 or
            not all(math.isfinite(value) for value in (*lower, *upper)) or
            any(upper[d] <= lower[d] for d in range(2)) or
            any(not isinstance(n, int) or isinstance(n, bool) or n < 1 for n in divisions) or
            not math.isfinite(tolerance) or tolerance <= 0.0 or not solids):
        raise ValueError("Body-fitted topology requires valid bounds, divisions and fixed solids")
    CFD.ClipFixedSolidContours([], solids, tolerance)
    coordinates = [{lower[d], upper[d]} for d in range(2)]
    for polygon in solids:
        for point, following in zip(polygon, polygon[1:]+polygon[:1]):
            if any(point[d] < lower[d] or point[d] > upper[d] for d in range(2)):
                raise ValueError("Fixed solid extends outside the mesh bounds")
            if point[0] != following[0] and point[1] != following[1]:
                raise ValueError("Body-fitted topology requires axis-aligned solid segments")
            for d in range(2):
                coordinates[d].add(point[d])
    axes = []
    for d in range(2):
        breaks = sorted(coordinates[d])
        target = (upper[d]-lower[d])/divisions[d]
        axis = [breaks[0]]
        for left, right in zip(breaks, breaks[1:]):
            if right-left <= tolerance:
                raise ValueError("Body-fitted mesh lines are closer than the geometry tolerance")
            count = max(1, round((right-left)/target))
            axis.extend(left+(right-left)*i/count for i in range(1, count))
            axis.append(right)
        axes.append(axis)
    xs, ys = axes
    cells = []
    used = set()
    for j in range(len(ys)-1):
        for i in range(len(xs)-1):
            center = (0.5*(xs[i]+xs[i+1]), 0.5*(ys[j]+ys[j+1]))
            if CFD.FixedSolidContainsInteriorPoint(solids, center):
                continue
            corners = ((i,j), (i+1,j), (i+1,j+1), (i,j+1))
            cells.append(corners)
            used.update(corners)
    if not cells:
        raise ValueError("Fixed solids leave no fluid cells")
    ordered = sorted(used, key=lambda p: (p[1], p[0]))
    ids = {point: index for index, point in enumerate(ordered, 1)}
    nodes = tuple((ids[i,j], xs[i], ys[j]) for i, j in ordered)
    elements = tuple(tuple(ids[corner] for corner in cell) for cell in cells)
    return nodes, elements


def create_body_fitted_transport_mesh(model, name, lower, upper, divisions, solids, tolerance=1e-10, topology=None):
    """Create a fixed P1 mesh fitted to disjoint axis-aligned polygonal solids.

    Grid lines through solid vertices produce a conforming rectilinear
    triangulation. Non-axis-aligned solids are rejected rather than moved.
    """
    if topology is not None:
        nodes, cells = topology
        part = model.CreateModelPart(name)
        for variable in (KM.DISTANCE, KM.VELOCITY, KM.MESH_VELOCITY, KM.DISTANCE_GRADIENT, KM.NODAL_AREA):
            part.AddNodalSolutionStepVariable(variable)
        part.SetBufferSize(3)
        part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        for node_id, x, y in nodes:
            part.CreateNewNode(node_id, x, y, 0.0)
        properties = part.CreateNewProperties(1)
        for index, (a, b, c, d) in enumerate(cells):
            part.CreateNewElement("Element2D3N", 2*index+1, [a, b, c], properties)
            part.CreateNewElement("Element2D3N", 2*index+2, [a, c, d], properties)
        boundary = part.CreateSubModelPart("FixedSolidBoundary")
        boundary.AddNodes([node.Id for node in part.Nodes if CFD.FixedSolidContainsPoint(solids, (node.X, node.Y))])
        return part
    if (len(lower) != 2 or len(upper) != 2 or len(divisions) != 2 or
            not all(math.isfinite(value) for value in (*lower, *upper)) or
            any(upper[d] <= lower[d] for d in range(2)) or
            any(not isinstance(n, int) or isinstance(n, bool) or n < 1 for n in divisions) or
            not math.isfinite(tolerance) or tolerance <= 0.0 or not solids):
        raise ValueError("Body-fitted mesh requires valid 2D bounds, divisions, tolerance and fixed solids")
    # This call validates the polygon topology without constructing a contour.
    CFD.ClipFixedSolidContours([], solids, tolerance)
    xs = {lower[0]+(upper[0]-lower[0])*i/divisions[0] for i in range(divisions[0]+1)}
    ys = {lower[1]+(upper[1]-lower[1])*j/divisions[1] for j in range(divisions[1]+1)}
    for polygon in solids:
        for point, following in zip(polygon, polygon[1:]+polygon[:1]):
            if not (lower[0] <= point[0] <= upper[0] and lower[1] <= point[1] <= upper[1]):
                raise ValueError("A fixed solid extends outside the level-set domain")
            if point[0] != following[0] and point[1] != following[1]:
                raise ValueError("Body-fitted generation currently requires axis-aligned solid segments")
            xs.add(point[0])
            ys.add(point[1])
    xs, ys = sorted(xs), sorted(ys)
    if (any(b-a <= tolerance for a, b in zip(xs, xs[1:])) or
            any(b-a <= tolerance for a, b in zip(ys, ys[1:]))):
        raise ValueError("Body-fitted mesh lines are closer than the geometry tolerance")
    cells = []
    used = set()
    for j in range(len(ys)-1):
        for i in range(len(xs)-1):
            center = (0.5*(xs[i]+xs[i+1]), 0.5*(ys[j]+ys[j+1]))
            if CFD.FixedSolidContainsInteriorPoint(solids, center):
                continue
            cells.append((i, j))
            used.update(((i,j), (i+1,j), (i+1,j+1), (i,j+1)))
    if not cells:
        raise ValueError("Fixed solids leave no fluid cells")
    part = model.CreateModelPart(name)
    for variable in (KM.DISTANCE, KM.VELOCITY, KM.MESH_VELOCITY, KM.DISTANCE_GRADIENT, KM.NODAL_AREA):
        part.AddNodalSolutionStepVariable(variable)
    part.SetBufferSize(3)
    part.ProcessInfo[KM.DOMAIN_SIZE] = 2
    ids = {}
    for node_id, (i, j) in enumerate(sorted(used, key=lambda p: (p[1], p[0])), 1):
        part.CreateNewNode(node_id, xs[i], ys[j], 0.0)
        ids[i, j] = node_id
    properties = part.CreateNewProperties(1)
    for index, (i, j) in enumerate(cells):
        a, b, c, d = (ids[i,j], ids[i+1,j], ids[i+1,j+1], ids[i,j+1])
        part.CreateNewElement("Element2D3N", 2*index+1, [a, b, c], properties)
        part.CreateNewElement("Element2D3N", 2*index+2, [a, c, d], properties)
    boundary = part.CreateSubModelPart("FixedSolidBoundary")
    boundary.AddNodes([node.Id for node in part.Nodes if CFD.FixedSolidContainsPoint(solids, (node.X, node.Y))])
    return part
