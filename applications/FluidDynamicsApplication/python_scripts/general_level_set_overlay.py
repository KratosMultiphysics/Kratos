"""Conservative intersection of a P1 water region and Cartesian Q1 cells.

The returned polygons are geometry only: no parent extension or connectors
are implied. They are not yet a Gap-SBM assembly domain.
"""
import math

import KratosMultiphysics as KM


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






def build_water_overlay(fluid_patch, level_set_part, tolerance=1e-10, *, positive_phase=False):
    """Return negative P1 polygons per Q1 cell and independently checked areas.

    Both model parts must cover the same rectangular domain; the fluid patch
    must be a complete Cartesian Q1 grid. Input geometry is never modified.
    Positive-area slivers are retained, rather than removed by a size cutoff.
    """
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("Overlay tolerance must be finite and positive")
    import KratosMultiphysics.FluidDynamicsApplication as CFD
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


def assign_water_parents(fluid_patch, overlay, tolerance=1e-10, *, allow_disconnected=True):
    """Assign water pieces to admissible Q1 parents using C++ connectivity."""
    import KratosMultiphysics.FluidDynamicsApplication as CFD

    cells = {element.Id for element in fluid_patch.Elements}
    if cells != set(overlay["pieces"]):
        raise ValueError("Overlay does not correspond to this fluid patch")
    entries = [(cell_id, polygon) for cell_id, polygons in overlay["pieces"].items() for polygon in polygons]
    try:
        records = CFD.FindGeneralContourSharedEdges(fluid_patch, entries, tolerance)
        shared_edges = [(i, j, tuple(tuple(point) for point in edge)) for i, j, edge in records]
        assigned = CFD.AssignGeneralContourWaterParents(fluid_patch, entries, overlay["air_areas"],
                                                        shared_edges, tolerance, allow_disconnected)
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    return {"pieces": entries, "parents": dict(enumerate(assigned)), "shared_edges": shared_edges,
            "bulk_cells": {cell_id for cell_id in cells if overlay["air_areas"][cell_id] == 0.0}}


def water_parent_connectors(ownership, tolerance=1e-10):
    """Return shared edges between different parents, oriented first to second.

    Output is geometric metadata and must still be verified/materialized by
    the solver. Adjacent pieces with the same parent need no connector.
    """
    pieces, parents = ownership["pieces"], ownership["parents"]
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    try:
        values = CFD.FindGeneralContourConnectors(pieces, [parents[i] for i in range(len(pieces))],
                                                   ownership["shared_edges"], ownership.get("bulk_cells", set()), tolerance)
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    return [(first, second, tuple(a), tuple(b)) for first, second, a, b in values]


def water_physical_segments(contour, ownership, tolerance=1e-10):
    """Partition the physical contour by its water parent, normal water-to-air.

    The contour is oriented left-to-right with water on its right; the
    returned segment orientation is reversed for right-hand outward normals.
    """
    from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components
    components = contour_components(contour)
    if len(components) != 1 or components[0] is not contour:
        return [segment for component in components
                for segment in water_physical_segments(component, ownership, tolerance)]
    pieces, parents = ownership["pieces"], ownership["parents"]
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    try:
        values = CFD.FindGeneralContourPhysicalSegments(contour, pieces,
                                                         [parents[i] for i in range(len(pieces))], tolerance)
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    return [(parent, tuple(a), tuple(b)) for parent, a, b in values]


def two_phase_physical_segments(contour, water_ownership, air_ownership, tolerance=1e-10):
    """Partition the oriented contour wherever either phase changes parent."""
    from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import contour_components
    components = contour_components(contour)
    if len(components) != 1 or components[0] is not contour:
        return [segment for component in components
                for segment in two_phase_physical_segments(component, water_ownership, air_ownership, tolerance)]
    water = water_physical_segments(contour, water_ownership, tolerance)
    air = water_physical_segments(contour, air_ownership, tolerance)
    i = j = 0
    point = tuple(contour[0])
    result = []
    while i < len(water) and j < len(air):
        water_parent, water_end, water_start = water[i]
        air_parent, air_end, air_start = air[j]
        for start in (water_start, air_start):
            if math.dist(start, point) > tolerance:
                raise ValueError(f"Unmatched phase interface support near {point}")
        dw, da = math.dist(point, water_end), math.dist(point, air_end)
        if dw <= tolerance or da <= tolerance:
            raise ValueError(f"Degenerate phase interface partition near {point}")
        cross = ((water_end[0]-point[0])*(air_end[1]-point[1]) -
                 (water_end[1]-point[1])*(air_end[0]-point[0]))
        dot = ((water_end[0]-point[0])*(air_end[0]-point[0]) +
               (water_end[1]-point[1])*(air_end[1]-point[1]))
        if abs(cross) > tolerance*max(dw, da) or dot <= 0.0:
            raise ValueError(f"Phase interface partitions do not follow the same contour near {point}")
        end = water_end if dw <= da else air_end
        result.append((water_parent, air_parent, tuple(end), point))
        point = tuple(end)
        if math.dist(point, water_end) <= tolerance:
            i += 1
        else:
            water[i] = (water_parent, water_end, point)
        if math.dist(point, air_end) <= tolerance:
            j += 1
        else:
            air[j] = (air_parent, air_end, point)
    if i != len(water) or j != len(air) or math.dist(point, contour[-1]) > tolerance:
        raise ValueError(f"Incomplete two-phase physical interface near {point}")
    return result


def _prepare_water_gap_triangles(fluid_patch, overlay, ownership, tolerance):
    """Validate and triangulate water pieces using C++ geometry."""
    import KratosMultiphysics.FluidDynamicsApplication as CFD
    pieces, parents = ownership["pieces"], ownership["parents"]
    if len(parents) != len(pieces) or any(i not in parents for i in range(len(pieces))):
        raise ValueError("Every overlay piece requires a water parent")
    try:
        values = CFD.PrepareGeneralContourGapTriangles(fluid_patch, pieces,
            [parents[i] for i in range(len(pieces))], overlay["air_areas"], tolerance)
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    return [(parent, tuple(tuple(point) for point in triangle)) for parent, triangle in values]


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
    triangles = ownership.get("gap_triangles")
    if triangles is None:
        triangles = _prepare_water_gap_triangles(fluid_patch, overlay, ownership, tolerance)
    next_id = max((element.Id for element in root.Elements), default=0)+1
    # Construct all elements before inserting any, so a factory error does not
    # leave a partially populated destination.
    elements = CFD.CreateQSVMSGapTriangles(fluid_patch, destination, next_id, triangles)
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
    connectors = ownership.get("connectors")
    if connectors is None:
        connectors = water_parent_connectors(ownership, tolerance)
    for first, second, a, b in connectors:
        if not fluid_patch.HasElement(first) or not fluid_patch.HasElement(second) or first == second:
            raise ValueError("Connector requires distinct water-patch parents")
        scale = max(1.0, *(abs(value) for point in (a, b) for value in point))
        if math.dist(a, b) <= min(tolerance, 16.0*math.ulp(scale)):
            raise ValueError("Connector has negligible length")
    next_id = max((condition.Id for condition in root.Conditions), default=0)+1
    ownership["connectors"] = connectors
    records = [(first, second, (a, b)) for first, second, a, b in connectors]
    return CFD.CreateQSVMSGapConnectors(fluid_patch, destination, next_id, properties, records)


def build_water_ownership(topology):
    """Unpack the final C++ result and share polygons between its two Python views."""
    import KratosMultiphysics.FluidDynamicsApplication as CFD

    try:
        (pieces, parents, edges, bulk, triangles, connectors, water, air, areas,
         total, tank, snapped, area_change) = CFD.BuildGeneralContourWaterOwnership(topology)
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    if snapped:
        KM.Logger.PrintWarning("GeneralLevelSetOverlay",
            f"Classified {snapped} machine-roundoff DISTANCE values as zero; "
            f"water-area change={area_change:+.6g}. Nodal DISTANCE is unchanged.")
    by_cell = {cell_id: [] for cell_id in areas}
    for cell_id, polygon in pieces:
        by_cell[cell_id].append(polygon)
    overlay = {"pieces": by_cell, "water_areas": water, "air_areas": air, "cell_areas": areas,
               "water_area": total, "tank_area": tank, "roundoff_zero_nodes": snapped,
               "roundoff_area_change": area_change}
    ownership = {"pieces": pieces, "parents": dict(enumerate(parents)), "shared_edges": edges,
                 "bulk_cells": bulk, "gap_triangles": triangles, "connectors": connectors}
    return overlay, ownership


def assemble_water_overlay(fluid_patch, level_set_part, properties, name, tolerance=1e-10, *, topology=None):
    """Build an isolated one-phase QSVMS computing part from the overlay.

    This assembles water bulk elements, gap triangles and parent connectors;
    it does not create a free-surface condition. The caller must verify
    material laws, boundary constraints and solution lifecycle separately.
    """
    root = fluid_patch.GetRootModelPart()
    if not name or root.HasSubModelPart(name):
        raise ValueError("Provide an unused computing submodel-part name")
    if topology is None:
        import KratosMultiphysics.FluidDynamicsApplication as CFD
        try:
            topology = CFD.GeneralContourMeshTopology(fluid_patch, level_set_part, tolerance)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
    overlay, ownership = build_water_ownership(topology)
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
