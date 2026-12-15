# BSD License, Kratos default license: kratos/license.txt
"""Construct the one-phase general-contour Gap-SBM computing geometry."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD


def build_general_geometry(water, level_set, properties, coupling_name, computing_name,
                           tolerance, air=None, *, contour=None, allow_partially_filled_parents=False,
                           minimum_parent_water_fraction=0.7, adaptive_parent_eligibility=False, topology=None):
    """Return the one-phase computing part, coupling and overlay metadata."""
    if allow_partially_filled_parents:
        if contour is None:
            raise ValueError("Partial-parent assembly requires the physical contour")
        if air is not None and air.HasSubModelPart("TwoFluidActive"):
            raise ValueError("One-phase geometry output model parts must not already exist")
        computing, phases, coupling, overlay, ownership = build_fixed_solid_geometry(
            water, level_set, [], contour, properties, coupling_name, computing_name, tolerance,
            allow_partially_filled_parents=True, minimum_parent_water_fraction=minimum_parent_water_fraction,
            adaptive_parent_eligibility=adaptive_parent_eligibility, topology=topology)
        if air is not None:
            phases = (phases[0], air.CreateSubModelPart("TwoFluidActive"))
        return computing, phases, coupling, overlay, ownership
    from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import assemble_water_overlay

    root = water.GetRootModelPart()
    if root.HasSubModelPart(coupling_name) or (air is not None and air.HasSubModelPart("TwoFluidActive")):
        raise ValueError("One-phase geometry output model parts must not already exist")
    computing, overlay, ownership = assemble_water_overlay(
        water, level_set, properties, computing_name, tolerance, topology=topology)
    try:
        water_bulk = computing.GetSubModelPart("WaterBulk")
        air_bulk = air.CreateSubModelPart("TwoFluidActive") if air is not None else None
        coupling = root.CreateSubModelPart(coupling_name)
        gap = coupling.CreateSubModelPart("GapVolumes")
        gap.AddElements([element.Id for element in computing.GetSubModelPart("GapVolumes").Elements])
        connectors = coupling.CreateSubModelPart("GapInterfaces")
        connectors.AddConditions([condition.Id for condition in computing.GetSubModelPart("GapInterfaces").Conditions])
        coupling.CreateSubModelPart("PhysicalInterfaces")
    except Exception:
        for condition in list(computing.GetSubModelPart("GapInterfaces").Conditions):
            root.RemoveConditionFromAllLevels(condition.Id)
        for element in list(computing.GetSubModelPart("GapVolumes").Elements):
            root.RemoveElementFromAllLevels(element.Id)
        if root.HasSubModelPart(coupling_name):
            root.RemoveSubModelPart(coupling_name)
        if air is not None and air.HasSubModelPart("TwoFluidActive"):
            air.RemoveSubModelPart("TwoFluidActive")
        root.RemoveSubModelPart(computing_name)
        raise
    return computing, (water_bulk, air_bulk), coupling, overlay, ownership


def parent_supports_wall_segment(patch, record, tolerance, solids=None):
    """Whether the segment lies on the line of a constrained Q1 edge."""
    _, _, parent, _, start, end, normal, _ = record
    points = [(node.X, node.Y) for node in patch.GetElement(parent).GetGeometry()]
    axis = 0 if abs(normal[0]) > abs(normal[1]) else 1
    bound = max(point[axis] for point in points) if normal[axis] > 0 else min(point[axis] for point in points)
    if abs(start[axis]-bound) > tolerance or abs(end[axis]-bound) > tolerance:
        return False
    edge_nodes = [point for point in points if abs(point[axis]-bound) <= tolerance]
    return len(edge_nodes) == 2 and (solids is None or
            all(CFD.FixedSolidContainsPoint(solids, point) for point in edge_nodes))


def unsupported_wall_segments(patch, record, tolerance, solids=None):
    """Return the segment if its extended Q1 trace lacks strong constraints."""
    return [] if parent_supports_wall_segment(patch, record, tolerance, solids) else [record]


def add_free_surface_advective_flux(water, destination, segments, interpolator):
    """Assemble the relative inflow correction on the physical water-air traces."""
    root = water.GetRootModelPart()
    next_id = max((condition.Id for condition in root.Conditions), default=0) + 1
    rule = ((-math.sqrt(0.6), 5.0 / 9.0), (0.0, 8.0 / 9.0), (math.sqrt(0.6), 5.0 / 9.0))
    condition_ids = []
    for parent_id, start, end in segments:
        dx, dy = end[0] - start[0], end[1] - start[1]
        length = math.hypot(dx, dy)
        if length == 0.0:
            continue
        projection, transport = KM.Matrix(3, 7), KM.Matrix(3, 3)
        for g, (abscissa, weight) in enumerate(rule):
            t = 0.5 * (1.0 + abscissa)
            x, y = start[0] + t * dx, start[1] + t * dy
            for d, value in enumerate((x, y, 0.0, dy / length, -dx / length, 0.0, 0.5 * length * weight)):
                projection[g, d] = value
            for d, value in enumerate(interpolator.sample(None, x, y)):
                transport[g, d] = value
        parent = water.GetElement(parent_id)
        # The node-ID Python overload resolves nodes in the destination part.
        # Add references to the existing parent nodes before constructing it.
        node_ids = [node.Id for node in parent.GetGeometry()]
        destination.AddNodes(node_ids)
        condition = destination.CreateNewCondition(
            "SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N", next_id,
            node_ids, parent.Properties)
        condition.SetValue(KM.SURROGATE_BOUNDARY_PROJECTION, projection)
        condition.SetValue(CFD.SBM_BOUNDARY_VELOCITIES, transport)
        condition_ids.append(next_id)
        next_id += 1
    return condition_ids


def build_fixed_solid_geometry(water, level_set, solids, contour, properties,
                               coupling_name, computing_name, tolerance, body_fitted=False,
                               fluid_body_fitted=False, tank_wall_conditions=None,
                               solid_wall_condition="no_slip", allow_partially_filled_parents=False,
                               minimum_parent_water_fraction=0.7, adaptive_parent_eligibility=False,
                               physical_overlay=None, topology=None):
    """Build a one-phase computing part from the unified physical partition."""
    from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import water_physical_segments

    root = water.GetRootModelPart()
    if solid_wall_condition not in ("no_slip", "slip"):
        raise ValueError("Solid wall condition must be no_slip or slip")
    if root.HasSubModelPart(coupling_name) or root.HasSubModelPart(computing_name):
        raise ValueError("Fixed-solid geometry output model parts must not already exist")
    walls = tank_wall_conditions or ("slip", "slip", "slip", "open")
    # Prefer fitted support for no-slip traces. On a slip wall the usual
    # parent search can use a better-supported neighboring cell on the wall.
    parent_options = (not fluid_body_fitted, allow_partially_filled_parents, minimum_parent_water_fraction,
                      .1 if adaptive_parent_eligibility else 0., [kind == "no_slip" for kind in walls])
    if physical_overlay is None and topology is not None:
        raw_overlay, raw_ownership, boundary = CFD.BuildFixedSolidWaterOwnership(topology, *parent_options)
    else:
        raw_overlay = (physical_overlay if physical_overlay is not None else CFD.BuildFixedSolidPhaseOverlay(
            water, level_set, solids, tolerance, body_fitted, fluid_body_fitted))
        raw_ownership = CFD.BuildFixedSolidGapOwnership(
            water, raw_overlay, solids, 0, tolerance, *parent_options, topology=topology)
        boundary = CFD.BuildFixedSolidBoundarySegments(water, raw_overlay, solids, tolerance, topology=topology)
        boundary = CFD.AssignFixedSolidBoundaryParents(boundary, raw_ownership, 0, tolerance)
    pieces, parents, edges, bulk_cells, triangles, connectors = raw_ownership
    ownership = {"pieces": pieces, "parents": dict(enumerate(parents)), "shared_edges": edges,
                 "bulk_cells": set(bulk_cells), "gap_triangles": triangles, "connectors": connectors}
    overlay = {"pieces": raw_overlay[0], "water_areas": raw_overlay[2], "air_areas": raw_overlay[3],
               "water_area": sum(raw_overlay[2].values()), "tank_area": raw_overlay[4],
               "physical_overlay": raw_overlay}
    # One-phase free surfaces have the natural traction condition. Retain the
    # parent-associated physical segments for classification and diagnostics.
    physical_interface = water_physical_segments(contour, ownership, tolerance)
    tank_boundary = (CFD.FindFixedSolidTankBoundaryParents(water, raw_ownership, 0, tolerance)
                     if fluid_body_fitted else ())
    existing_elements = {element.Id for element in root.Elements}
    existing_conditions = {condition.Id for condition in root.Conditions}
    coupling = root.CreateSubModelPart(coupling_name)
    try:
        computing = root.CreateSubModelPart(computing_name)
        bulk = computing.CreateSubModelPart("WaterBulk")
        gap = coupling.CreateSubModelPart("GapVolumes")
        interfaces = coupling.CreateSubModelPart("GapInterfaces")
        solid = coupling.CreateSubModelPart("SolidBoundary")
        coupling.CreateSubModelPart("PhysicalInterfaces")
        CFD.AssembleFixedSolidGapPhase(water, bulk, gap, interfaces, properties, raw_ownership)
        weak_solid = ([piece for record in boundary for piece in unsupported_wall_segments(water, record, tolerance, solids)]
                      if fluid_body_fitted else boundary)
        solid_conditions = CFD.AssembleFixedSolidNoSlip(water, solid, weak_solid, tolerance)
        if solid_wall_condition == "slip":
            for condition in solid_conditions:
                condition.Set(KM.SLIP, True)
        if fluid_body_fitted:
            for record in tank_boundary:
                kind = walls[record[1]]
                if kind == "open":
                    continue
                unsupported = unsupported_wall_segments(water, record, tolerance)
                conditions = CFD.AssembleFixedSolidNoSlip(water, solid, unsupported, tolerance)
                if kind == "slip":
                    for condition in conditions:
                        condition.Set(KM.SLIP, True)
        computing.AddElements([element.Id for part in (bulk, gap) for element in part.Elements])
        computing.AddConditions([condition.Id for part in (interfaces, solid) for condition in part.Conditions])
        computing.AddNodes(sorted({node.Id for entity in (*computing.Elements, *computing.Conditions)
                                   for node in entity.GetGeometry()}))
        if any(node.IsFixed(KM.PRESSURE) for node in computing.Nodes):
            raise ValueError("One-phase free-surface flow requires no fixed pressure DOF")
    except Exception:
        for condition in list(root.Conditions):
            if condition.Id not in existing_conditions:
                root.RemoveConditionFromAllLevels(condition.Id)
        for element in list(root.Elements):
            if element.Id not in existing_elements:
                root.RemoveElementFromAllLevels(element.Id)
        if root.HasSubModelPart(computing_name):
            root.RemoveSubModelPart(computing_name)
        root.RemoveSubModelPart(coupling_name)
        raise
    ownership["physical_interface"] = physical_interface
    ownership["solid_boundary"] = boundary
    ownership["tank_boundary"] = tank_boundary
    return computing, (bulk, None), coupling, overlay, ownership
