# BSD License, Kratos default license: kratos/license.txt
"""Two-dimensional mesh and geometry operations for level-set transport."""

import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
    create_transport_mesh, create_body_fitted_transport_mesh,
    extract_general_contour_components, extract_fixed_solid_contour_components,
    fixed_solid_normal_axes)


def create_mesh(model, name, lower, upper, divisions, mesh_type, solids, tolerance, topology):
    if mesh_type == "body_fitted":
        return create_body_fitted_transport_mesh(model, name, lower, upper, divisions, solids, tolerance,
                                                 topology=topology)
    return create_transport_mesh(model, name, lower, upper, divisions)


def solid_boundary_constraints(part, mesh_type, velocity_condition, solids, tolerance):
    if mesh_type != "body_fitted":
        return set(), {}
    nodes = part.GetSubModelPart("FixedSolidBoundary").Nodes
    node_ids = {node.Id for node in nodes}
    normal_axes = ({node.Id: fixed_solid_normal_axes(solids, node.X, node.Y, tolerance) for node in nodes}
                   if velocity_condition == "slip" else {})
    return node_ids, normal_axes


def extract_contour(part, solids, tolerance):
    if solids:
        return extract_fixed_solid_contour_components(part, solids, tolerance)
    return extract_general_contour_components(part, tolerance)


def water_area(part, solids):
    if solids:
        return CFD.FixedSolidLevelSetWaterArea(part, solids)
    return CFD.LevelSetGradientDiagnostics.WaterArea(part)


def gradient_diagnostics(part, solids, layers, boundary_nodes):
    if solids:
        maximum, mean, count = CFD.FixedSolidLevelSetGradientDeviation(part, solids, layers)
        touches = None
    else:
        maximum, mean, count, touches = CFD.LevelSetGradientDiagnostics.Calculate(part, layers, boundary_nodes)
    return {"gradient_max_deviation": maximum, "gradient_mean_deviation": mean,
            "gradient_element_count": count, "gradient_touches_boundary": touches}


def redistance_fixed_solid(part, contour, extract_contour_chains):
    """Redistance away from cut triangles and restore nodal values on failure."""
    if not contour:
        raise ValueError("Cannot redistance without a physical water-air interface")
    segments = [((a[0], a[1], 0.0), (b[0], b[1], 0.0))
                for chain in contour for a, b in zip(chain, chain[1:])]
    search = CFD.PiecewiseLinearInterfaceSearch(segments)
    frozen = set()
    for element in part.Elements:
        nodes = list(element.GetGeometry())
        distances = [node.GetSolutionStepValue(KM.DISTANCE) for node in nodes]
        if min(distances) <= 0.0 <= max(distances):
            frozen.update(node.Id for node in nodes)
    original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
    updates = {}
    for node_id, (distance, _) in search.ClosestNodes(part, sorted(frozen)):
        previous = original[node_id]
        if distance <= 0.0 or previous == 0.0:
            raise ValueError(f"Ambiguous zero-distance node {node_id} during fixed-solid redistancing")
        updates[node_id] = math.copysign(distance, previous)
    try:
        for node_id, value in updates.items():
            part.GetNode(node_id).SetSolutionStepValue(KM.DISTANCE, value)
        after = extract_contour_chains()
        if not after:
            raise ValueError("Redistancing removed the physical interface")
        return after
    except Exception:
        for node_id, value in original.items():
            part.GetNode(node_id).SetSolutionStepValue(KM.DISTANCE, value)
        raise
