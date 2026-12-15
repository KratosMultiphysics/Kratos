# BSD License, Kratos default license: kratos/license.txt
"""Construct the two-phase general-contour Gap-SBM computing geometry."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import (
    build_water_overlay, assign_water_parents, create_water_gap_elements,
    create_water_gap_connectors, two_phase_physical_segments)


def build_general_geometry(water_patch, air_patch, level_set, contour, properties,
                           coupling_name, computing_name, tolerance, *, closed_top=True):
    """Return phase views and geometry metadata; caller owns rollback on failure."""
    root = water_patch.GetRootModelPart()
    water = build_water_overlay(water_patch, level_set, tolerance)
    air = build_water_overlay(air_patch, level_set, tolerance, positive_phase=True)
    if (not math.isclose(water["tank_area"], air["tank_area"], rel_tol=1e-12, abs_tol=tolerance**2) or
            not math.isclose(water["water_area"] + air["water_area"], water["tank_area"],
                             rel_tol=1e-10, abs_tol=tolerance**2)):
        raise ValueError("General two-phase overlays do not cover the same tank")
    # A donor from a different component would couple physically disconnected
    # regions. Reject under-resolved components rather than changing the flow.
    water_owners = assign_water_parents(water_patch, water, tolerance, allow_disconnected=False)
    air_owners = assign_water_parents(air_patch, air, tolerance, allow_disconnected=False)
    segments = two_phase_physical_segments(contour, water_owners, air_owners, tolerance)
    coupling = root.CreateSubModelPart(coupling_name)
    gap = coupling.CreateSubModelPart("GapVolumes")
    connectors = coupling.CreateSubModelPart("GapInterfaces")
    physical = coupling.CreateSubModelPart("PhysicalInterfaces")
    phases = []
    for patch, overlay, ownership, name in ((water_patch, water, water_owners, "Water"),
                                             (air_patch, air, air_owners, "Air")):
        bulk = patch.CreateSubModelPart("TwoFluidActive")
        ids = sorted(cell for cell in ownership["bulk_cells"] if overlay["water_areas"][cell] > 0.0)
        if not ids:
            raise ValueError(f"General contour requires complete {name.lower()} parents")
        bulk.AddElements(ids)
        bulk.AddNodes(sorted({node.Id for element in bulk.Elements for node in element.GetGeometry()}))
        phases.append(bulk)
        create_water_gap_elements(patch, gap.CreateSubModelPart(name), overlay, ownership, tolerance)
        create_water_gap_connectors(patch, connectors.CreateSubModelPart(name), properties, ownership, tolerance)
    first_id = max((condition.Id for condition in root.Conditions), default=0)+1
    records = [(w, a, (start, end)) for w, a, start, end in segments]
    CFD.CreateQSVMSGeneralTwoPhaseInterfaces(water_patch, air_patch, physical, first_id, properties, records)
    computing = root.CreateSubModelPart(computing_name)
    computing.AddElements([element.Id for phase in phases for element in phase.Elements])
    computing.AddElements([element.Id for element in coupling.Elements])
    computing.AddConditions([condition.Id for condition in coupling.Conditions])
    computing.AddNodes(sorted({node.Id for entity in (*computing.Elements, *computing.Conditions)
                               for node in entity.GetGeometry()}))
    fixed_pressures = sum(node.IsFixed(KM.PRESSURE) for node in computing.Nodes)
    if closed_top and fixed_pressures != 1:
        raise ValueError("The active two-fluid system requires one global pressure reference")
    if not closed_top and fixed_pressures:
        raise ValueError("The open traction boundary supplies the pressure reference")
    return computing, tuple(phases), water, water_owners, air, air_owners
