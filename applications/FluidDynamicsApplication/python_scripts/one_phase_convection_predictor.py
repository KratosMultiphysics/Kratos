# BSD License, Kratos default license: kratos/license.txt
"""Isolated Q1 velocity-convection predictor for the one-phase gap workflow."""
import time

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD


def _fitted_face(parent, a, b, tolerance):
    nodes = list(parent.GetGeometry())
    return any(all(abs(point[axis] - bound) <= tolerance and
                       min((n.X, n.Y)[1-axis] for n in nodes)-tolerance <= point[1-axis] <=
                       max((n.X, n.Y)[1-axis] for n in nodes)+tolerance for point in (a, b))
               for axis in (0, 1) for bound in
               (min((n.X, n.Y)[axis] for n in nodes), max((n.X, n.Y)[axis] for n in nodes)))




def calculate_predictor(lifecycle, time_value, settings, linear_solver=None):
    """Return a physical water sampler and timings without changing the fluid model."""
    predictor_start_time = time.perf_counter()
    model = KM.Model()
    root = model.CreateModelPart("ConvectionPredictor", 3)
    for variable in (KM.VELOCITY, KM.MESH_VELOCITY, CFD.FRACTIONAL_VELOCITY):
        root.AddNodalSolutionStepVariable(variable)
    info = root.ProcessInfo
    info[KM.DOMAIN_SIZE] = 2
    info[KM.TIME] = time_value
    info[KM.DELTA_TIME] = lifecycle.dt
    info[KM.PREVIOUS_DELTA_TIME] = getattr(lifecycle, "_previous_dt", lifecycle.dt)
    info[KM.DYNAMIC_TAU] = lifecycle.root.ProcessInfo[KM.DYNAMIC_TAU]
    if info[KM.DYNAMIC_TAU] <= 0.0:
        raise ValueError("Convection predictor requires positive DYNAMIC_TAU")
    from KratosMultiphysics.FluidDynamicsApplication.adaptive_transport_time_step import bdf_coefficients
    info[KM.BDF_COEFFICIENTS] = KM.Vector(
        bdf_coefficients(lifecycle.dt, None if lifecycle._step == 0 else lifecycle._previous_dt))
    props = root.CreateNewProperties(1)
    phase = root.CreateSubModelPart("Water")
    computing = root.CreateSubModelPart("Computing")
    # Copy the nodes referenced by the parent and computing entities.
    ownership = lifecycle._general_ownership
    parent_ids = set(ownership["parents"].values())
    parents = [lifecycle.water.GetElement(parent_id) for parent_id in sorted(parent_ids)]
    sources = {node.Id: node for entity in (*parents, *lifecycle.phases[0].Elements,
                                             *lifecycle.computing.Elements,
                                             *lifecycle.computing.Conditions)
               for node in entity.GetGeometry()}
    for source in sources.values():
        node = root.CreateNewNode(source.Id, source.X, source.Y, source.Z)
        for dof in (CFD.FRACTIONAL_VELOCITY_X, CFD.FRACTIONAL_VELOCITY_Y):
            node.AddDof(dof)
        current = source.GetSolutionStepValue(KM.VELOCITY, 0)
        previous = current if lifecycle._step == 0 else source.GetSolutionStepValue(KM.VELOCITY, 1)
        node.SetSolutionStepValue(KM.VELOCITY, 1, current)
        node.SetSolutionStepValue(KM.VELOCITY, 2, previous)
        node.SetSolutionStepValue(CFD.FRACTIONAL_VELOCITY, current)
        for d, physical, fractional in ((0, KM.VELOCITY_X, CFD.FRACTIONAL_VELOCITY_X),
                                        (1, KM.VELOCITY_Y, CFD.FRACTIONAL_VELOCITY_Y)):
            if source.IsFixed(physical):
                node.Fix(fractional)
    # The Python CreateNewElement binding resolves node IDs in the target
    # submodelpart, rather than in its root model part.
    phase.AddNodes(sorted(sources))
    for element in parents:
        ids = [node.Id for node in element.GetGeometry()]
        phase.CreateNewElement("TwoFluidNavierStokesFractionalConvection2D4N", element.Id, ids, props)
    from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import (
        water_parent_connectors, water_physical_segments)
    computing.AddNodes(sorted(sources))
    computing.AddElements(sorted(ownership["bulk_cells"]))
    next_element = max((element.Id for element in root.Elements), default=0)+1
    triangles = ownership["gap_triangles"]
    CFD.CreateConvectionGapTriangles(phase, computing, next_element, triangles)
    connectors = ownership.get("connectors")
    if connectors is None:
        connectors = water_parent_connectors(ownership, lifecycle.tolerance)
    if "physical_interface" not in ownership:
        ownership["physical_interface"] = water_physical_segments(
            lifecycle._accepted_contour, ownership, lifecycle.tolerance)
    physical = ownership["physical_interface"]
    # The existing one-sided convection condition uses the accepted trace
    # for inflow. Solid records are oriented with the fluid normal on the
    # left; reverse them for the condition's right-hand normal.
    solid = [(parent, end, start) for _, _, parent, _, start, end, _, _
             in ownership.get("solid_boundary", ())]
    obstacle = list(solid)
    weak_tank = []
    if getattr(lifecycle, "solid_mesh_type", "immersed") == "body_fitted":
        for _, wall, parent, _, start, end, normal, _ in ownership.get("tank_boundary", ()):
            if lifecycle.tank_wall_conditions[wall] == "open":
                continue
            dx, dy = end[0]-start[0], end[1]-start[1]
            if dy*normal[0]-dx*normal[1] < 0.0:
                start, end = end, start
            solid.append((parent, start, end))
            if (lifecycle.tank_wall_conditions[wall] == "no_slip" and
                    not _fitted_face(phase.GetElement(parent), start, end, lifecycle.tolerance)):
                weak_tank.append(len(solid)-1)
    records = [(first, second, (a, b)) for first, second, a, b in connectors]
    records.extend((parent, 0, (a, b)) for parent, a, b in physical)
    records.extend((parent, 0, (a, b)) for parent, a, b in solid)
    CFD.CreateConvectionGapConditions(phase, computing, 1, records)
    if getattr(lifecycle, "convection_predictor_weak_no_slip", False) and lifecycle.solid_wall_condition == "no_slip":
        first_obstacle = 1 + len(connectors) + len(physical)
        for i, (parent, a, b) in enumerate(obstacle):
            if not _fitted_face(phase.GetElement(parent), a, b, lifecycle.tolerance):
                computing.GetCondition(first_obstacle+i).SetValue(KM.PENALTY_COEFFICIENT, 1.0)
    first_solid = 1 + len(connectors) + len(physical)
    for i in weak_tank:
        computing.GetCondition(first_solid+i).SetValue(KM.PENALTY_COEFFICIENT, 1.0)
    basis = lifecycle.gap_basis_regularization_settings
    if basis["enabled"]:
        values = KM.Vector([basis["onset_distance_factor"], basis["decay_length_factor"],
                            float(basis["regularize_velocity"]), float(basis["regularize_pressure"])])
        bulk_ids = ownership["bulk_cells"]
        for element in computing.Elements:
            if element.Id not in bulk_ids:
                element.SetValue(CFD.GAP_BASIS_REGULARIZATION_SETTINGS, values)
        for condition in computing.Conditions:
            condition.SetValue(CFD.GAP_BASIS_REGULARIZATION_SETTINGS, values)
    constructed = time.perf_counter()
    # The separate solver and model ensure the physical model's DOFs and
    # solver state cannot be modified by the auxiliary solve.
    solver = linear_solver if linear_solver is not None else KM.SkylineLUFactorizationSolver()
    criterion = KM.DisplacementCriteria(settings["relative_tolerance"].GetDouble(),
                                        settings["absolute_tolerance"].GetDouble())
    criterion.SetEchoLevel(settings["echo_level"].GetInt())
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(
        computing, KM.ResidualBasedIncrementalUpdateStaticScheme(), criterion,
        KM.ResidualBasedBlockBuilderAndSolver(solver), settings["maximum_iterations"].GetInt(),
        False, False, False)
    strategy.SetRebuildLevel(2)
    strategy.SetEchoLevel(settings["echo_level"].GetInt())
    try:
        strategy.Initialize()
        strategy.Check()
        strategy.InitializeSolutionStep()
        strategy.Predict()
        converged = strategy.SolveSolutionStep()
        if not converged:
            raise RuntimeError("Fractional convection predictor did not converge")
        strategy.FinalizeSolutionStep()
    finally:
        strategy.Clear()
    solved = time.perf_counter()
    observer = getattr(lifecycle, "_convection_predictor_observer", None)
    if observer is not None:
        observer(phase)
    sampler = CFD.TwoFluidPhaseVelocitySampler.FromWaterOverlay(
        phase, ownership["pieces"], ownership["parents"], ownership["bulk_cells"],
        lifecycle._general_overlay["water_areas"], CFD.FRACTIONAL_VELOCITY,
        "fractional water", lifecycle.tolerance)
    if basis["enabled"] and basis["regularize_velocity"]:
        sampler.SetGapBasisRegularization(True, basis["onset_distance_factor"], basis["decay_length_factor"])
    if getattr(lifecycle, "regularize_gap_transport_velocity", False):
        sampler.SetTransportRegularization(True, lifecycle.max_transport_extrapolation_distance)
        lifecycle._register_transport_sampler(sampler)
    def sample(x, y, phase):
        return sampler.Sample(x, y)
    sample.cpp_sampler = sampler
    return sample, {
        "predictor_model_construction_seconds": constructed-predictor_start_time,
        "predictor_solve_seconds": solved-constructed,
        "predictor_nodes": computing.NumberOfNodes(),
        "predictor_elements": computing.NumberOfElements(),
        "predictor_conditions": computing.NumberOfConditions(),
    }
