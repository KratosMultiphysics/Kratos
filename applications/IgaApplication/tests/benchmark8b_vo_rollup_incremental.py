"""Benchmark 8 roll-up with rotation increments re-centered at each Newton iteration.

Compare 50, 100 and 200 load increments on the same mesh. Record load checkpoints
through two full turns and restart the one-turn calculation at 60% load.
"""
import json
import math
from pathlib import Path

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
from KratosMultiphysics.IgaApplication.timoshenko_beam_step_controller import TimoshenkoBeamStepController
from test_isogeometric_timoshenko_beam import create_beam, DOFS

LENGTH, YOUNG, POISSON = 10.0, 1e6, 0.25
HEIGHT, WIDTH = 0.15, 0.10
M_SINGLE = 2.0 * math.pi * YOUNG * WIDTH * HEIGHT**3 / (12.0 * LENGTH)


def make_controller(part):
    settings = KM.Parameters('''{
        "relative_tolerance": 1e-10, "absolute_tolerance": 1e-8,
        "max_iteration": 150,
        "reform_dofs_at_each_step": false, "compute_reactions": true,
        "move_mesh": false
    }''')
    strategy = IGA.TimoshenkoBeamNewtonRaphsonStrategy(
        part, KM.SkylineLUFactorizationSolver(), settings)
    strategy.SetEchoLevel(0)
    strategy.Check()
    strategy.Initialize()
    return TimoshenkoBeamStepController(strategy)


def build_problem(spans=1):
    model, part, curve, nodes, prop = create_beam(
        spans=spans, degree=7, length=LENGTH, thickness=HEIGHT, full_integration=True)
    area = WIDTH * HEIGHT
    short_side, long_side = sorted((WIDTH, HEIGHT))
    torsion = long_side * short_side**3 * (
        1.0 / 3.0 - 0.21 * short_side / long_side
        * (1.0 - short_side**4 / (12.0 * long_side**4)))
    for variable, value in (
            (KM.YOUNG_MODULUS, YOUNG), (KM.POISSON_RATIO, POISSON),
            (IGA.CROSS_AREA, area), (IGA.I_N, WIDTH * HEIGHT**3 / 12.0),
            (IGA.I_V, HEIGHT * WIDTH**3 / 12.0), (IGA.I_T, torsion),
            (IGA.TIMOSHENKO_SHEAR_AREA_2, 5.0 * area / 6.0),
            (IGA.TIMOSHENKO_SHEAR_AREA_3, 5.0 * area / 6.0)):
        prop.SetValue(variable, value)
    prop.SetValue(IGA.N_0, KM.Vector([0.0, 0.0, 1.0]))
    for variable in DOFS:
        nodes[0].Fix(variable)
    condition = part.CreateNewCondition("TimoshenkoBeamPointMomentCondition3D1N", 1,
                                        [nodes[len(nodes) - 1].Id], prop)
    condition.SetValue(KM.MOMENT, [0.0, 0.0, 0.0])
    return model, part, curve, make_controller(part)


def committed_states(part):
    return np.array([np.array(IGA.TimoshenkoBeamRotationStateUtility.GetCommittedState(element, 0))
                     for element in part.Elements])


def check_so3(part):
    states = committed_states(part)
    lam, derivative = states[:, :3, :], states[:, 3:, :]
    transpose = np.swapaxes(lam, 1, 2)
    orthogonality = float(np.max(np.abs(transpose @ lam - np.eye(3))))
    determinant = float(np.max(np.abs(np.linalg.det(lam) - 1.0)))
    derivative_error = float(np.max(np.abs(transpose @ derivative
                                          + np.swapaxes(derivative, 1, 2) @ lam)))
    if max(orthogonality, determinant, derivative_error) > 1e-10:
        raise AssertionError("SO(3)/rotation derivative consistency failed")
    return [orthogonality, determinant, derivative_error]


def snapshot(part, fraction):
    """Normalize the tip displacement error by the undeformed beam length."""
    tip = part.GetNode(part.NumberOfNodes())
    displacement = np.array(tip.GetSolutionStepValue(KM.DISPLACEMENT))
    omega = 2.0 * math.pi * fraction
    exact = np.array([LENGTH * (math.sin(omega) / omega - 1.0),
                      LENGTH * (1.0 - math.cos(omega)) / omega, 0.0])
    directors = np.array([np.array(element.CalculateOnIntegrationPoints(
        KM.LOCAL_AXES_MATRIX, part.ProcessInfo)[0]) for element in part.Elements])
    strains = np.array([np.array(element.CalculateOnIntegrationPoints(
        IGA.TIMOSHENKO_GENERALIZED_STRAIN, part.ProcessInfo)[0]) for element in part.Elements])
    densities = np.array([element.CalculateOnIntegrationPoints(
        KM.STRAIN_ENERGY, part.ProcessInfo)[0] for element in part.Elements])
    spans = part.NumberOfElements() // 8
    gauss_weights = np.tile(np.polynomial.legendre.leggauss(8)[1], spans) * LENGTH / (2.0 * spans)
    return {"fraction": fraction, "omega": omega, "tip_displacement": displacement.tolist(),
            "tip_coordinates": (displacement + [LENGTH, 0.0, 0.0]).tolist(),
            "exact_tip_displacement": exact.tolist(),
            "tip_relative_error": float(np.linalg.norm(displacement - exact) / LENGTH),
            "directors": directors.tolist(), "curvature": strains[:, 3:].tolist(),
            "strain_energy": float(densities @ gauss_weights), "so3_errors": check_so3(part)}


def advance(part, controller, fractions):
    records = []
    for fraction in fractions:
        part.CloneTimeStep(float(fraction))
        part.GetCondition(1).SetValue(KM.MOMENT, [0.0, 0.0, fraction * M_SINGLE])
        if not controller.solve_step():
            raise AssertionError(f"Roll-up did not converge at M/M_single={fraction}")
        check_so3(part)
        records.append(snapshot(part, fraction))
    return records


def run(increments, turns=1.0, restart_at=None, spans=1):
    model, part, curve, controller = build_problem(spans)
    fractions = np.arange(1, round(increments * turns) + 1) / increments
    if restart_at is None:
        records = advance(part, controller, fractions)
    else:
        records = advance(part, controller, fractions[:restart_at])
        before = committed_states(part)
        serializer = KM.StreamSerializer()
        serializer.Save("Model", model)
        restarted_model = KM.Model()
        serializer.Load("Model", restarted_model)
        restarted_part = restarted_model.GetModelPart(part.Name)
        if not np.array_equal(before, committed_states(restarted_part)):
            raise AssertionError("Restart did not preserve committed history exactly")
        restarted_controller = make_controller(restarted_part)
        records += advance(restarted_part, restarted_controller, fractions[restart_at:])
    return records


def main():
    report = {"scheme": "standard-Newton iteration-level re-centering", "studies": {}}
    for increments in (50, 100, 200):
        report["studies"][str(increments)] = run(increments)[-1]
        print(increments, report["studies"][str(increments)]["tip_displacement"], flush=True)
    model, part, curve, controller = build_problem()
    fractions = sorted(set([i / 100 for i in range(1, 201)] + [0.501]))
    records = advance(part, controller, fractions)
    report["checkpoints"] = [record for record in records
                              if record["fraction"] in (0.5, 0.501, 0.6, 0.8, 1.0, 2.0)]
    report["restart_100"] = run(100, restart_at=60)[-1]
    destination = Path(__file__).with_name("benchmark8b_incremental_results.json")
    destination.write_text(json.dumps(report, indent=2))
    print(destination)


if __name__ == "__main__":
    main()
