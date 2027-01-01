import os
import numpy as np
import pandas as pd

import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.FluidDynamicsApplication
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.PoromechanicsApplication as KP

from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(case_dir)

    with open("ProjectParameters.json", "r") as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    parameters["solver_settings"]["time_step"].SetDouble(0.01)
    parameters["problem_data"]["end_time"].SetDouble(1000.0)

    model = KratosMultiphysics.Model()
    simulation = PoromechanicsAnalysis(model, parameters)
    simulation.Initialize()

    mp = simulation._GetSolver().GetComputingModelPart()
    node11 = mp.Nodes[11]

    records = [
        {
            "Temps": 0.0,
            "Pl": node11.GetSolutionStepValue(KP.LIQUID_PRESSURE),
            "Pg": node11.GetSolutionStepValue(KP.GAS_PRESSURE),
        }
    ]

    dt = 0.01
    dt_max = 1.0
    growth_factor = 1.25
    target_snapshots = [25.0, 100.0, 500.0, 1000.0]

    while simulation.time < 1000.0 - 1e-8:
        next_snap = None
        for snap in target_snapshots:
            if snap > simulation.time + 1e-8:
                next_snap = snap
                break

        if next_snap is not None and simulation.time + dt > next_snap:
            dt = next_snap - simulation.time

        mp.ProcessInfo[KratosMultiphysics.DELTA_TIME] = dt
        simulation.time = simulation._GetSolver().AdvanceInTime(simulation.time)
        simulation.InitializeSolutionStep()
        simulation._GetSolver().Predict()
        simulation._GetSolver().SolveSolutionStep()
        simulation.FinalizeSolutionStep()

        for snap in target_snapshots:
            if abs(simulation.time - snap) < 1e-6:
                print(f">>> Reached snapshot t = {snap} s! Writing GiD output...")
                simulation.OutputSolutionStep()

        pl_11 = node11.GetSolutionStepValue(KP.LIQUID_PRESSURE)
        pg_11 = node11.GetSolutionStepValue(KP.GAS_PRESSURE)
        records.append({"Temps": simulation.time, "Pl": pl_11, "Pg": pg_11})

        dt = min(dt_max, dt * growth_factor)

    simulation.Finalize()

    df_timeseries = pd.DataFrame(records)
    csv_path = os.path.join(case_dir, "Kratos_node11_timeseries.csv")
    df_timeseries.to_csv(csv_path, index=False)
    print(f"Done! Saved {len(df_timeseries)} time steps to {csv_path}")


if __name__ == "__main__":
    main()
