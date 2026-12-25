"""Generate RVE reference data with a build of the pre-refactor Kratos revision.

Run this script with Kratos on the Python path. It writes test_data/rve_legacy_reference.json.
"""

import argparse
from contextlib import contextmanager
import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import KratosMultiphysics as KM
import KratosMultiphysics.DEMApplication as DEM
from KratosMultiphysics.KratosUnittest import WorkFolderScope


REFERENCE_REVISION = "7fea1fe62a662772b4f49174cd4b6aaba1b27c19"
REFERENCE_FILE = Path(__file__).resolve().parent / "test_data" / "rve_legacy_reference.json"
TIME_STEP = 1e-5
COMPRESSION_STEPS = 500
PLATEN_SPEED = 0.4  # m/s, downward
COMPRESSION_CASES = {
    "yielding": {"penalty": 1e11, "yield_stress": 100.0},
    "elastic": {"penalty": 1e11, "yield_stress": 100000.0},
    "zero_penalty": {"penalty": 0.0, "yield_stress": 100.0},
}
FEM_PART = "Structure.Parts_Solid_Solid_Auto1"


@contextmanager
def rve_parameters(steps, platen_speed=None, yield_stress=None):
    source = Path(__file__).resolve().parent / "Elasto-plastic RVE test"
    # Allow for roundoff from repeated time increments.
    end_time = (steps - 0.01) * TIME_STEP
    with TemporaryDirectory() as temporary_directory:
        case = Path(temporary_directory) / "rve"
        shutil.copytree(source, case)
        with WorkFolderScope(str(case), __file__):
            fem_file = Path("fem/ProjectParametersFEM.json")
            fem = json.loads(fem_file.read_text())
            fem["problem_data"].update(end_time=end_time, echo_level=0)
            fem["solver_settings"]["echo_level"] = 0
            fem["solver_settings"]["time_stepping"]["time_step"] = TIME_STEP
            fem["output_processes"] = {}
            fem_file.write_text(json.dumps(fem))

            dem_file = Path("dem/ProjectParametersDEM.json")
            dem = json.loads(dem_file.read_text())
            dem.update(FinalTime=end_time, MaxTimeStep=TIME_STEP, post_vtk_option=False,
                       ContactMeshOption=False, OutputTimeStep=1.0, GraphExportFreq=1.0,
                       VelTrapGraphExportFreq=1.0)
            if platen_speed is not None:
                loads = dem["processes"]["loads_process_list"]
                del loads[1:]
                platen = loads[0]["Parameters"]
                platen["interval"] = [0.0, "End"]
                platen["velocity_constraints_settings"]["value"] = [0.0, -platen_speed, 0.0]
            dem_file.write_text(json.dumps(dem))

            if yield_stress is not None:
                materials_file = Path("StructuralMaterials.json")
                materials = json.loads(materials_file.read_text())
                variables = materials["properties"][0]["Material"]["Variables"]
                variables.update(YOUNG_MODULUS=250000.0, YIELD_STRESS_COMPRESSION=yield_stress,
                                 YIELD_STRESS_TENSION=yield_stress)
                materials_file.write_text(json.dumps(materials))

            parameters = json.loads(Path("compression_dem_fem.json").read_text())
            parameters["problem_data"].update(end_time=end_time, print_colors=False)
            yield parameters


def read_physical_response(solver):
    import KratosMultiphysics.ConstitutiveLawsApplication as CLA

    fem = solver.solver_wrappers["structure"].model[FEM_PART]
    platen = solver.solver_wrappers["dem"].model["RigidFacePart.DEM-FEM-Wall_movingplate"]
    axial_stresses = [stress[1] for element in fem.Elements for stress in
                      element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, fem.ProcessInfo)]
    plastic_strains = [math.hypot(*strain) for element in fem.Elements for strain in
                       element.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR, fem.ProcessInfo)]
    if not all(math.isfinite(value) for value in axial_stresses + plastic_strains):
        raise ValueError("Non-finite RVE stress or plastic strain.")
    return {
        "platen_displacement": math.fsum(node.Y - node.Y0 for node in platen.Nodes) / platen.NumberOfNodes(),
        "platen_contact_force": math.fsum(node.GetSolutionStepValue(DEM.ELASTIC_FORCES)[1]
                                         for node in platen.Nodes),
        "minimum_axial_stress": min(axial_stresses),
        "maximum_absolute_axial_stress": max(map(abs, axial_stresses)),
        "maximum_plastic_strain": max(plastic_strains),
    }


def run_legacy_case(penalty, yield_stress):
    import KratosMultiphysics.ConstitutiveLawsApplication
    import KratosMultiphysics.DEMFEMVolumeCouplingApplication
    from KratosMultiphysics.CoSimulationApplication.co_simulation_analysis import CoSimulationAnalysis

    with rve_parameters(COMPRESSION_STEPS, PLATEN_SPEED, yield_stress) as parameters:
        operation = parameters["solver_settings"]["coupling_operations"]["compute_nodal_force_process"]
        operation["penalty_max"] = penalty
        operation["timestep"] = TIME_STEP
        operation["force_end_time"] = parameters["problem_data"]["end_time"]
        simulation = CoSimulationAnalysis(KM.Parameters(json.dumps(parameters)))
        simulation.Initialize()
        try:
            simulation.RunSolutionLoop()
            if simulation.step != COMPRESSION_STEPS or not math.isclose(
                simulation.time, COMPRESSION_STEPS * TIME_STEP, abs_tol=1e-12, rel_tol=0.0
            ):
                raise RuntimeError(f"Unexpected RVE endpoint at step {simulation.step}, time {simulation.time}.")
            return read_physical_response(simulation._GetSolver())
        finally:
            simulation.Finalize()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=REFERENCE_FILE)
    args = parser.parse_args()
    KM.ParallelUtilities.SetNumThreads(2)
    reference = {
        "reference_revision": REFERENCE_REVISION,
        "description": "500-step short RVE run through the pre-refactor mapper and coupling-operation path",
        "time_step": TIME_STEP,
        "steps": COMPRESSION_STEPS,
        "platen_speed": PLATEN_SPEED,
        "threads": 2,
        "cases": {name: run_legacy_case(**settings) for name, settings in COMPRESSION_CASES.items()},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(reference, indent=4, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
