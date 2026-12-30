"""One-metre oedometer under a sustained normal load. Units are m, kPa and days."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import KratosMultiphysics as Kratos
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis

DIRECTORY = Path(__file__).resolve().parent
DIMENSIONS = ("PlaneStrain", "Axisymmetric", "3D")


def run_stage(model, law, dimension, start=0.0, end=1.0, water_pressure=0.0, reset_totals=False):
    project = json.loads((DIRECTORY / "ProjectParameters.json").read_text())
    project["problem_data"].update(start_time=start, end_time=end)
    solver = project["solver_settings"]
    solver["model_import_settings"]["input_filename"] = str(DIRECTORY / dimension)
    solver["reset_totals"] = reset_totals
    constraints = project["processes"]["constraints_process_list"]
    if water_pressure is None:
        constraints.pop()  # sealed boundaries
    else:
        constraints[-1]["Parameters"]["value"] = water_pressure

    materials = json.loads((DIRECTORY / f"{law}.json").read_text())
    material = materials["properties"][0]["Material"]
    name = material["constitutive_law"]["name"]
    material["constitutive_law"]["name"] = name.replace("PlaneStrain", dimension)
    if dimension == "3D":
        solver["domain_size"] = 3
        variables = material["Variables"]
        variables.update(PERMEABILITY_ZZ=variables["PERMEABILITY_XX"], PERMEABILITY_YZ=0.0, PERMEABILITY_ZX=0.0)
        variables["INITIAL_STRESS_VECTOR"].extend([0.0, 0.0])

    with TemporaryDirectory() as directory:
        filename = Path(directory) / "MaterialParameters.json"
        filename.write_text(json.dumps(materials))
        solver["material_import_settings"]["materials_filename"] = str(filename)
        GeoMechanicsAnalysis(model, Kratos.Parameters(json.dumps(project))).Run()
    return model["PorousDomain"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("law", choices=("SS", "SSC"))
    parser.add_argument("dimension", choices=DIMENSIONS)
    parser.add_argument("--sealed", action="store_true")
    args = parser.parse_args()
    domain = Kratos.Model()
    part = run_stage(domain, args.law, args.dimension, water_pressure=None if args.sealed else 0.0)
    top = part.GetNode(3)
    print(f"Settlement { -top.GetSolutionStepValue(Kratos.DISPLACEMENT_Y):.8g} m")
    print(f"Excess pressure { -top.GetSolutionStepValue(Kratos.WATER_PRESSURE):.8g} kPa")
