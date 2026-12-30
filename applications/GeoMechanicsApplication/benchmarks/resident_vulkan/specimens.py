"""Read the drained Kratos GeoMechanics regressions and export Vulkan models."""

import argparse
import json
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.GeoMechanicsApplication

from cases import X, Y, Z
from kratos_io import from_model_part

TESTS = Path(__file__).resolve().parents[2] / "tests"


def specimen(law, dim, hardening_card=None, sealed=False):
    soft = law in ("SS", "SSC", "HS", "HSS")
    if soft:
        folder = TESTS / "soft_soil"
        mesh = "3D" if dim == 3 else "PlaneStrain"
        card = "SS.json" if hardening_card else f"{law}.json"
    else:
        folder = (
            TESTS
            / "cam_clay_tests"
            / ("three_dimensional" if dim == 3 else "plane_strain")
        )
        mesh = "mesh"
        card = f"MaterialParameters_{law}.json"
    params = json.loads((folder / "ProjectParameters.json").read_text())
    props = json.loads((folder / card).read_text())["properties"][0]["Material"][
        "Variables"
    ]
    model = KM.Model()
    part = model.CreateModelPart("PorousDomain")
    part.ProcessInfo[KM.DOMAIN_SIZE] = dim
    part.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    part.AddNodalSolutionStepVariable(KM.WATER_PRESSURE)
    KM.ModelPartIO(str(folder / mesh)).ReadModelPart(part)
    steps = round(1 / params["solver_settings"]["time_stepping"]["time_step"])
    stress = -props["INITIAL_STRESS_VECTOR"][1]
    top = [p.Id for p in part.GetSubModelPart("Top").Nodes]
    fixed = [[p.Id, Y] for p in part.GetSubModelPart("Base").Nodes]
    stage = {
        "name": "Sustained 105 kPa" if soft else "Axial compression",
        "duration": 1.0,
        "steps": steps,
        "sudden": True,
        "line_search": False,
        "extrapolate": False,
        "absolute_tolerance": 2.0e-5,
        "relative_tolerance": 1.0e-6,
    }
    if soft:
        material = {
            "law": "soft_soil" if law == "SS" else "soft_soil_creep",
            "lambda": props["GEO_MODIFIED_COMPRESSION_INDEX"],
            "kappa": props["GEO_MODIFIED_SWELLING_INDEX"],
            "nu": props["POISSON_RATIO"],
            "phi": props["GEO_FRICTION_ANGLE"],
            "psi": props["GEO_DILATANCY_ANGLE"],
            "cohesion": props["GEO_COHESION"],
            "M": props["GEO_COMPRESSION_CAP_SIZE"],
            "pc": stress,
            "k0": 1.0,
        }
        if law == "SSC":
            material.update(
                mu=props["GEO_MODIFIED_CREEP_INDEX"],
                tau=props["GEO_CREEP_REFERENCE_TIME"],
            )
        if hardening_card:
            material = dict(hardening_card)
        if sealed:
            n = props["POROSITY"]
            material["hydraulics"] = {
                "mobility": [props["PERMEABILITY_XX"] / 9.81] * dim,
                "compressibility": n / props["BULK_MODULUS_FLUID"]
                + (1 - n) / props["BULK_MODULUS_SOLID"],
            }
        load = params["processes"]["loads_process_list"][0]["Parameters"]["value"][0]
        stage["loads"] = [[p, Y, -load / len(top)] for p in top]
        fixed += [
            [p.Id, field] for p in part.Nodes for field in ([X, Z] if dim == 3 else [X])
        ]
    else:
        material = {
            "law": "cam_clay" if law == "CC" else "modified_cam_clay",
            "lambda": props["NORMAL_COMPRESSION_SLOPE"],
            "kappa": props["SWELLING_SLOPE"],
            "M": props["CRITICAL_STATE_LINE"],
            "pc": props["PRE_CONSOLIDATION_STRESS"],
            "shear": props["SHEAR_MODULUS"],
            "k0": 1.0,
        }
        fixed += [[p.Id, X] for p in part.GetSubModelPart("Sides").Nodes]
        stage["prescribed"] = [[p, Y, -0.02] for p in top]
        if dim == 3:
            fixed += [[p.Id, Z] for p in part.GetSubModelPart("Back").Nodes]
            stage["loads"] = [
                [p.Id, field, -stress / 4]
                for p in part.Nodes
                for field, coordinate in ((X, p.X), (Z, p.Z))
                if coordinate == 1
            ]
    data = from_model_part(
        part,
        {1: material},
        [stage],
        fixed=fixed,
        conditions_as_loads=True,
        vertical_axis=1,
        pressure_scale=1000.0 if sealed else 1.0,
    )
    data["blocks"][0]["vertical"] = stress
    data["write_points"] = True
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    for name in ("SS", "SSC", "CC", "MCC"):
        for dimension in (2, 3):
            case = specimen(name, dimension)
            (args.folder / f"{name}{dimension}.json").write_text(
                json.dumps(case, indent=2) + "\n"
            )
