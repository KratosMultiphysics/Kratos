"""Independent FP64 full Kratos runs for the drained specimen comparisons."""

import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import KratosMultiphysics as KM
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import (
    GeoMechanicsAnalysis,
)

from specimens import TESTS


class InitialStressAnalysis(GeoMechanicsAnalysis):
    def ModifyInitialGeometry(self):
        super().ModifyInitialGeometry()
        # UPwBaseElement initializes HardeningSoilLaw from its stress vector.
        # Set it before the element clones the law during Initialize.
        part = self.model["PorousDomain"]
        for element in part.Elements:
            initial = element.Properties[KM.INITIAL_STRESS_VECTOR]
            values = [
                KM.Vector(initial)
                for _ in range(element.GetGeometry().IntegrationPointsNumber())
            ]
            element.SetValuesOnIntegrationPoints(
                KM.CAUCHY_STRESS_VECTOR, values, len(initial), part.ProcessInfo
            )


def solve(law, dim, threads, sealed=False):
    hardening = law in ("HS", "HSS")
    soft = law in ("SS", "SSC") or hardening
    if soft:
        folder = TESTS / "soft_soil"
        mesh, card = (
            ("PlaneStrain" if dim == 2 else "3D"),
            ("SS.json" if hardening else f"{law}.json"),
        )
    else:
        folder = (
            TESTS
            / "cam_clay_tests"
            / ("plane_strain" if dim == 2 else "three_dimensional")
        )
        mesh, card = "mesh", f"MaterialParameters_{law}.json"
    data = json.loads((folder / "ProjectParameters.json").read_text())
    data["problem_data"]["number_of_threads"] = threads
    solver = data["solver_settings"]
    solver["model_import_settings"]["input_filename"] = str(folder / mesh)
    solver["domain_size"] = dim
    table = json.loads((folder / card).read_text())
    if hardening:
        folder_hs = TESTS / "test_element_lab" / "hardening_soil"
        suffix = "SmallStrain" if law == "HSS" else ""
        source = folder_hs / f"MaterialParametersHardeningSoil{suffix}_{dim}d.json"
        material = json.loads(source.read_text())["properties"][0]["Material"]
        entry = table["properties"][0]["Material"]
        old = entry["Variables"]
        props = material["Variables"]
        props.update(
            {
                k: v
                for k, v in old.items()
                if k.startswith(("BULK_", "PERMEABILITY_", "DENSITY_"))
                or k
                in (
                    "POROSITY",
                    "GEO_DRAINAGE_TYPE",
                    "BIOT_COEFFICIENT",
                    "DYNAMIC_VISCOSITY",
                )
            }
        )
        k0 = props["K0_NC"]
        props["INITIAL_STRESS_VECTOR"] = [-100 * k0, -100.0, -100 * k0, 0.0]
        table["properties"][0]["Material"] = material
    if sealed:
        constraints = data["processes"]["constraints_process_list"]
        constraints[:] = [
            r
            for r in constraints
            if r["Parameters"]["variable_name"] != "WATER_PRESSURE"
        ]
    if soft and dim == 3:
        mat = table["properties"][0]["Material"]
        name = mat["constitutive_law"]["name"]
        mat["constitutive_law"]["name"] = name.replace("PlaneStrain", "3D")
        props = mat["Variables"]
        props.update(
            PERMEABILITY_ZZ=props["PERMEABILITY_XX"],
            PERMEABILITY_YZ=0.0,
            PERMEABILITY_ZX=0.0,
        )
        props["INITIAL_STRESS_VECTOR"].extend([0.0, 0.0])
    with TemporaryDirectory() as directory:
        filename = Path(directory) / "MaterialParameters.json"
        filename.write_text(json.dumps(table))
        solver["material_import_settings"]["materials_filename"] = str(filename)
        settings = KM.Parameters(json.dumps(data))
        model = KM.Model()
        start = perf_counter()
        analysis = (
            InitialStressAnalysis(model, settings)
            if hardening
            else GeoMechanicsAnalysis(model, settings)
        )
        analysis.Initialize()
        initialized = perf_counter()
        actual = KM.ParallelUtilities.GetNumThreads()
        if actual != threads:
            raise RuntimeError(
                f"Requested {threads} workers but Kratos is using {actual}"
            )
        analysis.RunSolutionLoop()
        solved = perf_counter()
        analysis.Finalize()
        elapsed = perf_counter() - start
    part = model["PorousDomain"]
    element = part.GetElement(1)
    stress = element.CalculateOnIntegrationPoints(
        KM.CAUCHY_STRESS_VECTOR, part.ProcessInfo
    )
    state = element.CalculateOnIntegrationPoints(
        KM.KratosGlobals.GetVariable("STATE_VARIABLES"), part.ProcessInfo
    )
    return {
        "workers": actual,
        "elapsed_s": elapsed,
        "loop_s": solved - initialized,
        "steps": part.ProcessInfo[KM.STEP],
        "stress": [list(s) for s in stress],
        "state": [list(s) for s in state],
        "nodes": [
            [
                n.Id,
                *list(n.GetSolutionStepValue(KM.DISPLACEMENT))[:dim],
                *list(n.GetSolutionStepValue(KM.REACTION))[:dim],
                n.GetSolutionStepValue(KM.WATER_PRESSURE),
            ]
            for n in part.Nodes
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument(
        "--hardening", action="store_true", help="Load-controlled HS and HS-Small tests"
    )
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    KM.ParallelUtilities.SetNumThreads(args.threads)
    for rep in range(args.repeats + 1):
        for law in ("HS", "HSS") if args.hardening else ("SS", "SSC", "CC", "MCC"):
            for dim in (2, 3):
                for sealed in (False, True) if args.hardening else (False,):
                    data = solve(law, dim, args.threads, sealed)
                    tag = f"{law}{dim}"
                    if args.hardening:
                        tag += "-sealed" if sealed else "-load"
                    print(
                        f"RESULT {tag} trial={rep} threads={data['workers']} total={data['elapsed_s']:.8g}",
                        flush=True,
                    )
                    (args.folder / f"{tag}-{rep}.json").write_text(
                        json.dumps(data, allow_nan=False) + "\n"
                    )


if __name__ == "__main__":
    main()
