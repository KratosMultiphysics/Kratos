"""Export the structured North footing mesh and material card from the Kratos driver."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
import hardening_soil_footing as north


def export_case(path, divisions, extent, bottom, grading_depth, floor, refine_depth):
    model = north.Kratos.Model()
    domain = model.CreateModelPart("Domain")
    domain.ProcessInfo[north.Kratos.DOMAIN_SIZE] = 3
    north.generate_mesh(domain, divisions, extent, bottom, refine_depth)
    xy = sorted({node.X for node in domain.Nodes})
    depth = sorted({-node.Z for node in domain.Nodes})
    if (
        len(xy) ** 2 * len(depth) != domain.NumberOfNodes()
        or (len(xy) - 1) ** 2 * (len(depth) - 1) != domain.NumberOfElements()
    ):
        raise ValueError("Expected a complete North footing grid")

    sand = north.material_parameters("Grade", floor, grading_depth)["properties"][0][
        "Material"
    ]["Variables"]
    clay = north.material_parameters("K0", floor, grading_depth)["properties"][1][
        "Material"
    ]["Variables"]
    if (
        sand["GEO_DRAINAGE_TYPE"] != "CONSTANT_PW_FIELD"
        or sand["BIOT_COEFFICIENT"] != 1.0
        or sand["GEO_STRESS_DEPENDENCY_EXPONENT"] != 0.5
        or "GEO_PRECONSOLIDATION_STRESS" in sand
        or "GEO_HS_CRITICAL_VOID_RATIO" in sand
    ):
        raise ValueError(
            "Unsupported drainage, exponent, preloading or dilatancy cutoff"
        )
    values = [
        sand[name]
        for name in (
            "GEO_HS_E50_REF",
            "GEO_HS_EOED_REF",
            "GEO_HS_EUR_REF",
            "POISSON_UNLOADING_RELOADING",
            "GEO_COHESION",
            "GEO_FRICTION_ANGLE",
            "GEO_DILATANCY_ANGLE",
            "GEO_HS_FAILURE_RATIO",
            "GEO_PRESSURE_REFERENCE",
            "K0_NC",
        )
    ]
    with path.open("w", encoding="utf-8") as stream:
        print(
            "North1",
            len(xy),
            len(depth),
            divisions,
            depth.index(north.WATER_TABLE),
            depth.index(north.SAND_DEPTH),
            file=stream,
        )
        print(*xy, file=stream)
        print(*depth, file=stream)
        print(
            north.SAND_UNIT_WEIGHT,
            north.SATURATED_UNIT_WEIGHT - north.GRAVITY,
            north.CLAY_UNIT_WEIGHT - north.GRAVITY,
            north.OVERBURDEN,
            north.FOOTING_PRESSURE,
            north.SAND_UNIT_WEIGHT * grading_depth,
            file=stream,
        )
        print(clay["YOUNG_MODULUS"], clay["POISSON_RATIO"], clay["K0_NC"], file=stream)
        print(*values, -sand["GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS"], file=stream)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--divisions", type=int, default=9)
    parser.add_argument("--extent", type=float, default=24.0)
    parser.add_argument("--bottom", type=float, default=24.0)
    parser.add_argument("--grading-depth", type=float, default=1.0)
    parser.add_argument("--floor", type=float)
    parser.add_argument("--refine-depth", action="store_true")
    export_case(**vars(parser.parse_args()))
