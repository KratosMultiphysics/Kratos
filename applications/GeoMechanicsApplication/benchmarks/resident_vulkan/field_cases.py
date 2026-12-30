"""Export the two Area IV reconstructions from the archived study inputs.

Only the time coordinates of prior solution histories are used to match
accepted construction dates. No measured or simulated response enters a case.
"""

import argparse
import csv
import json
import math
from pathlib import Path

from cases import X, Y

WATER = "WATER_PRESSURE"
GRAVITY = 9.81


def interpolate(t, x, y):
    if t <= x[0]:
        return y[0]
    for i in range(1, len(x)):
        if t <= x[i]:
            return y[i - 1] + (y[i] - y[i - 1]) * (t - x[i - 1]) / (x[i] - x[i - 1])
    return y[-1]


def soft_layers(folder, law):
    path = folder / "fields" / f"P1_{law}_base.json"
    for row in json.loads(path.read_text())["properties"]:
        props = row["Material"]["Variables"]
        nu = props["POISSON_RATIO"]
        porosity = props["POROSITY"]
        if "YOUNG_MODULUS" in props:
            mat = {"law": "elastic", "young": props["YOUNG_MODULUS"], "nu": nu}
            vertical = 0
        else:
            la = props["GEO_MODIFIED_COMPRESSION_INDEX"]
            ka = props["GEO_MODIFIED_SWELLING_INDEX"]
            k0 = props["K0_NC"]
            vertical = -props["INITIAL_STRESS_VECTOR"][1]
            eta = 3 * (1 - k0) / (1 + 2 * k0)
            shear = 2 * la / ka / 3 - 2 * eta * (1 + nu) / (9 * (1 - 2 * nu))
            m2 = eta * eta + 2 * eta * (la / ka - 1) / shear
            p = vertical * (1 + 2 * k0) / 3
            cap = props["OCR"] * (p + ((1 - k0) * vertical) ** 2 / (m2 * p))
            mat = {
                "law": "soft_soil" if law == "SS" else "soft_soil_creep",
                "lambda": la,
                "kappa": ka,
                "nu": nu,
                "phi": props["GEO_FRICTION_ANGLE"],
                "psi": props["GEO_DILATANCY_ANGLE"],
                "M": math.sqrt(m2),
                "k0": k0,
                "pc": cap,
            }
            if law == "SSC":
                mat.update(
                    mu=props["GEO_MODIFIED_CREEP_INDEX"],
                    tau=props["GEO_CREEP_REFERENCE_TIME"],
                )
        mat["hydraulics"] = {
            "mobility": [
                props["PERMEABILITY_" + i] / props["DYNAMIC_VISCOSITY"]
                for i in ("XX", "YY")
            ],
            "compressibility": (1 - porosity) / props["BULK_MODULUS_SOLID"]
            + porosity / props["BULK_MODULUS_FLUID"],
        }
        yield mat, vertical


def cam_layers(folder, law):
    slope = 6 * (1 - 0.635) / (3 - (1 - 0.635))
    with (folder / f"P1_{law}_base_layers.csv").open() as stream:
        for row in csv.DictReader(stream):
            e, k, k0, vertical = (
                float(row[name]) for name in ("e", "kv", "K0", "vertical")
            )
            if not row["lam"]:
                mat = {"law": "elastic", "young": 8000.0, "nu": 0.35, "k0": k0}
                factor = 0.0
            else:
                mean = vertical * (1 + 2 * k0) / 3
                ratio = vertical * (1 - k0) / (slope * mean)
                cap = mean * float(row["pc_vertical"]) / vertical
                cap *= math.exp(ratio) if law == "CC" else 1 + ratio**2
                mat = {
                    "law": "cam_clay" if law == "CC" else "modified_cam_clay",
                    "lambda": float(row["lam"]) / (1 + e),
                    "kappa": float(row["kap"]) / (1 + e),
                    "M": slope,
                    "k0": k0,
                    "pc": cap,
                    "nu": 0.15,
                }
                factor = math.log(10) * (1 + e) / (e / 2)
            mat["hydraulics"] = {
                "mobility": [k / GRAVITY] * 2,
                "compressibility": (1 / 1.0e8 + e / 2.2e6) / (1 + e),
                "permeability_factor": factor,
            }
            yield mat, vertical


def surface(x, day, soft):
    # The feedback term depends on the last accepted settlement. The GPU
    # evaluates it once per lift, before Newton, including during load holds.
    if soft:
        q = interpolate(day, [0, 0.001, 5, 23, 26, 42, 51], [0, 0, 5, 5, 14, 14, 27])
    else:
        q = interpolate(day, [0, 1, 16, 18, 33, 43], [0, 5.4, 5.4, 14.4, 14.4, 27])
    for i, (r0, r1) in enumerate(zip(x, x[1:])):
        if r0 >= 17.5:
            continue
        mids = [] if soft else [r for r in (17.5 - 1.5 * q / 18, 17.5) if r0 < r < r1]
        breaks = [r0, *mids, r1]
        for a, b in zip(breaks, breaks[1:]):
            for u in [-1 / math.sqrt(3), 1 / math.sqrt(3)]:
                r = (a + b) / 2 + (b - a) / 2 * u
                t = (r - r0) / (r1 - r0)
                for j, w in enumerate((1 - t, t)):
                    weight = math.pi * r * (b - a) * w
                    if soft:
                        for k, h in enumerate((1 - t, t)):
                            pressure = q * max(0, min(1, (17.5 - x[i + k]) / 2.25))
                            yield [
                                i + 1 + j,
                                i + 1 + k,
                                i + 1 + k,
                                0.0,
                                weight * h,
                                pressure,
                                GRAVITY,
                            ]
                    else:
                        pressure = min(q, max(0.0, 12 * (17.5 - r)))
                        yield [i + 1 + j, i + 1, i + 2, t, weight, pressure, GRAVITY]


def area_iv(folder, law):
    soft = law in ("SS", "SSC")
    if soft:
        x = [
            0.0,
            3.0,
            6.0,
            9.0,
            12.0,
            14.0,
            15.25,
            16.375,
            17.5,
            19.0,
            21.0,
            24.0,
            28.0,
            33.0,
            39.0,
            48.0,
            60.0,
        ]
        z = [
            0.0,
            0.5,
            1.0,
            1.5,
            2.0,
            2.5,
            3.0,
            4.0,
            5.0,
            6.0,
            7.0,
            8.0,
            9.0,
            10.0,
            11.0,
            11.5,
            12.0,
        ]
        layers = soft_layers(folder, law)
        schedule = folder / "fields" / f"P1_{law}_base.csv"
    else:
        x = [
            0.0,
            2.0,
            4.0,
            6.0,
            8.0,
            10.0,
            12.0,
            14.0,
            15.25,
            16.0,
            17.0,
            17.5,
            18.0,
            19.0,
            21.0,
            24.0,
            28.0,
            34.0,
            42.0,
            52.0,
            65.0,
        ]
        z = [
            0.0,
            0.5,
            1.0,
            1.5,
            2.0,
            2.5,
            3.0,
            3.5,
            4.0,
            5.0,
            6.0,
            7.0,
            7.5,
            8.0,
            9.0,
            10.0,
            11.0,
            11.5,
            12.0,
        ]
        layers = cam_layers(folder, law)
        schedule = folder / f"P1_{law}_base.csv"
    nx = len(x)
    nodes, fixed, blocks, stages, capture = [], [], [], [], []
    materials = {}
    for j, d in enumerate(z):
        for i, r in enumerate(x):
            p = 1 + i + j * nx
            nodes.append([p, r, d])
            if i in (0, nx - 1):
                fixed.append([p, X])
            if j == len(z) - 1:
                fixed.append([p, Y])
            if j in (0, len(z) - 1):
                fixed.append([p, WATER])
            if i == 0:
                capture.extend([[p, Y], [p, WATER]])
    for j, (props, vertical) in enumerate(layers):
        materials[str(j)] = props
        cells = [
            [p, p + 1, p + nx + 1, p + nx] for p in range(1 + j * nx, (j + 1) * nx)
        ]
        blocks.append(
            {
                "material": str(j),
                "geometry": "Quadrilateral2D4",
                "connectivity": cells,
                "vertical": vertical,
            }
        )
    if len(blocks) != len(z) - 1:
        raise ValueError("Expected one material card per layer")
    with schedule.open() as stream:
        days = [float(row["day"]) for row in csv.DictReader(stream)]
    last = 0.0 if soft else -1.0
    for t in days:
        stages.append(
            {
                "name": f"Day {t:g}",
                "duration": t - last,
                "steps": 1,
                "sudden": True,
                "rebuild": False,
                "line_search": False,
                "relative_tolerance": 2.0e-5,
                "absolute_tolerance": 0.01,
                "surface_load": list(surface(x, t, soft)),
            }
        )
        last = t
    return {
        "dimension": 2,
        "axisymmetric": True,
        "fields": [X, Y, WATER],
        "nodes": nodes,
        "materials": materials,
        "blocks": blocks,
        "stages": stages,
        "pressure_scale": 100.0,
        "capture": capture,
        "fixed": fixed,
        "depth": z,
        "days": days,
        "write_fields": True,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--soft-study", type=Path, required=True)
    parser.add_argument("--cam-study", type=Path, required=True)
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    for name in ("SS", "SSC", "CC", "MCC"):
        case = area_iv(
            args.soft_study if name.startswith("S") else args.cam_study, name
        )
        (args.folder / f"P1-{name}.json").write_text(
            json.dumps(case, allow_nan=False, separators=(",", ":")) + "\n"
        )
