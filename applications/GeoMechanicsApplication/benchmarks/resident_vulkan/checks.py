"""Check final and intermediate GPU values against independent FP64 histories."""

import math

SOILS = ("SS", "SSC", "CC", "MCC")
HARDENING = tuple(
    f"{law}{dim}-{mode}"
    for law in ("HS", "HSS")
    for dim in (2, 3)
    for mode in ("load", "sealed")
)
PATHS = ("HS3", "HSS3")
SMALL = tuple(f"{law}{dim}" for law in SOILS for dim in (2, 3)) + HARDENING
AREA_IV = tuple(f"P1-{law}" for law in SOILS)
TEXAS = ("n9", "g10", "g12")
SINGAPORE = tuple(f"sg{n}" for n in (1, 2, 3, 4, 5, 6, 8))
PRIMARY = SMALL + AREA_IV + ("n9", "sg1", "sg8")
CASES = SMALL + PATHS + AREA_IV + TEXAS + SINGAPORE

# Numerical regression limits in the named units. These do not specify
# engineering acceptance criteria or calibrate the soil laws.
LIMITS = {
    "stress_kPa": 0.01,
    "cap_kPa": 0.01,
    "displacement_mm": 0.001,
    "reaction_kN": 0.01,
    "hardening_strain": 1.0e-5,
    "creep_days": 1.0e-5,
    "memory_strain": 1.0e-6,
    "stiffness_ratio": 0.001,
    "void_ratio": 1.0e-5,
    "load_kN": 0.1,
    "inward_mm": 0.05,
    "down_mm": 0.05,
    "strut_kN_m": 1.0,
    "settlement_mm": 0.5,
    "pressure_kPa": 0.02,
    "profile_mm": 0.5,
    "profile_kPa": 0.02,
    "outflow_pct": 0.02,
    "balance_kN": 0.2,
    "fluid_residual_m3": 0.002,
}


def require(value, message):
    if not value:
        raise ValueError(message)


def difference(a, b):
    require(len(a) == len(b) and len(a) > 0, "Missing reference or result entries")
    return max(abs(x - y) for x, y in zip(a, b))


def station(records, fraction):
    step = min(records, key=lambda r: abs(r["fraction"] - fraction))
    require(abs(step["fraction"] - fraction) < 1.0e-7, "Requested station missing")
    return step


def specimen(tag, gpu, ref):
    dim = int(tag.split("-")[0][-1])
    fields = ["DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z"][:dim]
    nodes = {i: values for i, *values in ref["nodes"]}
    dofs = {(i, k): (value, r) for i, k, value, r in gpu["fields"]}
    sealed = tag.endswith("-sealed")
    require(len(dofs) == (dim + int(sealed)) * len(nodes), "Incomplete nodal fields")
    points = gpu["points"]
    require(
        len(points) == len(ref["state"]) == len(ref["stress"]), "Missing material point"
    )
    soft = tag.startswith("S")
    voigt = [0, 1, 2, 5, 3, 4] if dim == 3 else [0, 1, 2, 5]
    cap = 1 if tag in HARDENING else (0 if soft else 3)
    metrics = {
        "displacement_mm": 1000
        * max(
            abs(dofs[i, k][0] - nodes[i][j])
            for i in nodes
            for j, k in enumerate(fields)
        ),
        "reaction_kN": max(
            abs(dofs[i, k][1] - nodes[i][j + dim])
            for i in nodes
            for j, k in enumerate(fields)
        ),
        "stress_kPa": max(
            difference([-p[j] for j in voigt], target)
            for p, target in zip(points, ref["stress"])
        ),
        "cap_kPa": difference([p[7] for p in points], [s[cap] for s in ref["state"]]),
    }
    if soft:
        metrics["hardening_strain"] = difference(
            [p[6] for p in points], [s[1] for s in ref["state"]]
        )
    if tag.startswith("SSC"):
        metrics["creep_days"] = difference(
            [p[8] for p in points], [s[2] for s in ref["state"]]
        )
    if tag in HARDENING:
        metrics["hardening_strain"] = difference(
            [p[6] for p in points], [s[0] for s in ref["state"]]
        )
        metrics["void_ratio"] = difference(
            [p[16] for p in points], [s[2] for s in ref["state"]]
        )
        if tag.startswith("HSS"):
            metrics["memory_strain"] = max(
                difference([p[10 + j] for j in voigt], s[3:-1])
                for p, s in zip(points, ref["state"])
            )
            metrics["stiffness_ratio"] = difference(
                [p[9] for p in points], [s[-1] for s in ref["state"]]
            )
    if sealed:
        metrics["pressure_kPa"] = max(
            abs(dofs[i, "WATER_PRESSURE"][0] - nodes[i][-1]) for i in nodes
        )
    return metrics


def hardening_path(tag, gpu, ref):
    require(len(gpu["points"]) == 8 * len(ref), "Incomplete path history")
    data = [(p, ref[j // 8]) for j, p in enumerate(gpu["points"])]
    metrics = {
        "stress_kPa": max(difference(p[:6], t[:6]) for p, t in data),
        "cap_kPa": max(abs(p[7] - t[7]) for p, t in data),
        "hardening_strain": max(abs(p[6] - t[6]) for p, t in data),
    }
    if tag == "HSS3":
        metrics["memory_strain"] = max(difference(p[10:16], t[9:]) for p, t in data)
        metrics["stiffness_ratio"] = max(abs(p[9] - t[8]) for p, t in data)
    return metrics


def texas(model, gpu, ref):
    size = model["settlement_mm"]
    require(ref[0][0] == 0 and ref[-1][0] == size, "Incomplete footing path")
    steps = [s for s in gpu["steps"] if s["stage"] == len(model["stages"])]
    start = station(steps, 0)["imposed"]
    load = [4 * (station(steps, x / size)["imposed"] - start) for x, _ in ref]
    return {
        "stations": len(ref),
        "final_load_kN": load[-1],
        "reference_load_kN": ref[-1][1],
        "load_kN": difference(load, [x[1] for x in ref]),
    }


def singapore(model, gpu, ref):
    z = model["depth"]
    wall = ref["wall"]
    require(len(wall) == len(z) * 12, "Missing reference depths")
    require(gpu["capture"] == model["capture"], "Incorrect monitor ordering")
    horizontal = []
    vertical = []
    for stage, side, depth, x, y in wall:
        node = min(range(len(z)), key=lambda j: abs(z[j] - depth))
        require(abs(z[node] - depth) < 1.0e-8, "Mismatched monitoring depth")
        pos = 2 * (side * len(z) + node)
        s = gpu["samples"][stage - 1]
        horizontal.append(abs((1 - 2 * side) * 1000 * s[pos] - x))
        vertical.append(abs(1000 * s[pos + 1] - y))
    require(
        len(gpu["bar_forces"]) == len(ref["struts"]) == 7, "Missing strut histories"
    )
    strut = max(difference(a, b) for a, b in zip(gpu["bar_forces"], ref["struts"]))
    return {
        "wall_pairs": len(wall),
        "inward_mm": max(horizontal),
        "down_mm": max(vertical),
        "strut_kN_m": strut,
    }


def area_iv(model, gpu, ref):
    require(difference(model["days"], ref["days"]) < 1.0e-7, "Mismatched loading dates")
    require(
        difference(model["depth"], ref["depth"]) < 1.0e-8, "Mismatched profile depths"
    )
    require(
        gpu["capture"] == model["capture"], "Incorrect pressure or settlement probes"
    )
    samples = gpu["samples"]
    final = [s for s in gpu["steps"] if s["fraction"] == 1]
    settlement = [r[0] for r in samples]
    pressure = [s["peak_pressure"] for s in final]
    outflow = sum(s["outflow"] for s in gpu["steps"])
    return {
        "dates": len(samples),
        "profile_pairs": len(ref["profiles"]) * len(model["depth"]),
        "final_settlement_mm": 1000 * settlement[-1],
        "reference_settlement_mm": 1000 * ref["settlement_m"][-1],
        "settlement_mm": 1000 * difference(settlement, ref["settlement_m"]),
        "pressure_kPa": difference(pressure, ref["peak_kPa"]),
        "profile_mm": 1000
        * max(difference(samples[j][::2], s) for j, s, _ in ref["profiles"]),
        "profile_kPa": max(
            difference([-v for v in samples[j][1::2]], p) for j, _, p in ref["profiles"]
        ),
        "outflow_pct": 100 * abs(outflow / ref["outflow_m3"] - 1),
        "balance_kN": max(abs(s["base"] - s["surface_load"]) for s in final),
        "fluid_residual_m3": abs(math.fsum(s["fluid_residual"] for s in gpu["steps"])),
    }


def check(tag, model, gpu, ref):
    n = len(model["stages"])
    require(gpu["success"] and gpu["completed"] == n, "Unfinished simulation")
    require(len(gpu["steps"]) == gpu["accepted"], "Incomplete step history")
    require(gpu["stages"] == [s["name"] for s in model["stages"]], "Wrong stage order")
    require(
        [s["stage"] for s in gpu["steps"] if s["fraction"] == 1]
        == list(range(1, n + 1)),
        "Incomplete loading path",
    )
    require(
        all(0 <= s["residual"] <= s["tolerance"] for s in gpu["steps"]),
        "Accepted residual above tolerance",
    )
    require(gpu["linear_error"] == 0, "Linear solver error on completion")
    if tag in SMALL:
        metrics = specimen(tag, gpu, ref)
    elif tag in PATHS:
        metrics = hardening_path(tag, gpu, ref)
    elif tag in AREA_IV:
        metrics = area_iv(model, gpu, ref)
    elif tag in TEXAS:
        metrics = texas(model, gpu, ref)
    elif tag in SINGAPORE:
        metrics = singapore(model, gpu, ref)
    else:
        raise ValueError("No benchmark reference for " + tag)
    for key, value in metrics.items():
        require(math.isfinite(value), f"Invalid {key}")
        if key in LIMITS:
            require(value <= LIMITS[key], f"{key} error {value} exceeds {LIMITS[key]}")
    return metrics
