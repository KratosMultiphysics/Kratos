"""Convert benchmark inputs to ordinary resident FEM models. No solution data is read."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

X, Y, Z = ("DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z")
MOMENT = "BENDING_MOMENT"


def sand_properties(card):
    e50, oed, eur, nu, c, phi, psi, rf, pref, k0, pmin = card
    if not (
        eur > 2 * e50 > 0
        and oed > 0
        and 0 <= nu < 0.5
        and c > 0
        and 0 <= psi < phi < 90
        and 0 < rf < 1
        and 0 < k0 < 1
        and pref * k0 > pmin > 0
    ):
        raise ValueError("Invalid drained HS card")
    sp, sd = math.sin(math.radians(phi)), math.sin(math.radians(psi))
    shift = c / math.tan(math.radians(phi))
    critical = (sp - sd) / (1 - sp * sd)
    b, q = pref * k0, pref * (1 - k0)
    strength = 2 * sp / (1 - sp)
    if critical < 0.75 * sp or q >= strength * (b + shift):
        raise ValueError("Card outside the supported continuous Rowe branch")
    k = (b + shift) / (pref + shift)
    mean = (1 + 2 * k) / 3
    unload = eur * math.sqrt(k)
    shear = (
        q
        * ((2 - rf) / (e50 * (1 - rf * q / (strength * (b + shift)))) - 2 / eur)
        / math.sqrt(k)
    )
    rate, u = 0.5 * shear / (pref + shift), q / (q + 2 * (b + shift))
    dilation = max(0.0, (u - critical) / (1 - u * critical))
    # Kratos calibrates the cap in cohesion-shifted coordinates. Keep the
    # physical K0 only for the initial stress and reference triaxial state.
    axial = 1 / oed - (1 - 2 * nu * k) / unload - 0.5 * (1 - dilation) * rate
    volume = 1 / oed - (1 - 2 * nu) * (1 + 2 * k) / unload + dilation * rate
    if not (volume > 0 and axial > volume / 3):
        raise ValueError("Infeasible cap calibration")
    inv_m2 = mean * (axial / volume - 1 / 3) / (1 - k)
    href = (mean**2 + (1 - k) ** 2 * inv_m2) ** 0.25 / volume
    return {
        "law": "hardening_soil",
        "exponent": 0.5,
        "young": eur,
        "e50": e50,
        "nu": nu,
        "k0": k0,
        "rf": rf,
        "pref": pref,
        "pmin": pmin,
        "shift": shift,
        "strength": strength,
        "sin_critical": critical,
        "alpha": (3 + sp) / (3 - sp),
        "aspect": 1 / math.sqrt(inv_m2),
        "href": href,
    }


def texas(path, settlement=25.0, step=0.5, checkpoints=(), max_spacing=None):
    tokens = iter(Path(path).read_text().split())
    if (
        next(tokens) != "North1"
        or not 0 < step
        or not 0 < settlement
        or settlement / step > 100000
    ):
        raise ValueError("Invalid North input or schedule")
    nx, nz, bed, water, clay = (int(next(tokens)) for _ in range(5))
    xy = [float(next(tokens)) for _ in range(nx)]
    z = [float(next(tokens)) for _ in range(nz)]
    if max_spacing is not None:
        if not math.isfinite(max_spacing) or max_spacing <= 0:
            raise ValueError("Use a finite positive mesh spacing")
        # Keep the footing edge, groundwater and material boundaries exactly
        # on the original coordinates. Only split intervals longer than the cap.
        _, ix = section_axis(xy, 1, max_spacing)
        _, iz = section_axis(z, 1, max_spacing)
        nx, nz = ix[-1] + 1, iz[-1] + 1
        if (nx - 1) ** 2 * (nz - 1) * 24**2 > 2**31 - 1:
            raise ValueError("Footing assembly map exceeds 32-bit workspace offsets")
        bed, water, clay = ix[bed], iz[water], iz[clay]
        xy, z = subdivide(xy, ix), subdivide(z, iz)
    natural, submerged, deep, cover, concrete, grading = (
        float(next(tokens)) for _ in range(6)
    )
    young, nu, k0 = (float(next(tokens)) for _ in range(3))
    sand = sand_properties(list(map(float, tokens)))

    def node(i, j, k):
        return 1 + i + nx * (j + nx * k)

    nodes, blocks, fixed, prescribed, guess = [], [], [], [], []
    dz = settlement / 1000
    for k, depth in enumerate(z):
        for j, y in enumerate(xy):
            for i, x in enumerate(xy):
                p = node(i, j, k)
                nodes.append([p, x, y, depth])
                if i in (0, nx - 1) or k == nz - 1:
                    fixed.append([p, X])
                if j in (0, nx - 1) or k == nz - 1:
                    fixed.append([p, Y])
                if k == nz - 1:
                    fixed.append([p, Z])
                if k == 0 and max(i, j) <= bed:
                    prescribed.append([p, Z, dz])
                h = depth - z[0]
                r2 = max(0, x - xy[bed]) ** 2 + max(0, y - xy[bed]) ** 2 + h * h
                guess.append(
                    [p, Z, dz * (1 - h / (z[-1] - z[0])) / (1 + r2 / xy[bed] ** 2)]
                )
    areas, contact = defaultdict(float), defaultdict(float)
    for k in range(nz - 1):
        cells = []
        for j in range(nx - 1):
            for i in range(nx - 1):
                a = node(i, j, k)
                bottom = [a, a + 1, a + 1 + nx, a + nx]
                cells.append(bottom + [p + nx * nx for p in bottom])
                if k == 0:
                    area = (xy[i + 1] - xy[i]) * (xy[j + 1] - xy[j]) / 4
                    for p in bottom:
                        areas[p] += area
                        if max(i, j) < bed:
                            contact[p] += area
        depth = (z[k] + z[k + 1]) / 2
        stress = (
            cover
            + grading
            + natural * (min(depth, z[water]) - z[0])
            + submerged * max(0, min(depth, z[clay]) - z[water])
            + deep * max(0, depth - z[clay])
        )
        blocks.append(
            {
                "geometry": "Hexahedra3D8",
                "connectivity": cells,
                "material": "sand" if k < clay else "clay",
                "vertical": stress,
            }
        )

    def traction(name, steps, area, value):
        return {
            "name": name,
            "steps": steps,
            "rebuild": False,
            "line_search": False,
            "extrapolate": False,
            "adaptive": False,
            "loads": [[p, Z, value * a] for p, a in area.items()],
            "min_increment": 0.001 / steps,
        }

    stages = []
    if grading > 0:
        stages.append(traction("Grade", 4, areas, -grading))
    stages.extend(
        [
            traction("Excavate", 8, contact, -cover),
            traction("Place", 16, contact, concrete),
        ]
    )
    mm = {
        i * step
        for i in range(math.ceil(settlement / step))
        if i * step < settlement - 1.0e-10
    }
    mm.update(p for p in checkpoints if 0 < p < settlement)
    mm.add(settlement)
    applied = xy[bed] ** 2 * (concrete - cover) - xy[-1] ** 2 * grading
    stages.append(
        {
            "name": "Load",
            "targets": [x / settlement for x in sorted(mm)],
            "prescribed": prescribed,
            "predictor": guess,
            "rebuild": False,
            "line_search": False,
            "extrapolate": True,
            "adaptive": False,
            "min_increment": 0.001 * step / settlement,
            "vertical_load": applied,
        }
    )
    return {
        "dimension": 3,
        "nodes": nodes,
        "blocks": blocks,
        "fixed": fixed,
        "write_fields": False,
        "materials": {
            "sand": sand,
            "clay": {"law": "elastic", "young": young, "nu": nu, "k0": k0},
        },
        "stages": stages,
        "settlement_mm": settlement,
    }


def section_axis(knots, divisions, max_spacing):
    offsets = [0]
    for a, b in zip(knots, knots[1:]):
        splits = math.ceil((b - a) / divisions / max_spacing) if max_spacing else 1
        offsets.append(offsets[-1] + divisions * max(1, splits))
    return knots, offsets


def subdivide(knots, offsets):
    axis = []
    for a, b, first, last in zip(knots, knots[1:], offsets, offsets[1:]):
        count = last - first
        axis.extend(a + (b - a) * i / count for i in range(count))
    axis.append(knots[-1])
    return axis


def singapore(cards, n=1, small=True, steps=32, max_spacing=None):
    if n < 1:
        raise ValueError("Use at least one subdivision per mesh interval")
    if max_spacing is not None and (not math.isfinite(max_spacing) or max_spacing <= 0):
        raise ValueError("Use a finite positive mesh spacing")
    x_knots, ix = section_axis(
        [
            -65.5,
            -50,
            -36,
            -26,
            -18,
            -13,
            -9,
            -6,
            -4,
            -2,
            -1,
            0,
            1,
            2,
            4,
            6,
            9.5,
            13,
            15,
            17,
            18,
            19,
            20,
            21,
            23,
            25,
            28,
            32,
            37,
            45,
            55,
            69,
            84.5,
        ],
        n,
        max_spacing,
    )
    z_knots, iz = section_axis(
        [
            0,
            1,
            1.5,
            3,
            4,
            4.5,
            6,
            7,
            7.5,
            9,
            10,
            10.5,
            12,
            13,
            15,
            17,
            19,
            21,
            23,
            25,
            28,
            30,
            33,
            36,
            40,
            46,
            55,
            66,
            83,
        ],
        n,
        max_spacing,
    )
    nx, nz = ix[-1] + 1, iz[-1] + 1
    left, right, toe = ix[11], ix[21], iz[22]
    # Three dense stage arrays must fit the solver's signed workspace offsets.
    if 7 * 3 * (2 * nx * nz + 2 * (toe + 1)) > 2**31 - 1:
        raise ValueError("Singapore stage arrays exceed 32-bit workspace offsets")
    x = subdivide(x_knots, ix)
    z = subdivide(z_knots, iz)
    cuts = [iz[j] for j in (0, 0, 2, 5, 8, 11, 16)]
    materials = {}
    for line in Path(cards).read_text().splitlines():
        layer, variant, *props = line.split()
        if int(variant) != int(small):
            continue
        e50, eur, k0, sine, shift, strength, alpha, aspect, href, ratio, g0 = map(
            float, props
        )
        nu = 0.2
        storage = eur / (1 + nu) / 3 * (149.5 - (1 + nu) / (1 - 2 * nu))
        materials[layer] = {
            "law": "hardening_soil_small_strain" if small else "hardening_soil",
            "exponent": 0.8,
            "gamma07": 1.0e-4 if small else 0.0,
            "young": eur,
            "e50": e50,
            "k0": k0,
            "sin_critical": sine,
            "shift": shift,
            "strength": strength,
            "alpha": alpha,
            "aspect": aspect,
            "href": href,
            "eur_over_ei": ratio,
            "g0_over_gur": g0,
            "storage": storage,
        }

    def node(i, j):
        return 1 + j * nx + i

    nodes, fixed, extra, capture = [], [], [], []
    grouped = defaultdict(list)
    for j, depth in enumerate(z):
        layer = sum(j >= iz[b] for b in (13, 20, 24))
        for i, xx in enumerate(x):
            p = node(i, j)
            nodes.append([p, xx, depth])
            if i in (0, nx - 1) or j == len(z) - 1:
                fixed.append([p, X])
            if j == len(z) - 1:
                fixed.append([p, Y])
            if j < len(z) - 1 and i < nx - 1:
                stop = next(
                    (
                        s
                        for s, cut in enumerate(cuts, 1)
                        if left <= i < right and j < cut
                    ),
                    8,
                )
                grouped[(layer, stop)].append([p, p + 1, p + nx + 1, p + nx])
    blocks = [
        {
            "geometry": "Quadrilateral2D4",
            "material": str(layer),
            "connectivity": cells,
            "body": 20,
            "water": 10,
            "vertical_gradient": 10,
            "storage_from": 2,
            "ocr": 1.5 if layer == 0 else 1,
            "stop": stop,
        }
        for (layer, stop), cells in grouped.items()
    ]
    materials["wall"] = {"law": "beam", "ea": 26.5e6, "ei": 2.48e6}
    for col in [left, right]:
        wall = [node(col, j) for j in range(toe + 1)]
        extra.extend([p, MOMENT] for p in wall)
        fixed.extend([[wall[0], MOMENT], [wall[-1], MOMENT]])
        capture.extend([p, field] for p in wall for field in [X, Y])
        blocks.append(
            {
                "geometry": "Line2D2",
                "material": "wall",
                "start": 2,
                "connectivity": list(zip(wall, wall[1:])),
            }
        )
    for r in range(4):
        j = iz[1 + 3 * r]
        tag = f"strut{r + 1}"
        materials[tag] = {"law": "truss", "ea": (35.0e6 if r == 3 else 22.4e6) / 9}
        blocks.append(
            {
                "geometry": "Line2D2",
                "material": tag,
                "start": r + 4,
                "connectivity": [[node(left, j), node(right, j)]],
            }
        )

    stages = []
    for s, cut in enumerate(cuts, 1):
        surface = defaultdict(float)
        for i, (u, w) in enumerate(zip(x, x[1:])):
            surcharge = 10 if s > 1 and not left <= i < right else 0
            a, b = (surcharge + 57 * min(1, max(0, -v / 18)) for v in (u, w))
            surface[i] += (w - u) * (2 * a + b) / 6
            surface[i + 1] += (w - u) * (a + 2 * b) / 6
        applied = 249000 + 57 * 56.5 + (1310 if s >= 2 else 0) - 380 * z[cut]
        stages.append(
            {
                "name": ["Overburden", "Install walls"][s - 1]
                if s <= 2
                else f"Excavate to {z[cut]} m",
                "steps": steps,
                "reset_displacements": s == 2,
                "balance_check": True,
                "loads": [[node(i, 0), Y, v] for i, v in surface.items() if v],
                "vertical_load": applied,
            }
        )
    return {
        "dimension": 2,
        "nodes": nodes,
        "blocks": blocks,
        "materials": materials,
        "stages": stages,
        "extra_dofs": extra,
        "fixed": fixed,
        "capture": capture,
        "write_fields": False,
        "depth": z[: toe + 1],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="case", required=True)
    footing = sub.add_parser("texas")
    footing.add_argument("input", type=Path)
    footing.add_argument("output", type=Path)
    footing.add_argument("--mm", type=float, default=25)
    footing.add_argument("--step", type=float, default=0.5)
    footing.add_argument("--stations", type=Path)
    footing.add_argument(
        "--max-spacing", type=float, help="Longest allowed cell edge in metres"
    )
    section = sub.add_parser("singapore")
    section.add_argument("input", type=Path)
    section.add_argument("output", type=Path)
    section.add_argument("--divisions", type=int, default=1)
    section.add_argument(
        "--max-spacing",
        type=float,
        help="Split long cells to this edge length in metres",
    )
    section.add_argument("--model", choices=("hs", "hss"), default="hss")
    section.add_argument("--steps", type=int, default=32)
    args = parser.parse_args()
    if args.case == "texas":
        targets = map(float, args.stations.read_text().split()) if args.stations else ()
        model = texas(args.input, args.mm, args.step, targets, args.max_spacing)
        if args.max_spacing is not None:
            model["linear_solver"] = "bicgstab"
    else:
        model = singapore(
            args.input,
            args.divisions,
            args.model == "hss",
            args.steps,
            args.max_spacing,
        )
    args.output.write_text(
        json.dumps(model, separators=(",", ":"), allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
