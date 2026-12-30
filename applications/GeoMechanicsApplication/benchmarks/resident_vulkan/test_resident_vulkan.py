"""Opt-in numerical tests of the resident FEM executable selected by environment."""

import json
import math
import os
import subprocess
import tempfile
from itertools import product
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as Structural
from KratosMultiphysics import KratosUnittest

from cases import X, Y, Z, sand_properties, singapore
from kratos_io import from_model_part, linearized_system, solve_model_part
from specimens import specimen


def _dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def _physical_points(name, shape):
    # These are physical meshes, independent of the reference parameterization.
    local, dim = shape["local"], shape["dimension"]
    points = [list(x) for x in shape.get("reference", [[]])]
    if name == "Prism3D15":
        for x in points[6:9]:
            x[2] = 0.0
    if name == "Pyramid3D13":
        for i in range(4):
            points[5 + i] = [
                (a + b) / 2 for a, b in zip(points[i], points[(i + 1) % 4])
            ]
    rows = []
    for x in points:
        r = (x + [0.0, 0.0, 0.0])[:3]
        q = [
            r[0] + 0.17 * r[1] + 0.04 * r[2],
            r[1] + 0.07 * r[0],
            r[2] + 0.21 * r[0] - 0.05 * r[1],
        ]
        if local == 0:
            q = [0.25, 0.5, 0.75]
        rows.append(q[:dim])
    return rows


def _rule(points, shape):
    # Compute the integration measure and gradients in Python double, using
    # the Gram matrix. This covers embedded curves and surfaces as well.
    d = shape["local"]
    dim = shape["dimension"]
    for rule in shape["points"]:
        values = rule[1 :: 1 + d]
        reference = [rule[2 + j :: 1 + d] for j in range(d)]
        jac = [
            [_dot(row, [p[k] for p in points]) for k in range(dim)] for row in reference
        ]
        gram = [
            [_dot(a, b) for b in jac] + [float(i == j) for j in range(d)]
            for i, a in enumerate(jac)
        ]
        det = 1.0
        for i in range(d):
            pivot = gram[i][i]
            det *= pivot
            gram[i] = [x / pivot for x in gram[i]]
            for j in range(d):
                if j != i:
                    c = gram[j][i]
                    gram[j] = [x - c * y for x, y in zip(gram[j], gram[i])]
        basis = [[_dot(row[d:], col) for col in zip(*jac)] for row in gram]
        gradients = [
            [sum(reference[j][i] * basis[j][k] for j in range(d)) for k in range(dim)]
            for i in range(len(points))
        ]
        yield rule[0] * math.sqrt(det), values, gradients


def _geometry_patches(table, dim, elastic):
    """Disconnected physical elements with a known field and nodal springs.

    A unit spring makes the independent patches nonsingular, including shapes
    whose default quadrature underintegrates their scalar mass matrix.
    """
    fields = [X, Y, Z][:dim] if elastic else ["TEMPERATURE"]
    nd = len(fields)
    nodes, blocks, load, expected = [], [], [], {}
    geometry_names = []
    for name, shape in table.items():
        if shape["dimension"] != dim or (elastic and shape["local"] != dim):
            continue
        geometry_names.append(name)
        points = _physical_points(name, shape)
        conn = []
        for p in points:
            node = 10 + 7 * len(nodes)
            conn.append(node)
            nodes.append([node, *p])
        blocks.append({"geometry": name, "material": "body", "connectivity": [conn]})
        data = [
            [
                0.2
                + (i + 1) * 0.15
                + sum((k + 2 * i + 1) * x * 0.03 for k, x in enumerate(p))
                for i in range(nd)
            ]
            for p in points
        ]
        force = [row.copy() for row in data]
        for weight, values, gradients in _rule(points, shape):
            if elastic:
                # E=2.5, nu=0.25 gives both Lamé coefficients equal to one.
                du = [
                    [
                        _dot([x[k] for x in data], [g[j] for g in gradients])
                        for j in range(dim)
                    ]
                    for k in range(dim)
                ]
                trace = sum(du[j][j] for j in range(dim))
                stress = [
                    [
                        du[i][j] + du[j][i] + (trace if i == j else 0.0)
                        for j in range(dim)
                    ]
                    for i in range(dim)
                ]
                for i, g in enumerate(gradients):
                    for k in range(dim):
                        force[i][k] += weight * _dot(g, stress[k])
            else:
                t = [row[0] for row in data]
                flux = [_dot(t, col) for col in zip(*gradients)]
                for i, g in enumerate(gradients):
                    force[i][0] += weight * (
                        _dot(g, flux) + 0.5 * values[i] * _dot(values, t)
                    )
        for p, ind in enumerate(conn):
            for j, k in enumerate(fields):
                load.append([ind, k, force[p][j]])
                expected[ind, k] = data[p][j]
    blocks.append(
        {
            "geometry": f"Point{dim}D",
            "material": "spring",
            "connectivity": [[x[0]] for x in nodes],
        }
    )
    body = (
        {"law": "elastic", "young": 2.5, "nu": 0.25}
        if elastic
        else {
            "law": "diffusion",
            "field": "TEMPERATURE",
            "conductivity": 1,
            "reaction": 0.5,
        }
    )
    model = {
        "dimension": dim,
        "nodes": nodes,
        "fields": fields,
        "blocks": blocks,
        "materials": {
            "body": body,
            "spring": {
                "law": "operator",
                "matrix": [[int(i == j) for i in range(nd)] for j in range(nd)],
            },
        },
        "stages": [
            {
                "name": "Manufactured solution",
                "loads": load,
                "absolute_tolerance": 1.0e-5,
                "relative_tolerance": 2.0e-6,
            }
        ],
    }
    return model, expected, geometry_names


class TestSoilConversion(KratosUnittest.TestCase):
    def test_singapore_long_cell_refinement(self):
        cards = Path(__file__).resolve().parent.parent / "resident_section" / "cards.in"
        for invalid in (0.0, -1.0, math.nan):
            with self.assertRaises(ValueError):
                singapore(cards, 8, max_spacing=invalid)
        base = singapore(cards, 8)
        refined = singapore(cards, 8, max_spacing=0.5)
        self.assertEqual(len(refined["nodes"]), 123849)
        self.assertEqual(refined["materials"], base["materials"])
        self.assertEqual(refined["depth"], base["depth"])
        for axis in (1, 2):
            before = {p[axis] for p in base["nodes"]}
            after = sorted({p[axis] for p in refined["nodes"]})
            self.assertTrue(before.issubset(after))
            self.assertLessEqual(max(b - a for a, b in zip(after, after[1:])), 0.5)
        for a, b in zip(base["stages"], refined["stages"], strict=True):
            self.assertEqual(a["vertical_load"], b["vertical_load"])
            self.assertAlmostEqual(
                sum(v for _, _, v in a["loads"]), sum(v for _, _, v in b["loads"])
            )

        def monitors(model):
            return [(model["nodes"][i - 1][1:], k) for i, k in model["capture"]]

        self.assertEqual(monitors(refined), monitors(base))

    def test_singapore_fine_mesh(self):
        cards = Path(__file__).resolve().parent.parent / "resident_section" / "cards.in"
        for invalid in (0, 1000):
            with self.assertRaises(ValueError):
                singapore(cards, invalid)
        model = singapore(cards, 12)
        self.assertEqual(len(model["nodes"]), 129745)
        self.assertEqual(len(model["extra_dofs"]), 530)
        self.assertEqual(len(model["stages"]), 7)
        self.assertEqual(len(model["capture"]), 1060)
        self.assertEqual(model["depth"][-1], 33)
        self.assertEqual(
            sum(
                len(b["connectivity"])
                for b in model["blocks"]
                if b["geometry"] == "Quadrilateral2D4"
            ),
            129024,
        )

    def test_north_sand_calibration(self):
        # Values from Kratos HardeningSoilMaterial via export_hardening.
        # The small nonzero cohesion distinguishes shifted ratios from K0.
        card = sand_properties(
            [18000.0, 22000.0, 90000.0, 0.2, 0.01, 36.0, 6.0, 0.9, 100.0, 0.41, 0.05]
        )
        self.assertEqual(card["k0"], 0.41)
        self.assertAlmostEqual(card["aspect"], 4.20633249502637, delta=1.0e-12)
        self.assertAlmostEqual(card["href"], 29771.97326861238, delta=1.0e-8)


class TestResidentVulkan(KratosUnittest.TestCase):
    def setUp(self):
        engines = {
            "cpu": "RESIDENT_CPU",
            "vulkan": "RESIDENT_VK",
            "metal": "RESIDENT_METAL",
            "cuda": "RESIDENT_CUDA",
        }
        selected = [name for name, key in engines.items() if os.environ.get(key)]
        if not selected:
            self.skipTest(
                "Set one of RESIDENT_VK, RESIDENT_METAL, RESIDENT_CUDA or RESIDENT_CPU"
            )
        self.assertEqual(len(selected), 1, "Select one resident solver")
        self.backend = selected[0]
        self.exe = Path(os.environ[engines[self.backend]]).resolve()
        self.table = json.loads((self.exe.parent / "geometry.json").read_text())
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        self.bits = os.environ.get("RESIDENT_BITS", "32")

    def run_solver(self, model, code=0, expected_error=None):
        case = self.folder / "input.json"
        output = self.folder / "result.json"
        case.write_text(json.dumps(model, allow_nan=False))
        proc = subprocess.run(
            [self.exe, case, output, self.bits, "4", "2"]
            if self.backend != "cpu"
            else [self.exe, case, output, "2"],
            capture_output=True,
            text=True,
            check=False,
        )
        logs = proc.stdout + proc.stderr
        self.assertEqual(proc.returncode, code, logs)
        self.assertNotIn("Validation Error", logs)
        self.assertNotIn("VUID-", logs)
        if expected_error:
            self.assertIn(expected_error, logs)
            return None
        result = json.loads(output.read_text())
        self.assertEqual(result["precision"], int(self.bits))
        self.assertEqual(result["success"], code == 0)
        if self.backend != "cpu":
            self.assertEqual(result["backend"], self.backend)
            if self.backend == "cuda":
                self.assertEqual(result["polls"], 1)
            self.assertGreater(result["input_scalar_bytes"], 0)
            self.assertLess(result["input_scalar_bytes"], result["input_bytes"])
            self.assertEqual(result["input_scalar_bytes"] % (int(self.bits) // 8), 0)
            self.assertEqual(result["status_bytes"], 4 * (1 + result["polls"]))
            self.assertEqual(
                result["read_bytes"], result["status_bytes"] + result["result_bytes"]
            )
        return result

    def test_selective_download(self):
        case = specimen("SSC", 3)
        case.update(write_fields=True, write_points=True)
        full = self.run_solver(case)
        case.update(write_fields=False, write_points=False)
        reduced = self.run_solver(case)
        self.assertNotIn("fields", reduced)
        self.assertNotIn("points", reduced)
        for key in ("steps", "stages", "completed", "accepted", "newton", "retries"):
            self.assertEqual(reduced[key], full[key])
        self.assertTrue(full["points"])
        self.assertEqual(len(full["fields"]), full["equations"])
        if self.backend != "cpu":
            output_scalars = 2 * full["equations"] + sum(map(len, full["points"]))
            self.assertEqual(
                full["result_bytes"] - reduced["result_bytes"],
                output_scalars * (int(self.bits) // 8),
            )

    def test_all_fixed_geometries(self):
        names = set()
        for dim in (2, 3):
            for solid in (False, True):
                with self.subTest(dim=dim, elastic=solid):
                    model, expected, group = _geometry_patches(self.table, dim, solid)
                    r = self.run_solver(model)
                    err = max(abs(x - expected[i, k]) for i, k, x, _ in r["fields"])
                    print(
                        "Vulkan patch",
                        dim,
                        "elastic" if solid else "scalar",
                        len(group),
                        "max_error",
                        err,
                        group,
                        flush=True,
                    )
                    self.assertLess(err, 2.0e-5)
                    self.assertEqual(len(expected), len(r["fields"]))
                    names.update(group)
        self.assertEqual(names, set(self.table))
        self.assertGreaterEqual(len(names), 30)

    def test_model_part_and_dynamic_quadrature(self):
        model = KM.Model()
        part = model.CreateModelPart("patch")
        part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        for variable in (
            KM.DISPLACEMENT,
            KM.VOLUME_ACCELERATION,
            Structural.POINT_LOAD,
        ):
            part.AddNodalSolutionStepVariable(variable)
        for i, (x, y) in enumerate([(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)], 3):
            n = part.CreateNewNode(i, x, y, 0.0)
            for field in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y):
                n.AddDof(field)
            if x == 0:
                n.Fix(KM.DISPLACEMENT_X)
            if y == 0:
                n.Fix(KM.DISPLACEMENT_Y)
        props = part.CreateNewProperties(1)
        props[KM.YOUNG_MODULUS] = 1000.0
        props[KM.POISSON_RATIO] = 0.25
        props[KM.DENSITY] = 0.0
        props[KM.THICKNESS] = 1.0
        props[KM.CONSTITUTIVE_LAW] = Structural.LinearElasticPlaneStrain2DLaw()
        element = part.CreateNewElement(
            "SmallDisplacementElement2D3N", 1, [3, 4, 5], props
        )
        element.Initialize(part.ProcessInfo)
        case = from_model_part(
            part,
            {1: {"law": "elastic", "young": 1000.0, "nu": 0.25}},
            [{"name": "load", "loads": [[5, Y, 0.5]]}],
            fixed=[[3, X], [3, Y], [4, Y], [5, X]],
            weights={1: [0.5]},
        )
        point = part.CreateNewCondition("PointLoadCondition2D1N", 2, [5], props)
        point.SetValue(Structural.POINT_LOAD, [0.0, 0.5, 0.0])
        point.Initialize(part.ProcessInfo)
        for data in (case, linearized_system(part)):
            result = self.run_solver(data)
            fields = {(i, k): v for i, k, v, _ in result["fields"]}
            self.assertAlmostEqual(fields[5, Y], 0.0009375, delta=1.0e-8)
            self.assertAlmostEqual(fields[4, X], -0.0003125, delta=1.0e-8)

    def test_nurbs_quadrature(self):
        # One tensor-product span in 3D. A unit flux at x=1, zero temperature
        # at x=0 and insulation elsewhere give the exact linear field T=x.
        offset = math.sqrt(0.6) / 2
        gauss = [(0.5 - offset, 5 / 18), (0.5, 4 / 9), (0.5 + offset, 5 / 18)]
        for dim, degree in ((1, 2), (2, 1), (3, 2)):
            with self.subTest(dimension=dim):
                model = KM.Model()
                part = model.CreateModelPart("spline")
                part.ProcessInfo[KM.DOMAIN_SIZE] = 3
                part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
                props = part.CreateNewProperties(1)
                nodes = KM.NodesVector()
                loads = []
                for i, coords in enumerate(product(range(degree + 1), repeat=dim), 1):
                    xyz = [x / degree for x in reversed(coords)] + [0.0] * (3 - dim)
                    node = part.CreateNewNode(i, *xyz)
                    nodes.append(node)
                    node.AddDof(KM.TEMPERATURE)
                    if node.X == 0:
                        node.Fix(KM.TEMPERATURE)
                    if node.X == 1:
                        loads.append([i, "TEMPERATURE", 1 / (degree + 1) ** (dim - 1)])
                knots = KM.Vector([0.0] * degree + [1.0] * degree)
                if dim == 1:
                    basis = KM.NurbsCurveGeometry3D(nodes, degree, knots)
                elif dim == 2:
                    basis = KM.NurbsSurfaceGeometry3D(
                        nodes, degree, degree, knots, knots
                    )
                else:
                    basis = KM.NurbsVolumeGeometry(
                        nodes, degree, degree, degree, knots, knots, knots
                    )
                points = []
                for rule in product(gauss, repeat=dim):
                    x, w = zip(*rule)
                    points.append([*x, *([0.0] * (3 - dim)), math.prod(w)])
                quadrature = KM.GeometriesVector()
                basis.CreateQuadraturePointGeometries(quadrature, 2, points)
                # The volume API groups all points for this span in one geometry.
                weights = {}
                start = 0
                for i in range(1, len(quadrature) + 1):
                    geometry = quadrature[i - 1]
                    part.CreateNewElement(f"Element3D{len(nodes)}N", i, geometry, props)
                    end = start + geometry.IntegrationPointsNumber()
                    weights[i] = [p[-1] for p in points[start:end]]
                    start = end
                self.assertEqual(start, len(points))
                result = solve_model_part(
                    part,
                    self.exe,
                    {1: {"law": "diffusion", "field": "TEMPERATURE"}},
                    [{"name": "unit flux", "loads": loads}],
                    bits=int(self.bits),
                    backend=self.backend,
                    weights=weights,
                )
                self.assertNotIn("VUID-", result["log"])
                self.assertEqual(result["equations"], len(nodes))
                for node in part.Nodes:
                    self.assertAlmostEqual(
                        node.GetSolutionStepValue(KM.TEMPERATURE), node.X, delta=1.0e-5
                    )

    def test_named_mixed_dofs(self):
        case = {
            "dimension": 2,
            "nodes": [[43, 0, 0], [11, 2, 1]],
            "fields": [],
            "extra_dofs": [
                [43, "ROTATION_Z"],
                [11, "WATER_PRESSURE"],
                [11, "TEMPERATURE"],
            ],
            "materials": {
                "test": {
                    "law": "operator",
                    "matrix": [[5, -1, 1], [2, 7, 1], [0, 2, 9]],
                }
            },
            "blocks": [
                {
                    "geometry": "Custom",
                    "nodes": 2,
                    "material": "test",
                    "connectivity": [[43, 11]],
                    "local_dofs": [
                        [0, "ROTATION_Z"],
                        [1, "WATER_PRESSURE"],
                        [1, "TEMPERATURE"],
                    ],
                }
            ],
            "stages": [
                {
                    "name": "static",
                    "loads": [
                        [43, "ROTATION_Z", 6],
                        [11, "WATER_PRESSURE", 19],
                        [11, "TEMPERATURE", 31],
                    ],
                }
            ],
        }
        result = self.run_solver(case)
        self.assertVectorAlmostEqual(
            [r[2] for r in result["fields"]], [1, 2, 3], places=5
        )

    def test_kratos_coupled_round_trip(self):
        model = KM.Model()
        part = model.CreateModelPart("column")
        part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        for var in (KM.DISPLACEMENT, KM.WATER_PRESSURE):
            part.AddNodalSolutionStepVariable(var)
        for i, (x, y) in enumerate([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], 1):
            node = part.CreateNewNode(i, x, y, 0.0)
            for var in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.WATER_PRESSURE):
                node.AddDof(var)
            node.Fix(KM.DISPLACEMENT_X)
            if y == 0:
                node.Fix(KM.DISPLACEMENT_Y)
        part.CreateNewElement(
            "UPwSmallStrainElement2D4N", 1, [1, 2, 3, 4], part.CreateNewProperties(1)
        )
        data = specimen("SSC", 2)
        card = data["materials"]["1"]
        compress = 0.6 / 1.0e9 + 0.4 / 2.2e6
        card["hydraulics"] = {
            "mobility": [1.0e-4 / 9.81] * 2,
            "compressibility": compress,
        }
        result = solve_model_part(
            part,
            self.exe,
            {1: card},
            data["stages"],
            bits=int(self.bits),
            backend=self.backend,
            pressure_scale=1000,
            block_options={1: {"vertical": 100.0}},
        )
        self.assertNotIn("VUID-", result["log"])
        self.assertTrue(result["success"])
        top = part.GetNode(3)
        pressure = top.GetSolutionStepValue(KM.WATER_PRESSURE)
        self.assertAlmostEqual(pressure, -12.4021, delta=0.002)
        self.assertAlmostEqual(
            top.GetSolutionStepValue(KM.DISPLACEMENT_Y),
            pressure * compress,
            delta=1.0e-9,
        )
        self.assertEqual(top.GetSolutionStepValue(KM.DISPLACEMENT_X), 0.0)

    def test_sealed_storage(self):
        for law in ("SS", "SSC"):
            for dim in (2, 3):
                with self.subTest(law=law, dim=dim):
                    case = specimen(law, dim)
                    case["fields"] = [X, Y, Z][:dim] + ["WATER_PRESSURE"]
                    case["pressure_scale"] = 1000
                    compress = 0.6 / 1.0e9 + 0.4 / 2.2e6
                    case["materials"]["1"]["hydraulics"] = {
                        "mobility": [1.0e-4 / 9.81] * dim,
                        "compressibility": compress,
                    }
                    result = self.run_solver(case)
                    fields = {(i, k): x for i, k, x, _ in result["fields"]}
                    self.assertLess(fields[3, "WATER_PRESSURE"], -4)
                    self.assertAlmostEqual(
                        fields[3, Y],
                        fields[3, "WATER_PRESSURE"] * compress,
                        delta=1.0e-9,
                    )
                    self.assertTrue(all(x["outflow"] == 0 for x in result["steps"]))

    def test_mixed_pressure_and_boundary_flux(self):
        # Manufactured affine u and p, unit cube or simplex. Exact integrals
        # of the pressure basis use simplex moments or tensor products.
        tested = []
        for name, shape in self.table.items():
            if "pressure" not in shape:
                continue
            with self.subTest(name=name):
                tested.append(name)
                dim = shape["dimension"]
                fields = [X, Y, Z][:dim]
                points = shape["reference"]
                count = shape["pressure"]["nodes"]
                simplex = count == dim + 1
                if not simplex:
                    points = [[(a + 1) / 2 for a in x] for x in points]
                volume = 1 / math.factorial(dim) if simplex else 1
                rate = [-0.01, 0.003, 0.004][:dim]
                grad_p = [0.4, -0.5, 0.3][:dim]
                mobility = [0.01, 0.02, 0.04][:dim]
                compress = 0.002

                def pressure(x, gradient=grad_p):
                    return -3 + _dot(gradient, x)

                fixed, loads, boundary, expected = [], [], [], {}
                force = [[0.0] * dim for _ in points]
                for w, values, gradients in _rule(points, shape):
                    p = _dot(values, [pressure(x) for x in points])
                    for j, g in enumerate(gradients):
                        for k in range(dim):
                            force[j][k] += (
                                w * g[k] * (200 * rate[k] + 100 * sum(rate) + p)
                            )
                model = KM.Model()
                part = model.CreateModelPart("coupled")
                part.ProcessInfo[KM.DOMAIN_SIZE] = dim
                for var in (KM.DISPLACEMENT, KM.WATER_PRESSURE):
                    part.AddNodalSolutionStepVariable(var)
                for j, x in enumerate(points):
                    node = part.CreateNewNode(j + 1, *(x + [0.0])[:3])
                    for k, field in enumerate(fields):
                        node.AddDof(KM.KratosGlobals.GetVariable(field))
                        expected[j + 1, field] = x[k] * rate[k]
                        if x[k] == 0:
                            fixed.append([j + 1, field])
                        else:
                            loads.append([j + 1, field, force[j][k]])
                    if j >= count:
                        continue
                    node.AddDof(KM.WATER_PRESSURE)
                    expected[j + 1, "WATER_PRESSURE"] = pressure(x)
                    if simplex:
                        centroid = [(y + 1) / (dim + 2) for y in x]
                        slope = [
                            (-1 if j == 0 else int(j == k + 1)) * count
                            for k in range(dim)
                        ]
                    else:
                        centroid = [(y + 1) / 3 for y in x]
                        slope = [2 * (2 * y - 1) for y in x]
                    flux = sum(a * b * c for a, b, c in zip(slope, mobility, grad_p))
                    value = (
                        volume
                        / count
                        * (compress * pressure(centroid) - sum(rate) + flux)
                    )
                    boundary.append([j + 1, "WATER_PRESSURE", value])
                element = f"SmallStrainUPwDiffOrderElement{dim}D{len(points)}N"
                part.CreateNewElement(
                    element,
                    1,
                    list(range(1, len(points) + 1)),
                    part.CreateNewProperties(1),
                )
                card = {
                    "law": "elastic",
                    "young": 250,
                    "nu": 0.25,
                    "hydraulics": {"mobility": mobility, "compressibility": compress},
                }
                step = {
                    "name": "affine",
                    "loads": loads,
                    "outflow": boundary,
                    "duration": 1,
                    "rebuild": False,
                    "absolute_tolerance": 1.0e-5,
                    "relative_tolerance": 1.0e-6,
                }
                result = solve_model_part(
                    part,
                    self.exe,
                    {1: card},
                    [step],
                    bits=int(self.bits),
                    backend=self.backend,
                    pressure_scale=100,
                    fixed=fixed,
                )
                self.assertNotIn("VUID-", result["log"])
                self.assertEqual(len(result["fields"]), len(expected))
                for i, k, x, _ in result["fields"]:
                    self.assertAlmostEqual(x, expected[i, k], delta=2.0e-5)
                self.assertAlmostEqual(
                    result["steps"][0]["outflow"],
                    sum(item[2] for item in boundary),
                    delta=2.0e-7,
                )
                self.assertAlmostEqual(
                    result["steps"][0]["fluid_residual"], 0.0, delta=2.0e-7
                )
        self.assertEqual(len(tested), 6)

    def test_iterative_solver_and_failure(self):
        case, expected, _ = _geometry_patches(self.table, 3, True)
        case["linear_solver"] = "bicgstab"
        r = self.run_solver(case)
        self.assertGreater(r["linear_iterations"], 0)
        self.assertLess(
            max(abs(x - expected[i, k]) for i, k, x, _ in r["fields"]), 2.0e-5
        )
        case["linear_iterations"] = 1
        case["stages"][0]["min_increment"] = 1
        r = self.run_solver(case, 3)
        self.assertEqual(r["completed"], 0)
        self.assertEqual(r["linear_error"], 4)
        self.assertNotIn("fields", r)

    def test_singular_operator(self):
        case = {
            "dimension": 2,
            "nodes": [[1, 0, 0]],
            "fields": ["TEMPERATURE"],
            "blocks": [{"geometry": "Point2D", "connectivity": [[1]], "material": "a"}],
            "materials": {"a": {"law": "operator", "matrix": [[0]]}},
            "stages": [
                {
                    "name": "singular",
                    "loads": [[1, "TEMPERATURE", 1]],
                    "min_increment": 1,
                }
            ],
        }
        for solver in ("direct", "bicgstab"):
            case["linear_solver"] = solver
            r = self.run_solver(case, 3)
            self.assertEqual(r["linear_error"], 1)
            self.assertEqual(r["accepted"], 0)

    def test_soil_installed_after_odd_number_of_steps(self):
        case = json.loads(Path(__file__).with_name("patch.json").read_text())
        base = case["blocks"][0]
        case["blocks"] = [dict(base, stop=2), dict(base, start=2, vertical=100)]
        case["fixed"] = [[p[0], k] for p in case["nodes"] for k in (X, Y)]
        case["stages"] = [{"name": "before installation"}, {"name": "install soil"}]
        case["write_points"] = True
        result = self.run_solver(case)
        self.assertEqual(result["accepted"], 2)
        for gp in result["points"][4:]:
            self.assertAlmostEqual(gp[1], 100)

    def test_reject_inverted_and_unknown(self):
        case = json.loads(Path(__file__).with_name("patch.json").read_text())
        case["blocks"][0]["connectivity"][0].reverse()
        self.run_solver(
            case, 1, "inverted" if self.backend != "cpu" else "Invalid geometry"
        )
        case["blocks"][0]["connectivity"][0][0] = 777
        self.run_solver(case, 1, "Invalid connectivity")
        case["materials"]["sample"]["law"] = "absent"
        self.run_solver(case, 1, "Unsupported material")

    def test_reject_unknown_names(self):
        # A misspelled or unsupported input must not be ignored.
        source = Path(__file__).with_name("patch.json").read_text()
        for change, message in (
            (lambda c: c.update(presure_scale=1.0), "presure_scale in the model"),
            (lambda c: c["blocks"][0].update(initial_k=0.5), "initial_k in a block"),
            (lambda c: c["stages"][0].update(step=2), "step in stage"),
            (lambda c: c["materials"]["sample"].update(pop=10.0), "pop in material"),
        ):
            case = json.loads(source)
            change(case)
            self.run_solver(case, 1, message)

    def test_soft_soil_high_compression_ratio(self):
        # lambda / kappa = 80. The local tolerance must stay above FP32 rounding.
        nodes = [[1, 0.0, 0.0], [2, 1.0, 0.0], [3, 1.0, 1.0], [4, 0.0, 1.0]]
        ux, uy = "DISPLACEMENT_X", "DISPLACEMENT_Y"
        increment = -0.08 / 200
        case = {
            "dimension": 2,
            "axisymmetric": True,
            "pressure_scale": 100.0,
            "fields": [ux, uy],
            "nodes": nodes,
            "materials": {
                "soil": {
                    "law": "soft_soil",
                    "nu": 0.15,
                    "phi": 28.8,
                    "psi": 0.0,
                    "cohesion": 1.5,
                    "M": 1.6,
                    "pc": 60.0,
                    "k0": 0.52,
                    "lambda": 0.34,
                    "kappa": 0.34 / 80,
                }
            },
            "blocks": [
                {
                    "material": "soil",
                    "geometry": "Quadrilateral2D4",
                    "connectivity": [[1, 2, 3, 4]],
                    "vertical": 50.0,
                }
            ],
            "fixed": [[1, ux], [4, ux], [1, uy], [2, uy]],
            "capture": [[3, ux]],
            "stages": [
                {
                    "rebuild": False,
                    "line_search": False,
                    "absolute_tolerance": 2.0e-3,
                    "relative_tolerance": 1.0e-5,
                    "name": str(i),
                    "duration": 0.1,
                    "steps": 1,
                    "prescribed": [[3, uy, increment], [4, uy, increment]],
                }
                for i in range(200)
            ],
        }
        result = self.run_solver(case)
        self.assertEqual(result["completed"], 200)
        self.assertEqual(result["retries"], 0)
        force = [s["imposed"] for s in result["steps"] if s["fraction"] == 1][-1]
        self.assertAlmostEqual(force, -85.6827, delta=0.005)  # Kratos law


if __name__ == "__main__":
    KratosUnittest.main()
