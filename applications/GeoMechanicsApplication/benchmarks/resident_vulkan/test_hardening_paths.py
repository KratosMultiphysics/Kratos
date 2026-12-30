"""Compare HS and HS-Small in the resident solver with the Kratos laws.

Set the same variables as for test_resident_vulkan. The calibrated cards were
written by export_hardening from the element-test materials.
"""

import json
from pathlib import Path

import KratosMultiphysics as Kratos
from KratosMultiphysics import KratosUnittest
import KratosMultiphysics.GeoMechanicsApplication as Geo  # Registers the soil laws

import hardening_paths
import test_resident_vulkan
from cases import X, Y

FOLDER = Path(__file__).resolve().parent
MATERIALS = FOLDER.parents[1] / "tests" / "test_element_lab" / "hardening_soil"


def law_path(law_name, variables, start, strains):
    """Return stresses and state after each total strain, tension positive."""
    properties = Kratos.Properties(1)
    for key, value in variables.items():
        properties.SetValue(Kratos.KratosGlobals.GetVariable(key), value)
    law = Kratos.KratosGlobals.Kernel.GetConstitutiveLaw(law_name).Clone()
    stress, strain = Kratos.Vector(start), Kratos.Vector([0.0] * len(start))
    options, info = Kratos.Flags(), Kratos.ProcessInfo()
    options.Set(Kratos.ConstitutiveLaw.COMPUTE_STRESS, True)
    parameters = Kratos.ConstitutiveLawParameters()
    parameters.SetMaterialProperties(properties)
    parameters.SetProcessInfo(info)
    parameters.SetOptions(options)
    parameters.SetStressVector(stress)
    parameters.SetStrainVector(strain)
    law.InitializeMaterialResponseCauchy(parameters)
    result = []
    for values in strains:
        for i, value in enumerate(values):
            strain[i] = value
        law.CalculateMaterialResponseCauchy(parameters)
        law.FinalizeMaterialResponseCauchy(parameters)
        state = law.GetValue(Kratos.KratosGlobals.GetVariable("STATE_VARIABLES"))
        result.append((list(stress), list(state)))
    return result


def kratos_path(name, suffix, start, strains, **changes):
    source = MATERIALS / f"MaterialParameters{name}_3d.json"
    variables = json.loads(source.read_text())["properties"][0]["Material"]["Variables"]
    path = law_path(f"Geo{name}Law{suffix}", variables | changes, start, strains)
    return [stress for stress, _ in path]


class TestHardeningPaths(KratosUnittest.TestCase):
    setUp = test_resident_vulkan.TestResidentVulkan.setUp
    run_solver = test_resident_vulkan.TestResidentVulkan.run_solver

    def _card(self, name):
        return json.loads((FOLDER / "hardening_cards.json").read_text())[name]

    def _check_3d(self, name, path, cutoff=False, cap=None):
        card = self._card(name)
        if cutoff:
            card["tensile_strength"] = 0.0
        if cap:
            card["pc"] = cap
        case = hardening_paths.model(card, path)
        points = self.run_solver(case)["points"]
        order = (0, 1, 2, 5, 3, 4)  # Kratos xx, yy, zz, xy, yz, xz
        total, strains = [0.0] * 6, []
        for step in path:
            total = [a + b for a, b in zip(total, step)]
            strains.append([total[j] for j in order])
        side = -100.0 * card["k0"]
        start = [side, side, -100.0, 0.0, 0.0, 0.0]
        changes = {"GEO_TENSILE_STRENGTH": 0.0} if cutoff else {}
        if cap:
            changes["GEO_PRECONSOLIDATION_STRESS"] = cap
        expected = kratos_path(name, "3D", start, strains, **changes)
        for i, row in enumerate(expected):
            for point in points[8 * i : 8 * i + 8]:
                # Rounding grows with the stress and the number of local steps.
                scale = max(1.0, max(map(abs, row)) / 1000.0)
                for j, value in zip(order, row):
                    self.assertAlmostEqual(
                        -point[j], value, delta=scale * self._tolerance()
                    )
        return expected

    def _tolerance(self):
        return 1.0e-6 if self.bits == "64" else 0.005

    def test_error_control(self):
        # Large compression and shear steps with reversals. Both codes must
        # choose the same subdivision to agree within these tolerances.
        path = [
            [0.002, -0.001, -0.006, 0.002, 0.0, 0.001],
            [0.001, 0.001, -0.008, -0.004, 0.002, 0.0],
            [-0.001, -0.0005, 0.002, 0.003, -0.001, -0.002],
            [0.002, 0.001, -0.007, 0.001, 0.003, 0.002],
        ]
        for name in ("HardeningSoil", "HardeningSoilSmallStrain"):
            self._check_3d(name, path)

    def test_preconsolidation(self):
        # A given cap keeps a virgin compression path elastic for longer.
        path = [[0.0, 0.0, -0.001, 0.0, 0.0, 0.0]] * 3
        for name in ("HardeningSoil", "HardeningSoilSmallStrain"):
            free = self._check_3d(name, path)
            given = self._check_3d(name, path, cap=200.0)
            self.assertLess(given[-1][2], 1.05 * free[-1][2])
        card = self._card("HardeningSoil")
        card["pc"] = 10.0  # Inside the initial stress
        self.run_solver(hardening_paths.model(card, path), 1, "nitial")

    def test_clay_laws(self):
        # Compression with shear, reversals and a change of shear direction. The
        # path crosses several local step boundaries. State is compared as well.
        path = [
            [-0.0010, -0.0010, -0.0040, 0.0010, 0.0, 0.0005],
            [-0.0030, -0.0030, -0.0045, 0.0020, 0.0010, 0.0],
            [0.0005, 0.0005, 0.0010, -0.0020, 0.0, 0.0010],
            [-0.0010, 0.0000, -0.0060, 0.0010, -0.0020, 0.0030],
        ]
        cam = {"lambda": 0.04, "kappa": 0.01, "nu": 0.3, "M": 1.2, "pc": 150.0}
        soft = {"lambda": 0.04, "kappa": 0.01, "nu": 0.15, "M": 1.3, "pc": 150.0}
        soft |= {"phi": 25.0, "psi": 0.0, "cohesion": 1.0}
        cam_names = {
            "lambda": "NORMAL_COMPRESSION_SLOPE",
            "kappa": "SWELLING_SLOPE",
            "nu": "POISSON_RATIO",
            "M": "CRITICAL_STATE_LINE",
            "pc": "PRE_CONSOLIDATION_STRESS",
        }
        soft_names = {
            "lambda": "GEO_MODIFIED_COMPRESSION_INDEX",
            "kappa": "GEO_MODIFIED_SWELLING_INDEX",
            "nu": "POISSON_RATIO",
            "M": "GEO_COMPRESSION_CAP_SIZE",
            "pc": "GEO_PRECONSOLIDATION_STRESS",
            "phi": "GEO_FRICTION_ANGLE",
            "psi": "GEO_DILATANCY_ANGLE",
            "cohesion": "GEO_COHESION",
        }
        order = (0, 1, 2, 5, 3, 4)
        total, strains = [0.0] * 6, []
        for step in path:
            total = [a + b for a, b in zip(total, step)]
            strains.append([total[j] for j in order])
        for law, kratos, inputs, names, cap in (
            ("cam_clay", "GeoOriginalCamClay3DLaw", cam, cam_names, 3),
            ("modified_cam_clay", "GeoModifiedCamClay3DLaw", cam, cam_names, 3),
            ("soft_soil", "GeoSoftSoilLaw3D", soft, soft_names, 0),
        ):
            case = hardening_paths.model(dict(inputs, law=law, k0=0.7), path)
            for stage in case["stages"]:
                stage["duration"] = 1.0
            result = self.run_solver(case)["points"]
            variables = {names[key]: value for key, value in inputs.items()}
            start = [-70.0, -70.0, -100.0, 0.0, 0.0, 0.0]
            expected = law_path(kratos, variables, start, strains)
            tolerance = 1.0e-6 if self.bits == "64" else 0.02
            for i, (stress, state) in enumerate(expected):
                for point in result[8 * i : 8 * i + 8]:
                    for j, value in zip(order, stress):
                        self.assertAlmostEqual(-point[j], value, delta=tolerance)
                    self.assertAlmostEqual(point[7], state[cap], delta=tolerance)

    def test_tension_cutoff(self):
        # Extend to zero stress, keep extending, then recompress.
        path = [[0.002] * 3 + [0.001, 0.0, 0.0]] * 4 + [[-0.003] * 3 + [0.0] * 3] * 4
        for name in ("HardeningSoil", "HardeningSoilSmallStrain"):
            stresses = self._check_3d(name, path, cutoff=True)
            self.assertEqual(max(map(abs, stresses[3])), 0.0)
            self.assertLess(stresses[-1][2], -1.0)

    def test_axisymmetric_ring(self):
        # u_r = a r + b and u_y = c y + d r give the hoop strain a + b/r.
        steps = [
            (-0.0005, -0.001, -0.004, 0.001),
            (0.0002, 0.0015, -0.003, -0.002),
            (0.0001, 0.0, 0.002, 0.001),
            (-0.0003, -0.002, -0.003, 0.002),
        ]
        nodes = [[1, 1, 0], [2, 2, 0], [3, 2, 1], [4, 1, 1]]
        for name in ("HardeningSoil", "HardeningSoilSmallStrain"):
            card = self._card(name)
            for count in range(1, len(steps) + 1):
                case = {
                    "dimension": 2,
                    "axisymmetric": True,
                    "fields": [X, Y],
                    "nodes": nodes,
                    "blocks": [
                        {
                            "material": "soil",
                            "vertical": 100,
                            "geometry": "Quadrilateral2D4",
                            "connectivity": [[1, 2, 3, 4]],
                        }
                    ],
                    "materials": {"soil": card},
                    "stages": [
                        {
                            "name": f"step {i + 1}",
                            "rebuild": False,
                            "min_increment": 1.0,
                            "prescribed": [
                                item
                                for n, r, y in nodes
                                for item in ([n, X, a * r + b], [n, Y, c * y + d * r])
                            ],
                        }
                        for i, (a, b, c, d) in enumerate(steps[:count])
                    ],
                    "write_points": True,
                    "write_fields": False,
                }
                points = self.run_solver(case)["points"]
                self.assertEqual(len(points), 4)
                expected = []
                for r in (1.5 - 0.5 / 3**0.5, 1.5 + 0.5 / 3**0.5):
                    total, strains = [0.0] * 4, []
                    for a, b, c, d in steps[:count]:
                        for i, value in enumerate((a, c, a + b / r, d)):
                            total[i] += value
                        strains.append(list(total))
                    side = -100.0 * card["k0"]
                    start = [side, -100.0, side, 0.0]
                    expected.append(kratos_path(name, "PlaneStrain", start, strains)[-1])
                self.assertGreater(abs(expected[0][2] - expected[1][2]), 0.1)
                found = set()
                for point in points:
                    values = [-point[j] for j in (0, 1, 2, 5)]
                    errors = [
                        max(abs(p - q) for p, q in zip(values, row)) for row in expected
                    ]
                    self.assertLess(min(errors), self._tolerance())
                    found.add(errors.index(min(errors)))
                self.assertEqual(found, {0, 1})


if __name__ == "__main__":
    KratosUnittest.main()
