from math import ceil

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest

from hardening_soil_lab import run_triaxial
from test_hardening_soil import INPUTS, MESHES, OedometerStage, point_values, restart, run_stage


def material_file(mesh):
    dimension = 3 if mesh == "3d" else 2
    return INPUTS / f"MaterialParametersHardeningSoilSmallStrain_{dimension}d.json"


def run_small_strain(model, mesh, strains):
    stage = OedometerStage(model, mesh, strains, material_file(mesh))
    stage.Run()
    return stage.results


class KratosGeoMechanicsHardeningSoilSmallStrainTests(KratosUnittest.TestCase):
    def test_material_cards(self):
        for mesh, size in (("plane_strain", 4), ("3d", 6)):
            with self.subTest(mesh=mesh):
                model = Kratos.Model()
                part = model.CreateModelPart("PorousDomain")
                part.CreateSubModelPart("Soil")
                settings = Kratos.Parameters('{"Parameters":{"materials_filename":""}}')
                settings["Parameters"]["materials_filename"].SetString(str(material_file(mesh)))
                Kratos.ReadMaterialsUtility(settings, model)
                properties = part.Properties[1]
                law = properties[Kratos.CONSTITUTIVE_LAW]
                self.assertTrue(law.IsIncremental())
                self.assertEqual(law.GetStrainSize(), size)
                self.assertEqual(properties[Geo.GEO_TENSILE_STRENGTH], 0.0)
                self.assertEqual(properties[Geo.GEO_HS_G0_REF], 67200.0)
                self.assertEqual(properties[Geo.GEO_HS_GAMMA_0_7], 0.0001)

    def assert_same_points(self, actual, reference):
        self.assertEqual(len(actual), len(reference))
        for (stress, state), (ref_stress, ref_state) in zip(actual, reference):
            self.assertVectorAlmostEqual(stress, ref_stress, delta=1.e-6)
            self.assertEqual(len(state), len(stress) + 4)
            for a, b in zip(state, ref_state):
                self.assertAlmostEqual(a, b, delta=1.e-8 * max(abs(b), 1.e-4))

    def test_stage_displacement_reset_preserves_history(self):
        # An equilibrium correction after a displacement reset can have
        # either sign at different integration points of the same specimen.
        model = Kratos.Model()
        mesh = "plane_strain"
        run_stage(model, mesh, [0.001], k0=True)
        strains = [0., 2.e-5, 6.e-5, 4.e-5, 3.e-5, 5.e-5, 1.e-4]
        before = run_small_strain(model, mesh, strains)[-1]
        self.assert_same_points(run_small_strain(model, mesh, [0.])[0], before)

    def test_stage_restart_inside_loop(self):
        for mesh in MESHES:
            with self.subTest(mesh=mesh):
                first = [0.0, 2.e-5, 6.e-5, 4.e-5]
                second = [4.e-5, 3.e-5, 5.e-5, 1.e-4, 3.e-4]
                continuous = Kratos.Model()
                run_stage(continuous, mesh, [0.001], k0=True)
                path = run_small_strain(continuous, mesh, first + second)
                self.assertLess(path[2][0][0][1], path[3][0][0][1])
                self.assertGreater(path[2][0][1][4], 0)
                self.assertLess(path[3][0][1][4], 0)
                last = len(path[2][0][1]) - 1
                self.assertAlmostEqual(path[2][0][1][last], path[3][0][1][last], delta=1.e-10)

                model = Kratos.Model()
                run_stage(model, mesh, [0.001], k0=True)
                before = run_small_strain(model, mesh, first)[-1]
                restored = restart(model)
                self.assert_same_points(point_values(restored), before)
                for current in (model, restored):
                    result = run_small_strain(current, mesh, [s - first[-1] for s in second])
                    for i, actual in enumerate(result, len(first)):
                        self.assert_same_points(actual, path[i])


class KratosGeoMechanicsHardeningSoilSmallStrainValidationTests(KratosUnittest.TestCase):
    def test_berlin_sand_drained_to_peak_and_beyond(self):
        # Berlin I, Rocscience verification example 16, Table 16.1.
        # Integrate the stress-controlled reference to 100 and 200 kPa,
        # then use constant peak dilation for the final part of the path.
        stations = [(0.001532963526, 100.0, 0.0798807317),
                    (0.006526965471, 200.0, 0.1985057885),
                    (0.05, 272.859197468, -0.3961757748)]
        controls = []
        previous = 0.0
        indices = []
        for strain, _, _ in stations:
            # Bound strain increments across the entire loading path.
            steps = ceil((strain - previous) / 4.e-5)
            controls.extend((100.0, previous + (strain - previous) * i / steps)
                            for i in range(1, steps + 1))
            indices.append(len(controls))
            previous = strain
        results = run_triaxial("BerlinSandSmallStrain", 100.0, controls)
        for i, (strain, deviator, volume) in zip(indices, stations):
            with self.subTest(axial_strain=strain):
                sample = results[i]
                self.assertAlmostEqual(sample["radial_kpa"], 100.0, delta=1.e-6)
                self.assertAlmostEqual(sample["vertical_kpa"] - 100.0, deviator, delta=0.0025 * deviator)
                # The volume strain changes sign. Use 0.38% as the path scale.
                self.assertAlmostEqual(sample["volume_pct"], volume, delta=0.0025 * 0.38)
        self.assertAlmostEqual(results[-1]["vertical_kpa"], 372.859197468, delta=1.e-6)

    def test_silt_undrained_incompressible_limit(self):
        # Muñoz-Gaete et al. (2025), Table 4. Compare to the isochoric
        # solution in small_strain_reference.py, including slip at failure.
        # Axial strain, number of increments, deviator and excess pressure (kPa).
        stations = [(0.0025, 64, 146.78867, 135.48460),
                    (0.0200, 56, 219.94574, 277.69863),
                    (0.0500, 96, 244.33983, 296.39894),
                    (0.1000, 160, 275.51933, 292.88777),
                    (0.1800, 256, 328.93402, 271.83459)]
        controls = []
        previous = 0.0
        for strain, steps, _, _ in stations:
            controls.extend((400.0, previous + (strain - previous) * i / steps)
                            for i in range(1, steps + 1))
            previous = strain
        results = run_triaxial("SiltSmallStrain", 400.0, controls, sealed=True, bulk_factor=1000.0)
        for sample in results:
            self.assertLess(abs(sample["cell_error_kpa"]), 1.e-6)
            self.assertLess(abs(sample["water_error"]), 1.e-10)
            self.assertLess(abs(sample["volume_pct"]), 1.e-5)
        index = 0
        for strain, steps, deviator, excess in stations:
            index += steps
            with self.subTest(axial_strain=strain):
                sample = results[index]
                q = sample["vertical_kpa"] - sample["radial_kpa"]
                self.assertAlmostEqual(q, deviator, delta=0.01 * deviator)
                self.assertAlmostEqual(sample["excess_kpa"], excess, delta=0.01 * excess)

    def test_loose_sand_drained_and_sealed(self):
        # Stress-controlled integration in small_strain_reference.py at q = 10 kPa.
        axial = 0.000132356953862131
        radial = -0.000033454463914502
        controls = [(100.0, axial * step / 64) for step in range(1, 65)]
        for dimension in (2, 3):
            for sealed in (False, True):
                with self.subTest(dimension=dimension, sealed=sealed):
                    path = run_triaxial("HostunSmallStrain", 100.0, controls,
                                        dimension=dimension, sealed=sealed)
                    for sample in path:
                        self.assertLess(abs(sample["cell_error_kpa"]), 1.e-6)
                        self.assertLess(abs(sample["vertical_error_kpa"]), 1.e-6)
                        self.assertLess(abs(sample["pressure_error_kpa"]), 1.e-6)
                        self.assertLess(abs(sample["water_error"]), 1.e-10)
                    end = path[-1]
                    if sealed:
                        self.assertGreater(end["excess_kpa"], 0.0)
                        self.assertLess(abs(end["volume_pct"]), 0.0002)
                        self.assertAlmostEqual(end["radial_kpa"] + end["excess_kpa"], 100.0, delta=1.e-6)
                    else:
                        self.assertAlmostEqual(end["vertical_kpa"], 110.0, delta=0.001)
                        self.assertAlmostEqual(end["volume_pct"], 100 * (axial + 2 * radial), delta=2.e-6)
                        self.assertAlmostEqual(end["excess_kpa"], 0.0, delta=1.e-8)


if __name__ == "__main__":
    KratosUnittest.main()
