import math

import KratosMultiphysics.KratosUnittest as KratosUnittest

from hardening_soil_benchmarks import (
    hostun_undrained, karlsruhe_triaxial, oe9, read_fixture,
)
from hardening_soil_lab import run_triaxial


class KratosGeoMechanicsHardeningSoilValidationTests(KratosUnittest.TestCase):
    def test_hostun_source_data(self):
        # The points (measurements) and lines (paper calculations) in
        # Schanz et al., Fig. 8, use the right axis for excess pressure.
        for source, ratios in (("experiment", {300: 0.45, 600: 0.36}),
                               ("paper", {300: 0.52, 600: 0.53})):
            rows = read_fixture("hostun_undrained", source)
            at_two_percent = {int(row["cell_kpa"]): float(row["pressure_ratio"])
                              for row in rows if float(row["axial_pct"]) == 2.0}
            self.assertEqual(at_two_percent, ratios)

    def test_karlsruhe_source_data(self):
        # Independent anchors from Wichtmann & Triantafyllidis as compiled
        # in the 4TU data set, and the distinct Felić et al. PLAXIS history.
        for name, stresses in (("TMD12", [121.48, 181.03, 244.10, 316.25, 330.57]),
                               ("TMD13", [197.49, 295.91, 407.31, 549.20, 600.99]),
                               ("TMD14", [325.37, 482.80, 655.87, 862.22, 926.29])):
            rows = read_fixture("karlsruhe_triaxial", name)
            self.assertEqual(len(rows), 201)
            selected = [rows[i] for i in (5, 10, 20, 50, 100)]
            self.assertEqual([float(row["axial_pct"]) for row in selected], [0.5, 1, 2, 5, 10])
            self.assertEqual([float(row["q_kpa"]) for row in selected], stresses)
            if name == "TMD14":
                self.assertEqual(float(selected[-1]["radial_kpa"]), 299.38)
                self.assertEqual(float(selected[-1]["volume_pct"]), -2.0862)
        export = read_fixture("karlsruhe_triaxial", "PLAXIS")
        self.assertEqual(next(float(row["q_kpa"]) for row in export
                              if float(row["axial_pct"]) == 1.0), 321.77)
        oe = read_fixture("karlsruhe_oedometer", "OE9")
        self.assertEqual([float(oe[i]["axial_pct"]) for i in (27, 28, 55, 56)],
                         [1.839, 1.826, 1.232, 1.228])

    def test_hostun_stiffness_floor(self):
        # Both floors are below the minimum confinement on each path.
        # Changing the numerical floor must not affect strength or flow.
        for cell, sealed in ((300.0, False), (300.0, True), (600.0, True)):
            with self.subTest(cell=cell, sealed=sealed):
                controls = [(cell, i * 0.001) for i in range(1, 201)]
                base = run_triaxial("Hostun", cell, controls, sealed=sealed)
                raised = run_triaxial("Hostun", cell, controls, sealed=sealed, floor_kpa=1.0)
                self.assertEqual(len(base), len(raised))
                for a, b in zip(base, raised):
                    self.assertGreater(a["radial_kpa"], 1.0)
                    for key in ("vertical_kpa", "radial_kpa", "excess_kpa", "pc_kpa"):
                        self.assertAlmostEqual(a[key], b[key], delta=1.e-6)
                    self.assertAlmostEqual(a["volume_pct"], b["volume_pct"], delta=1.e-8)

    def test_hostun_incompressible_limit(self):
        # Solve sealed specimens with compressibility reduced by a factor 1000.
        # References integrate the zero-volume algebraic constraint directly.
        for cell, q, ratio in ((300.0, 303.5688, 0.487196), (600.0, 584.0312, 0.464843)):
            path = hostun_undrained(cell, substeps=8, bulk_factor=1000.0)
            state = path[20 * 8]
            self.assertAlmostEqual(state["vertical_kpa"] - state["radial_kpa"], q, delta=0.01 * q)
            self.assertAlmostEqual(state["excess_kpa"] / cell, ratio, delta=0.01)
            self.assertLess(max(abs(row["volume_pct"]) for row in path), 1.e-5)
            self.assertLess(max(abs(row["water_error"]) for row in path), 1.e-10)
            self.assertLess(max(abs(row["cell_error_kpa"]) for row in path), 1.e-6)
            self.assertLess(max(row["pressure_error_kpa"] for row in path), 1.e-6)

    def test_karlsruhe_calibration_strength(self):
        path = karlsruhe_triaxial("TMD13", substeps=8, recorded=False)
        sine = math.sin(math.radians(37.423))
        strength = 400.0 * sine / (1.0 - sine)
        self.assertAlmostEqual(strength, 619.614, delta=0.0001)
        q = [row["vertical_kpa"] - row["radial_kpa"] for row in path]
        self.assertAlmostEqual(q[80], 300.56782, delta=3.0)
        self.assertAlmostEqual(q[-1], strength, delta=1.e-6)
        self.assertLessEqual(max(q), strength + 1.e-6)

    def test_karlsruhe_recorded_confinement(self):
        # Independent integration of the shear and cap rates using the
        # measured radial history. Strains are in percentage points.
        for name, reference in (
            ("TMD12", [(113.795, 0.20095), (170.227, 0.30418), (226.388, 0.39711),
                       (282.366, 0.07564), (308.287, -1.12728)]),
            ("TMD13", [(194.292, 0.21546), (300.673, 0.33828), (415.626, 0.46555),
                       (538.002, 0.30495), (594.146, -0.76158)]),
            ("TMD14", [(264.226, 0.22286), (416.877, 0.35800), (590.080, 0.50574),
                       (783.346, 0.44380), (875.676, -0.52310)]),
        ):
            with self.subTest(specimen=name):
                recorded = read_fixture("karlsruhe_triaxial", name)
                path = karlsruhe_triaxial(name, substeps=8, recorded=True)
                self.assertEqual(len(recorded), 201)
                self.assertEqual(len(path), 1601)
                for row, reading in zip(path[::8], recorded):
                    self.assertAlmostEqual(row["radial_kpa"], float(reading["radial_kpa"]),
                                           delta=1.e-6)
                for index, (q, volume) in zip((5, 10, 20, 50, 100), reference):
                    state = path[8 * index]
                    deviator = state["vertical_kpa"] - state["radial_kpa"]
                    self.assertAlmostEqual(deviator, q, delta=0.01 * q)
                    self.assertAlmostEqual(state["volume_pct"], volume, delta=0.02)

    def test_karlsruhe_complete_unloading(self):
        # The last extension starts at b = 0.111/N kPa on s_r = K_p b.
        # With zero radial strain, the axial rebound is 9.67152720636
        # times the integral of 1/Eur from zero to b (see laboratory README).
        # The first two cross the stiffness floor. At 20 subdivisions
        # the complete unloading increment lies below it.
        rebounds = ((5, 0.08788884943772918), (8, 0.06192276042681442),
                    (20, 0.02554316548218719))
        for dimension in (2, 3):
            for steps, rebound in rebounds:
                with self.subTest(dimension=dimension, substeps=steps):
                    path = oe9("OE9", substeps=steps, dimension=dimension)
                    index = 55 * steps
                    before, end = path[index - 1:index + 1]
                    # First arrival, in kPa and percentage points. Check
                    # the one-step extension to the global solver accuracy.
                    self.assertAlmostEqual(before["vertical_kpa"], 0.111 / steps, delta=1.e-9)
                    self.assertAlmostEqual(end["vertical_kpa"], 0.0, delta=1.e-9)
                    self.assertAlmostEqual(end["radial_kpa"], 0.0, delta=1.e-9)
                    self.assertAlmostEqual(before["axial_pct"] - end["axial_pct"],
                                           rebound, delta=1.e-9)
                    self.assertLess(end["strain_spread"], 1.e-10)
                    self.assertAlmostEqual(end["gamma"], before["gamma"], delta=1.e-12)
                    self.assertAlmostEqual(end["pc_kpa"], before["pc_kpa"], delta=1.e-9)
                    self.assertAlmostEqual(path[-1]["vertical_kpa"], 407.089, delta=1.e-6)

    def test_karlsruhe_oedometer(self):
        # The measured and exported pressure histories have distinct extrema.
        # Reference strains follow differential constrained compression with
        # the finite stiffness floor, including extension on unloading.
        for name, pressures in (("OE9", (407.089, 0.0, 407.089)),
                                ("PLAXIS", (400.003520, 50.000144))):
            path = oe9(name, substeps=16)
            branches = ("load", "unload", "reload")[:len(pressures)]
            for branch, pressure in zip(branches, pressures):
                states = [row for row in path if row["branch"] == branch]
                self.assertAlmostEqual(states[-1]["vertical_kpa"], pressure, delta=1.e-6)
            if name == "OE9":
                ends = [path[i * 16] for i in (27, 55, 83)]
                for row, axial in zip(ends, (2.208460, 0.417013, 1.714268)):
                    self.assertAlmostEqual(row["axial_pct"], axial, delta=0.02)
                self.assertAlmostEqual(ends[0]["pc_kpa"], ends[2]["pc_kpa"], delta=1.e-6)
            else:
                unload = path[-1]["axial_pct"] - path[13 * 16]["axial_pct"]
                self.assertAlmostEqual(unload, -0.270105, delta=0.002)


if __name__ == "__main__":
    KratosUnittest.main()
