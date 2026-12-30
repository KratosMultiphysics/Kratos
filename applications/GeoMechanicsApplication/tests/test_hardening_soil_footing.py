import csv
from math import isfinite
from pathlib import Path

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest

from hardening_soil_benchmarks import texas_triaxial
from hardening_soil_footing import run_footing
from hardening_soil_lab import INPUTS


class KratosGeoMechanicsHardeningSoilFootingTests(KratosUnittest.TestCase):
    def setUp(self):
        self.addCleanup(Kratos.ParallelUtilities.SetNumThreads,
                        Kratos.ParallelUtilities.GetNumThreads())

    def test_north_source_data(self):
        folder = Path(__file__).resolve().parent / "test_hardening_soil_footing"
        with (folder / "texas_footing.csv").open(encoding="utf-8") as stream:
            table = [(float(r["settlement_mm"]), float(r["load_kN"]))
                     for r in csv.DictReader(stream) if r["source"] == "table"]
            self.assertEqual(table, [(25., 5200.), (150., 10250.)])
        with (INPUTS / "fixtures" / "texas_triaxial.csv").open(encoding="utf-8") as stream:
            values = [(float(r["cell_kPa"]), float(r["measured_q_kPa"]), float(r["plaxis_q_kPa"]))
                      for r in csv.DictReader(stream) if float(r["axial_percent"]) == 10.]
            self.assertEqual(values, [(138., 408., 394.), (345., 961., 940.)])

    def test_drained_sand_card(self):
        # Independent differential compliance at 1% strain, then the exact
        # cohesive strength at the end of the imposed 16% compression.
        for cell, q, volume, strength in ((34.5, 68.50791, 0.201792, 98.42773),
                                          (138., 197.14890, 0.293995, 393.59317),
                                          (345., 370.42006, 0.351886, 983.92405)):
            with self.subTest(cell=cell):
                history = texas_triaxial(cell, substeps=8)
                self.assertAlmostEqual(history[80]["vertical_kpa"] - cell, q, delta=0.01 * q)
                self.assertAlmostEqual(history[80]["volume_pct"], volume, delta=0.02)
                self.assertAlmostEqual(history[-1]["vertical_kpa"] - cell, strength, delta=1.e-5)
                self.assertLess(max(abs(r["cell_error_kpa"]) for r in history), 1.e-6)

    def test_north_footing_reaction(self):
        results = run_footing(divisions=9, extent=24.0, bottom=24.0, step_mm=0.5,
                              settlement_mm=25.0, grading_depth=1.0)
        self.assertEqual(results[0][0], 0.0)
        self.assertEqual(results[0][1], 0.0)
        self.assertTrue(all(isfinite(x) for row in results for x in row))
        self.assertEqual(results[-1][0], 25.0)
        for previous, current in zip(results, results[1:]):
            self.assertGreater(current[0], previous[0])
            self.assertGreater(current[1], previous[1])
        # Force imbalance includes the soil, surcharge and footing weight.
        load = results[-1][1]
        self.assertLess(max(abs(row[2]) for row in results), 0.005 * load)
        # Keep the numerical regression separate from the FHWA measurement.
        self.assertAlmostEqual(load, 1493.763, delta=0.02 * 1493.763)
        error = 100.0 * (load - 5200.0) / 5200.0
        Kratos.Logger.PrintInfo("North", f"25 mm load {load:.3f} kN, field error {error:+.2f}%")


if __name__ == "__main__":
    KratosUnittest.main()
