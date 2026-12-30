"""Opt-in checks for the standalone driver and its CPU validation workflow."""

import csv
import os
import subprocess
import tempfile
from pathlib import Path

from KratosMultiphysics import KratosUnittest
from prepare import export_case
from run_case import compare, read_curve


class TestResidentFooting(KratosUnittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name)
        self.input = self.folder / "north.in"
        self.output = self.folder / "results.csv"

    def test_incomplete_or_invalid_curve(self):
        for values in (
            "0,0\n24,1490",
            "0,0\n25,nan",
            "0,0\n25,1494\n25,1494",
            "0,0\n25,1494",
            "0,0\n1,125\n0.5,60\n25,1494",
        ):
            with self.subTest(values=values):
                self.output.write_text(f"settlement_mm,load_kN\n{values}\n")
                with self.assertRaises((RuntimeError, ValueError)):
                    read_curve(self.output)

    def test_compare_only_accepted_stations_with_errors_in_newtons(self):
        screen = {0: 0, 14.75: 949, 25: 1494}
        reference = {0: 0, 23.25: 1403, 25: 1494.001}
        compare(self.output, screen, reference)
        with self.output.open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([float(r["settlement_mm"]) for r in rows], [0, 25])
        self.assertAlmostEqual(float(rows[-1]["difference_N"]), -1)

    def _solve(self):
        if not os.environ.get("FOOTING_EXE"):
            self.skipTest("Set FOOTING_EXE to a compiled benchmark executable")
        return subprocess.run(
            [os.environ["FOOTING_EXE"], self.input, self.output, "25", "0.5"],
            env={**os.environ, "FOOTING_SRC": str(Path(__file__).resolve().parent)},
            check=False,
            capture_output=True,
            text=True,
        )

    def test_reject_oversized_mesh_before_allocation(self):
        export_case(self.input, 2, 24.0, 24.0, 1.0, None, False)
        lines = self.input.read_text().splitlines()
        lines[0] = "North1 2048 2048 2 3 5"
        lines[1] = lines[2] = " ".join(map(str, range(2048)))
        self.input.write_text("\n".join(lines) + "\n")
        result = self._solve()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("index range or 24 GB budget", result.stderr)
        self.assertFalse(self.output.exists())

    def test_two_cell_staged_footing(self):
        export_case(self.input, 2, 24.0, 24.0, 1.0, None, False)
        result = self._solve()
        self.assertEqual(result.returncode, 0, result.stderr)
        curve = read_curve(self.output)
        self.assertTrue({i / 2 for i in range(51)}.issubset(curve))
        # Kratos FP64 with both AMGCL and sparse LU on the same coarse grid,
        # with one local step per increment as in this solver. The error control
        # added to Kratos later raises these loads by up to 0.03%.
        for mm, load in (
            (5, 475.959545),
            (10, 833.899363),
            (20, 1487.900506),
            (25, 1799.609480),
        ):
            self.assertAlmostEqual(curve[mm], load, delta=0.001)
        with self.output.with_suffix(".csv.steps").open() as stream:
            stages = list(dict.fromkeys(r["phase"] for r in csv.DictReader(stream)))
        self.assertEqual(stages, ["K0", "Grade", "Excavate", "Place", "Load"])


if __name__ == "__main__":
    KratosUnittest.main()
