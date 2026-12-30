"""Opt-in checks for the Singapore section executable."""

import csv
import math
import os
import subprocess
import tempfile
from pathlib import Path

from KratosMultiphysics import KratosUnittest


class TestResidentSection(KratosUnittest.TestCase):
    def setUp(self):
        if not os.environ.get("SECTION_EXE"):
            self.skipTest("Set SECTION_EXE to a compiled benchmark executable")
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name)
        self.cards = Path(__file__).with_name("cards.in")

    def _solve(self, model, n=1):
        return subprocess.run(
            [
                os.environ["SECTION_EXE"],
                self.cards,
                model,
                str(n),
                "32",
                self.folder / "case",
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def _read(self, filename):
        with (self.folder / filename).open() as stream:
            return list(csv.DictReader(stream))

    def test_unsupported_grid_rejected_before_solve(self):
        result = self._solve("hss", 9)
        self.assertEqual(result.returncode, 1)
        self.assertIn("1-8 divisions", result.stderr)
        self.assertFalse((self.folder / "case.csv").exists())

    def test_initial_ramp_stop_has_no_finished_stages(self):
        result = self._solve("hs")
        self.assertEqual(result.returncode, 3, result.stderr)
        self.assertIn("STOPPED completed=0 stage=1", result.stdout)
        self.assertEqual(self._read("case.csv"), [])
        self.assertEqual(self._read("case-stages.csv"), [])

    def test_seven_stages_and_wall_profiles(self):
        result = self._solve("hss")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("RESULT completed=7", result.stdout)
        fp32 = "bits=32" in result.stdout
        stages = self._read("case-stages.csv")
        self.assertEqual([int(r["stage"]) for r in stages], list(range(1, 8)))
        for r in stages:
            self.assertEqual(float(r["fraction"]), 1.0)
            self.assertTrue(all(math.isfinite(float(x)) for x in r.values()))
            self.assertLessEqual(
                float(r["residual"]) / float(r["scale"]), 1.5e-4 if fp32 else 1e-7
            )
            self.assertAlmostEqual(
                float(r["base_kNm"]), float(r["applied_kNm"]), delta=0.25
            )
            self.assertLess(abs(float(r["horizontal_kNm"])), 0.25)

        profile = self._read("case.csv")
        samples = {}
        for r in profile:
            key = (int(r["stage"]), r["instrument"], float(r["rl_m"]))
            self.assertNotIn(key, samples)
            samples[key] = float(r["inward_mm"])
            self.assertTrue(
                math.isfinite(samples[key]) and math.isfinite(float(r["down_mm"]))
            )
        self.assertEqual(len(samples), 6 * 2 * 23)
        # Independent Kratos-material calculation at the final excavation level.
        for wall, displacement in (("I69", 26.816842789), ("I70", 14.550125215)):
            self.assertAlmostEqual(
                samples[7, wall, 100], displacement, delta=0.005 if fp32 else 1e-5
            )


if __name__ == "__main__":
    KratosUnittest.main()
