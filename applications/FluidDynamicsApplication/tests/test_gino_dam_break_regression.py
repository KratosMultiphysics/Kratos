"""Short end-to-end regression for the Gino dam-break driver."""
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import KratosMultiphysics.KratosUnittest as KratosUnittest


REFERENCE = Path(__file__).resolve().parent / "gino_dam_break_reference"
DEFAULT_DRIVER = Path.home() / "Desktop/TwoFluidGapSbm/dam_break_obstacle/run.py"


class TestGinoDamBreakRegression(KratosUnittest.TestCase):
    def test_dam_break_20_by_20(self):
        driver = Path(os.environ.get("GINO_DAM_BREAK_DRIVER", DEFAULT_DRIVER)).resolve()
        if not driver.is_file():
            self.skipTest("Set GINO_DAM_BREAK_DRIVER to the Gino dam-break run.py")
        expected = json.loads((REFERENCE / "reference.json").read_text())
        with tempfile.TemporaryDirectory(prefix="gino_dam_break_test_") as temporary:
            result = Path(temporary) / "results"
            command = [sys.executable, "-u", str(driver),
                "--preset", "debug", "--parameters", str(REFERENCE / "ProjectParameters.json"),
                "--materials", str(REFERENCE / "FluidMaterials.json"),
                "--mesh-divisions", "20", "--level-set-divisions", "20", "--dt", "0.004",
                "--steps", "50", "--snapshot-interval", "10", "--no-adaptive-time-step",
                "--remove-small-isolated-water", "--remove-small-enclosed-air", "--remove-small-wall-attached-water",
                "--allow-partially-filled-parents", "--minimum-parent-water-fraction", "0.5",
                "--adaptive-parent-eligibility", "--relaxed-convergence", "--mass-source",
                "--mass-source-distribution", "full_domain", "--no-compensate-cleanup-mass-loss",
                "--gap-basis-regularization", "--gap-basis-onset", "1", "--gap-basis-decay", "0.5",
                "--history-transfer-strategy", "projected_accepted_p1_harmonic", "--gap-advective-flux",
                "--mass-source-strategy", "relaxed", "--mass-source-relaxation-time", "10xtime-step",
                "--surface-tension", "--results-directory", str(result)]
            environment = dict(os.environ, OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
            completed = subprocess.run(command, cwd=driver.parent, env=environment,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            self.assertEqual(completed.returncode, 0, completed.stdout[-12000:])
            manifest = json.loads((result / "manifest.json").read_text())
            self.assertEqual(manifest["status"], "completed")
            self.assertAlmostEqual(manifest["surface_tension_coefficient"], 0.073)
            with (result / "history.csv").open() as stream:
                rows = {row["step"]: row for row in csv.DictReader(stream)}
            self.assertEqual(len(rows), 51)
            for step, values in expected.items():
                row = rows[step]
                self.assertAlmostEqual(float(row["time"]), int(step) * 0.004, places=12)
                for name, value in values.items():
                    if value is None:
                        self.assertFalse(row[name], (step, name, row[name]))
                    else:
                        actual = float(row[name])
                        self.assertTrue(math.isfinite(actual), (step, name))
                        self.assertAlmostEqual(actual, value, delta=max(1e-8, abs(value) * 1e-4),
                                               msg=f"step {step}, {name}")
                if step != "0":
                    self.assertLess(float(row["fluid_residual"]), 1e-5)
            for step in (10, 30, 50):
                with np.load(REFERENCE / f"geometry_{step:06}.npz") as baseline, \
                        np.load(result / f"snapshots/snapshot_{step:06}.npz") as actual:
                    for field in baseline.files:
                        np.testing.assert_allclose(actual[field], baseline[field], rtol=1e-4, atol=1e-7,
                                                   equal_nan=True, err_msg=f"step {step}, {field}")
            with (result / "history_transfer.jsonl").open() as stream:
                records = [json.loads(line) for line in stream]
            self.assertEqual(len(records), 50)
            self.assertTrue(all(record["mass_source"] is not None for record in records))
            self.assertTrue(any(slot.get("water", {}).get("parent_history_projection", {}).get("nodes", 0) > 0
                                for record in records for slot in record["counts"].values()))


if __name__ == "__main__":
    KratosUnittest.main()
