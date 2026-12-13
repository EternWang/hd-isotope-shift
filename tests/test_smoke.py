from __future__ import annotations

import json
import subprocess
import sys
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

from analysis.fit_from_raw import fit_window, peak_guesses, unique_scans


ROOT = Path(__file__).resolve().parents[1]


class HDIsotopeShiftSmokeTest(unittest.TestCase):
    def test_rebuilds_day4_outputs(self) -> None:
        subprocess.run(
            [sys.executable, "analysis/recompute_tables_day4.py"],
            cwd=ROOT,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        summary_path = ROOT / "results" / "day4_summary.json"
        windows_path = ROOT / "analysis" / "windows.json"
        for path in [
            ROOT / "results" / "day4_shift_summary.png",
            ROOT / "results" / "day4_uncertainty_breakdown.png",
            ROOT / "results" / "day4_tableII_compare.csv",
            ROOT / "results" / "day4_tableIII_error_budget.csv",
        ]:
            self.assertGreater(path.stat().st_size, 0, path.as_posix())

        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        self.assertIn("Halpha", summary["outputs"])
        self.assertIn("Hbeta", summary["outputs"])
        self.assertLess(summary["outputs"]["Hbeta"]["percent_difference_%"], -4.0)
        self.assertGreater(windows_path.stat().st_size, 0)
        for line, reported in (("Halpha", 1.801), ("Hbeta", 1.263)):
            inputs, outputs = summary["inputs"][line], summary["outputs"][line]
            trials = inputs["trials_A"]
            sem = np.std(trials, ddof=1) / np.sqrt(len(trials))
            self.assertAlmostEqual(outputs["trial_mean_A"], np.mean(trials))
            self.assertAlmostEqual(outputs["quadrature_total_A"], np.hypot(sem, inputs["calibration_term_A"]))
            self.assertEqual(outputs["final_reported_A"], reported)
            self.assertNotAlmostEqual(outputs["trial_mean_A"], reported)


class FitWindowTest(unittest.TestCase):
    def test_doublet_uses_distinct_peaks_and_free_separation(self):
        t = np.linspace(0, 30, 3001)
        y = 2 * np.exp(-0.5 * (t - 6)**2) + 0.5 * np.exp(-0.5 * (t - 22)**2)
        guesses = peak_guesses(t, y, expected_dt=15.2)
        np.testing.assert_allclose(guesses, [6, 22], atol=0.05)
        params, _, _ = fit_window(t, y, 0, 30, *guesses)
        self.assertAlmostEqual(abs(params[4] - params[1]), 16, places=4)

    def test_window_without_a_doublet(self):
        with self.assertRaisesRegex(ValueError, "eight parameters"):
            peak_guesses(np.array([]), np.array([]))
        t = np.linspace(0, 25, 101)
        with self.assertRaisesRegex(ValueError, "two distinct peaks"):
            peak_guesses(t, np.exp(-(t - 10)**2))

    def test_identical_exports_use_the_configured_filename(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ["scan (1).csv", "scan.csv"]:
                (root / name).write_bytes(b"same raw export")
            self.assertEqual(list(unique_scans(root, {"scan.csv": {}})), [root / "scan.csv"])


if __name__ == "__main__":
    unittest.main()
