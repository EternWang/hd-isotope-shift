#!/usr/bin/env python3
"""Fit a two-Gaussian plus linear-baseline model to raw scan segments.

This is an optional helper for refitting the raw H-D scans. Because peak
overlap and baseline drift can make the fit sensitive to the chosen time
window, per-file windows are stored in windows.json.

Examples:
  python fit_from_raw.py --csv ../data/hd/day4_new_lamp/6559-6561_L-H_trail_2.csv --expected-dt 21.6
  python fit_from_raw.py --batch ../data/hd/day4_new_lamp --windows windows.json --plot
"""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit
from scipy.signal import find_peaks


def load_csv(path: Path) -> tuple[np.ndarray, np.ndarray]:
    arr = np.loadtxt(path, delimiter=",", ndmin=2)
    if arr.shape[1] != 2 or len(arr) < 9 or not np.isfinite(arr).all():
        raise ValueError(f"{path}: expected at least nine finite time, voltage pairs.")
    return arr[:, 0], arr[:, 1]


def peak_guesses(t, y, expected_dt=None):
    """Seed the fit from two distinct local maxima in the selected scan."""
    if len(t) < 9:
        raise ValueError("The fit window needs more samples than the eight parameters.")
    # Some long traces have timestamp resets outside the selected doublet.
    if np.any(np.diff(t) <= 0):
        raise ValueError("Time must increase strictly inside the selected window.")
    if expected_dt is not None and not 0 < expected_dt < np.ptp(t):
        raise ValueError("Expected separation must be positive and shorter than the scan window.")

    # Day 4 is sampled at 1 kHz. Keep the smoothing scale in seconds.
    step = np.median(np.diff(t))
    smooth = gaussian_filter1d(y, sigma=min(0.2, np.ptp(t) / 50) / step)
    distance = (0.4 * expected_dt if expected_dt else np.ptp(t) / 30) / step
    peaks, props = find_peaks(smooth, prominence=0.01 * np.ptp(smooth), distance=max(1, distance))
    if len(peaks) < 2:
        raise ValueError("Fewer than two distinct peaks. Check the chosen window.")
    # Ranking by signal alone can select adjacent samples of the same peak.
    # Use separation only to seed the optimizer. Both centers remain free.
    i, j = np.triu_indices(len(peaks), k=1)
    prominence = props["prominences"]
    score = np.sqrt(prominence[i] * prominence[j])
    if expected_dt is not None:
        separation = t[peaks[j]] - t[peaks[i]]
        score /= 1 + ((separation - expected_dt) / (0.3 * expected_dt)) ** 2
    best = np.argmax(score)
    return t[peaks[i[best]]], t[peaks[j[best]]]


def unique_scans(folder, windows):
    """Keep the configured filename when a scan was exported twice."""
    paths = sorted(folder.glob("*.csv"), key=lambda p: (p.name not in windows, p.name))
    if not paths:
        raise ValueError(f"No CSV scans in {folder}")
    seen = {}
    for path in paths:
        digest = sha256(path.read_bytes()).digest()
        if digest in seen:
            print(f"Skipping {path.name} (identical to {seen[digest]})")
            continue
        seen[digest] = path.name
        yield path


def model(t, A1, mu1, sig1, A2, mu2, sig2, c0, c1):
    return (
        A1 * np.exp(-(t - mu1) ** 2 / (2 * sig1**2))
        + A2 * np.exp(-(t - mu2) ** 2 / (2 * sig2**2))
        + c0
        + c1 * t
    )


def fit_window(
    t: np.ndarray,
    y: np.ndarray,
    left: float,
    right: float,
    mu1_guess: float,
    mu2_guess: float,
):
    mask = (t >= left) & (t <= right)
    t_window = t[mask]
    y_window = y[mask]

    n_points = len(t_window)
    downsample = max(1, (n_points + 29999) // 30000)
    t_fit = t_window[::downsample]
    y_fit = y_window[::downsample]

    baseline = np.percentile(y_fit, 5)
    amp_guess = max(1e-6, np.max(y_fit) - baseline)
    sigma_guess = max(0.05, (right - left) / 20)

    p0 = [amp_guess, mu1_guess, sigma_guess, amp_guess / 2, mu2_guess, sigma_guess, baseline, 0.0]
    bounds_lo = [0, left, 1e-4, 0, left, 1e-4, -np.inf, -np.inf]
    bounds_hi = [np.inf, right, right - left, np.inf, right, right - left, np.inf, np.inf]

    popt, pcov = curve_fit(model, t_fit, y_fit, p0=p0, bounds=(bounds_lo, bounds_hi), maxfev=200000)
    perr = np.sqrt(np.diag(pcov))
    return popt, perr, (t_fit, y_fit)


def main() -> None:
    parser = argparse.ArgumentParser()
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--csv", type=Path, help="Path to a single CSV file")
    parser.add_argument("--expected-dt", type=float, default=None, help="Expected peak separation in seconds")
    parser.add_argument("--left", type=float, default=None)
    parser.add_argument("--right", type=float, default=None)
    parser.add_argument("--plot", action="store_true", help="Save fit overlay plots into ../results/")
    inputs.add_argument("--batch", type=Path, help="Folder of CSV files to process")
    parser.add_argument("--windows", type=Path, default=Path(__file__).with_name("windows.json"),
                        help="Per-file settings, overridden by explicit command-line options")
    args = parser.parse_args()
    if (args.left is None) != (args.right is None):
        parser.error("Supply --left and --right together.")

    outdir = Path(__file__).resolve().parents[1] / "results"
    outdir.mkdir(exist_ok=True, parents=True)

    def run_one(csv_path: Path, expected_dt: float | None, left: float | None, right: float | None) -> None:
        t, y = load_csv(csv_path)

        if left is None or right is None:
            threshold = np.percentile(y, 95) * 0.2
            mask = y > threshold
            if np.any(mask):
                left = float(max(t[0], t[mask].min() - 10))
                right = float(min(t[-1], t[mask].max() + 10))
            else:
                left, right = float(t[0]), float(t[-1])

        left, right = max(left, t[0]), min(right, t[-1])
        mask = (t >= left) & (t <= right)
        mu1_guess, mu2_guess = peak_guesses(t[mask], y[mask], expected_dt)

        popt, _, (t_fit, y_fit) = fit_window(t, y, left, right, mu1_guess, mu2_guess)
        _, mu1, _, _, mu2, _, _, _ = popt
        delta_t = abs(mu2 - mu1)
        resolution = np.median(np.diff(t[mask]))
        at_bound = min(mu1, mu2) <= left + resolution or max(mu1, mu2) >= right - resolution

        print(f"\n{csv_path.name}")
        print(f"  window: [{left:.3f}, {right:.3f}] s")
        if at_bound:
            print("  Warning: fitted center at a window edge. Separation withheld. Inspect the fit.")
        else:
            print(f"  mu1 = {mu1:.6f} s, mu2 = {mu2:.6f} s, Delta t = {delta_t:.6f} s")

        if args.plot:
            t_dense = np.linspace(left, right, 2000)
            plt.figure(figsize=(7.0, 4.0))
            plt.plot(t_fit, y_fit, label="Data (downsampled)")
            plt.plot(t_dense, model(t_dense, *popt), label="Fit (center at edge)" if at_bound else "Fit")
            plt.xlabel("Time (s)")
            plt.ylabel("Signal (V)")
            plt.title(f"{csv_path.stem}: two-peak fit")
            plt.legend()
            plt.tight_layout()
            outpath = outdir / f"fit_{csv_path.stem}.png"
            plt.savefig(outpath, dpi=200)
            plt.close()
            print(f"  saved plot: {outpath}")

    windows = json.loads(args.windows.read_text(encoding="utf-8"))
    scans = unique_scans(args.batch, windows) if args.batch else [args.csv]
    for csv_path in scans:
        config = windows.get(csv_path.name, {})
        try:
            run_one(
                csv_path,
                expected_dt=args.expected_dt if args.expected_dt is not None else config.get("expected_dt_s"),
                left=args.left if args.left is not None else config.get("left_s"),
                right=args.right if args.right is not None else config.get("right_s"),
            )
        except ValueError as exc:
            parser.error(f"{csv_path.name}: {exc}")


if __name__ == "__main__":
    main()
