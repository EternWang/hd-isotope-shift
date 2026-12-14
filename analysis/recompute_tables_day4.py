#!/usr/bin/env python3
"""Recompute the Day 4 isotope-shift tables and summary plots.

The comparison uses the report's final values. The uncertainty check uses
the four recorded shifts for each line and the quoted calibration terms.

Outputs are written into ../results/ as CSV, JSON, PNG, and SVG files.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


DAY4_TRIALS = {
    "Halpha": np.array([1.7973, 1.8170, 1.8071, 1.8062], dtype=float),
    "Hbeta": np.array([1.2656, 1.2945, 1.2667, 1.2552], dtype=float),
}

THEORY = {
    "Halpha": 1.7858,
    "Hbeta": 1.3228,
}

CAL_TERM = {
    "Halpha": 0.051,
    "Hbeta": 0.038,
}

FINAL_REPORTED = {
    "Halpha": (1.801, 0.052),
    "Hbeta": (1.263, 0.039),
}

LINE_LABELS = {
    "Halpha": "H alpha",
    "Hbeta": "H beta",
}

OUTDIR = Path(__file__).resolve().parents[1] / "results"
BLUE = "#116398"
ORANGE = "#b14b12"
GRAY = "#475462"


def set_plot_style() -> None:
    plt.rcParams.update({
        "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 12.5,
        "axes.titlesize": 14, "axes.titlepad": 9, "axes.labelsize": 13,
        "axes.edgecolor": "#34393f", "axes.linewidth": .7, "axes.axisbelow": True,
        "axes.grid": True, "grid.color": "#dce0e5", "grid.linewidth": .55,
        "grid.linestyle": "--", "xtick.color": "#34393f", "ytick.color": "#34393f",
        "legend.frameon": False, "legend.fontsize": 11.5, "savefig.dpi": 240,
        "svg.hashsalt": "physics",
    })


def save_figure(fig: plt.Figure, path: Path) -> None:
    """Retain PNGs for notebooks and use a vector copy in the README."""
    fig.savefig(path, facecolor="white")
    svg = path.with_suffix(".svg")
    fig.savefig(svg, facecolor="white", metadata={"Date": None})
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text("".join(line.rstrip() + "\n" for line in lines), encoding="utf-8")
    plt.close(fig)


def mean_sem(values: np.ndarray) -> tuple[float, float, float]:
    """Return mean, sample standard deviation, and SEM."""
    mean = float(np.mean(values))
    sample_std = float(np.std(values, ddof=1))
    sem = sample_std / np.sqrt(len(values))
    return mean, sample_std, float(sem)


def percent_diff(exp_value: float, theory_value: float) -> float:
    return 100.0 * (exp_value - theory_value) / theory_value


def plot_shift_summary(df_compare: pd.DataFrame) -> None:
    """Express both transitions relative to their own reduced-mass prediction."""
    set_plot_style()
    offset = df_compare["Percent_difference_%"].to_numpy()
    error = 100 * df_compare["Sigma_total_A"] / df_compare["Delta_lambda_th_A"]
    fig, ax = plt.subplots(figsize=(4.8, 3.4))
    fig.subplots_adjust(left=.125, right=.955, bottom=.21, top=.85)
    ax.axvline(0, color=GRAY, lw=1.2, ls="--")
    ax.errorbar(offset, [1, 0], xerr=error, fmt="o", ms=6.2, color=BLUE,
                capsize=4, elinewidth=1.6)
    for value, y in zip(offset, [1, 0]):
        ax.annotate(f"{value:+.2f}%", (value, y), xytext=(0, 11), color=BLUE,
                    ha="center", textcoords="offset points",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_yticks([1, 0], [r"H$\alpha$", r"H$\beta$"])
    ax.set_ylim(-.56, 1.64)
    ax.margins(x=.10)
    ax.set_xlabel("Deviation from theory (%)")
    ax.set_title("(a)  Reported isotope shifts")
    save_figure(fig, OUTDIR / "day4_shift_summary.png")


def plot_uncertainty_breakdown(df_budget: pd.DataFrame) -> None:
    set_plot_style()
    # Show the two inputs, since adding them in quadrature makes the total
    # almost indistinguishable from the calibration term on this scale.
    stat = df_budget["Statistical_SEM_A"].to_numpy()
    cal = df_budget["Calibration_A"].to_numpy()
    fig, ax = plt.subplots(figsize=(4.8, 3.4))
    fig.subplots_adjust(left=.125, right=.955, bottom=.21, top=.85)
    ax.hlines([1, 0], stat, cal, color="#bbc5cc", lw=1.3)
    ax.plot(stat, [1, 0], "o", color=BLUE, label="Trial SEM", ms=6.5)
    ax.plot(cal, [1, 0], "D", color=ORANGE, label="Calibration", ms=6)
    ax.set_yticks([1, 0], [r"H$\alpha$", r"H$\beta$"])
    ax.set_ylim(-.55, 1.78)
    ax.set_xlim(left=0, right=1.12*max(cal.max(), stat.max()))
    ax.set_xlabel("Uncertainty (Å)")
    ax.set_title("(b)  Sources of uncertainty")
    ax.legend(loc="upper center", ncol=2, handletextpad=.25, columnspacing=1.0)
    save_figure(fig, OUTDIR / "day4_uncertainty_breakdown.png")


def plot_example_scans() -> None:
    """Show one matched pair of increasing-wavelength scans in the time domain."""
    if __package__:
        from .fit_from_raw import fit_window, load_csv, model, peak_guesses
    else:
        from fit_from_raw import fit_window, load_csv, model, peak_guesses

    directory = Path(__file__).resolve().parent
    scans = directory.parent / "data" / "hd" / "day4_new_lamp"
    windows = json.loads((directory / "windows.json").read_text(encoding="utf-8"))
    set_plot_style()
    for stem, line, name in [
        ("6559-6561_L-H_trail_2.csv", r"H$\alpha$", "halpha"),
        ("4859-4862_L-H_trail_2.csv", r"H$\beta$", "hbeta"),
    ]:
        time, signal = load_csv(scans / stem)
        window = windows[stem]
        lo = max(window["left_s"], time[0])
        hi = min(window["right_s"], time[-1])
        mask = (time >= lo) & (time <= hi)
        seeds = peak_guesses(time[mask], signal[mask], window["expected_dt_s"])
        params, _, _ = fit_window(time, signal, lo, hi, *seeds)
        fig, ax = plt.subplots(figsize=(4.8, 3.65))
        fig.subplots_adjust(left=.18, right=.955, bottom=.19, top=.86)
        ax.plot(time[mask], signal[mask], lw=.5, color=BLUE, rasterized=True)
        grid = np.linspace(lo, hi, 1400)
        ax.plot(grid, model(grid, *params), color=ORANGE, lw=1.6)
        ax.set(xlim=(lo, hi), xlabel="Scan time (s)", ylabel="Detector signal (V)",
               title=f"{line} doublet")
        ax.margins(y=.1)
        save_figure(fig, OUTDIR / f"scan_{name}.png")


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    compare_rows: list[dict[str, float | str]] = []
    budget_rows: list[dict[str, float | str]] = []
    summary: dict[str, object] = {"day": "Day4", "inputs": {}, "outputs": {}}

    for line_key, trials in DAY4_TRIALS.items():
        mean_value, sample_std, sem = mean_sem(trials)
        theory_value = THEORY[line_key]
        calibration_term = CAL_TERM[line_key]
        total_quadrature = float(np.sqrt(sem**2 + calibration_term**2))

        final_value, final_total = FINAL_REPORTED[line_key]
        pct_diff = percent_diff(final_value, theory_value)
        display_label = LINE_LABELS[line_key]

        compare_rows.append(
            {
                "Line": display_label,
                "Delta_lambda_exp_A": final_value,
                "Sigma_total_A": final_total,
                "Delta_lambda_th_A": theory_value,
                "Percent_difference_%": pct_diff,
            }
        )

        budget_rows.append(
            {
                "Line": display_label,
                "Statistical_SEM_A": sem,
                "Calibration_A": calibration_term,
                "Total_quadrature_A": total_quadrature,
                "Final_reported_total_A": final_total,
            }
        )

        summary["inputs"][line_key] = {
            "trials_A": trials.tolist(),
            "theory_A": theory_value,
            "calibration_term_A": calibration_term,
            "final_reported_A": final_value,
            "final_reported_total_A": final_total,
        }
        summary["outputs"][line_key] = {
            "line_label": display_label,
            "trial_mean_A": mean_value,
            "trial_sample_std_A": sample_std,
            "trial_SEM_A": sem,
            "quadrature_total_A": total_quadrature,
            "final_reported_A": final_value,
            "final_reported_total_A": final_total,
            "percent_difference_%": pct_diff,
        }

    df_compare = pd.DataFrame(compare_rows)
    df_budget = pd.DataFrame(budget_rows)

    df_compare.to_csv(OUTDIR / "day4_tableII_compare.csv", index=False)
    df_budget.to_csv(OUTDIR / "day4_tableIII_error_budget.csv", index=False)

    with open(OUTDIR / "day4_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    plot_shift_summary(df_compare)
    plot_uncertainty_breakdown(df_budget)
    plot_example_scans()

    print("Wrote:")
    print(" -", OUTDIR / "day4_tableII_compare.csv")
    print(" -", OUTDIR / "day4_tableIII_error_budget.csv")
    print(" -", OUTDIR / "day4_summary.json")
    print(" -", OUTDIR / "day4_shift_summary.png")
    print(" -", OUTDIR / "day4_uncertainty_breakdown.png")


if __name__ == "__main__":
    main()
