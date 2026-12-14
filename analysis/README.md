# Reproduce the Day 4 analysis

Run these commands from the `analysis/` directory after installing the [requirements](requirements.txt).

## Reported measurements and trial statistics

```bash
python recompute_tables_day4.py
```

The four trials per line, calibration terms, theoretical estimates and final measurements
are transcribed from the [report source](../report/src/main.tex). The script writes
the following files to [results](../results/).

- [Comparison](../results/day4_tableII_compare.csv) uses the reported final shifts and computes signed differences from theory.
- [Error budget](../results/day4_tableIII_error_budget.csv) recomputes the standard error and quadrature total from the listed trials and calibration term. The last column retains the report’s quoted total for comparison.
- [JSON](../results/day4_summary.json) records the inputs and both sets of results.
- The PNG and SVG figures show deviations from theory and the two uncertainty terms.
- The two trial 2 scans show the constrained fits in seconds. These overlays use the raw files and the windows below. The tables use the published lab values independently.

## Optional raw scan fits

```bash
python fit_from_raw.py --batch ../data/hd/day4_new_lamp --plot
python fit_from_raw.py --csv ../data/hd/day4_new_lamp/6559-6561_L-H_trail_2.csv --left 5 --right 47 --plot
```

Each input CSV contains time in seconds and detector signal in volts.
The script looks up the filename in [windows.json](windows.json). Explicit
`--left` and `--right` bounds override the stored window. Batch mode skips
byte-identical files, including the second copy of Hα trial 3.

The fitter locates separate local maxima in a smoothed trace. The expected separation
helps select the starting pair. Both centers then vary freely within the window in a
two-Gaussian fit with a linear baseline to the unsmoothed samples. A fitted center
at the boundary triggers a warning. Review the `results/fit_*.png` overlays before
interpreting a separation. The output is in seconds and does not include a new
mercury calibration.
