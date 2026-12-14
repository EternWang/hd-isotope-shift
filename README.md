# Hydrogen–deuterium isotope shifts

How far apart are the hydrogen and deuterium lines in the Balmer spectrum?
We scanned each doublet four times. The measured Hα shift was **0.85% above**
the reduced-mass prediction. Hβ was **4.52% below** it.

[Lab report](report/HD_final_report.pdf) · [Scan log](data/metadata.csv) · [Analysis notes](analysis/README.md) · [Results](results/day4_summary.json)

<img src="results/scan_halpha.svg" width="398" alt="H-alpha trial 2 has two separated peaks. A two-Gaussian model overlays the voltage trace."> <img src="results/scan_hbeta.svg" width="398" alt="In H-beta trial 2, the weaker peak overlaps the stronger peak.">

These are the second scans of [Hα](data/hd/day4_new_lamp/6559-6561_L-H_trail_2.csv)
and [Hβ](data/hd/day4_new_lamp/4859-4862_L-H_trail_2.csv). The orange curves fit
two Gaussians and a linear baseline to the detector voltage. The weaker Hβ
peak appears as a shoulder.

## Comparison with theory

<img src="results/day4_shift_summary.svg" width="398" alt="H-alpha's uncertainty interval includes the prediction at zero. H-beta lies below it."> <img src="results/day4_uncertainty_breakdown.svg" width="398" alt="For both lines the calibration term is larger than the standard error of four trials.">

| Line | Reported shift (Å) | Theory (Å) | Trial mean ± SEM (Å) | Calibration (Å) |
| --- | ---: | ---: | ---: | ---: |
| Hα | 1.801 ± 0.052 | 1.7858 | 1.8069 ± 0.0040 | 0.051 |
| Hβ | 1.263 ± 0.039 | 1.3228 | 1.2705 ± 0.0084 | 0.038 |

**(a)** Error bars use the [report’s final uncertainties](results/day4_tableII_compare.csv).
The report lists the calibrated shifts separately from the individual trials
and leaves the conversion between them unspecified. The comparison keeps the
reported values.

**(b)** Calibration dominates the [uncertainty budget](results/day4_tableIII_error_budget.csv).
The standard errors above use the sample standard deviation divided by √4.
The report quotes 0.0044 Å and 0.0085 Å for the statistical errors.

## Reproduce the analysis

```bash
python -m pip install -r analysis/requirements.txt
python analysis/recompute_tables_day4.py
python -m unittest discover -s tests
```

To inspect every scan, run `python analysis/fit_from_raw.py --batch data/hd/day4_new_lamp --plot`.
One fitted center in Hα trial 1 hits the [window boundary](analysis/windows.json).
The script flags that fit and withholds its separation. The scan fits are in
seconds and leave the calibrated values unchanged.

Hongyu Wang and Cici Zhang worked with Philip Lubin at UC Santa Barbara.
Hongyu Wang maintains the analysis code.
