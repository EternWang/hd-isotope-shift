# Hydrogen–deuterium isotope shifts in the Balmer series

We measured the spacing between hydrogen and deuterium emission lines with a scanning
monochromator. Four scans per line show that the uncertainty in converting time to
wavelength outweighs the scatter between scans. The reported Hα shift agrees with
reduced-mass theory within its quoted uncertainty. Hβ falls 4.52% below the prediction.

[Lab report](report/HD_final_report.pdf) · [Scan metadata](data/metadata.csv) · [Analysis notes](analysis/README.md) · [Numerical results](results/day4_summary.json)

<img src="results/day4_shift_summary.png" alt="Day 4 reported Hα and Hβ isotope shifts with total uncertainties and reduced-mass theory values." width="780">

## What the calculation reproduces

The [report](report/src/main.tex) lists the individual trial shifts and the final calibrated
measurements separately. The [summary script](analysis/recompute_tables_day4.py) takes both
as inputs. It recomputes the mean and standard error of the four listed shifts, combines the
standard error with the quoted calibration term in quadrature, and compares the report’s
final measurements with theory.

| Line | Trial mean ± SEM (Å) | Calibration term (Å) | Recomputed total uncertainty (Å) | Reported result (Å) | Theory (Å) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Hα | 1.8069 ± 0.0040 | 0.051 | 0.0512 | 1.801 ± 0.052 | 1.7858 |
| Hβ | 1.2705 ± 0.0084 | 0.038 | 0.0389 | 1.263 ± 0.039 | 1.3228 |

The report gives statistical errors of 0.0044 Å and 0.0085 Å. The values above use the
sample standard deviation of the listed trials divided by √4. The report does not specify
a complete transformation from those trial means to the final central values, so the code
preserves the reported values explicitly.

<img src="results/day4_uncertainty_breakdown.png" alt="The calibration terms dominate the recalculated uncertainties for both Balmer lines." width="780">

## Reproduce the tables and figures

From the repository root with Python 3.10 or newer, create a virtual environment.
Activate it with `source .venv/bin/activate` on macOS or Linux, or `.\.venv\Scripts\Activate.ps1` in PowerShell.

```bash
python -m venv .venv
# Activate the environment before installing dependencies.
python -m pip install -r analysis/requirements.txt
python analysis/recompute_tables_day4.py
python -m unittest discover -s tests
```

The [results directory](results/) contains the comparison and uncertainty tables,
the input and output values in JSON, and the two figures above.

### Inspect individual fits

```bash
python analysis/fit_from_raw.py --batch data/hd/day4_new_lamp --plot
```

This optional diagnostic fits two Gaussians and a linear baseline to each scan.
The [time windows](analysis/windows.json) isolate the doublets. Peak overlap and
baseline drift make the fitted separations sensitive to those windows.
The second fitted peak in Hα trial 1 reaches a window edge with the supplied settings. The script flags that fit
and withholds its separation. The diagnostic leaves the Day 4 summary unchanged.

## Attribution

Hongyu Wang and Cici Zhang worked with Philip Lubin, Department of Physics, UC Santa Barbara.
Hongyu Wang maintains the analysis code.
