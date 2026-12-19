# Model averaging in Stock Synthesis assessments

This repository reproduces the analysis of nine weighting methods across three simulation scenarios. Each scenario comprises 100 replicates with nine candidate Stock Synthesis (SS3) models per replicate. A benchmark model (BM) provides a tenth method for performance evaluation.

**[View the annotated R guide online](https://rzw-lab.github.io/SS3-model-averaging/)** · [Input data dictionary](data/README.md) · [Optional data extraction](preparation/README.md)

The guide presents a worked example in R, outputs for a single replicate and performance comparisons across replicates. For offline use, open `docs/index.html` in a browser.

## Reproduce the analysis

Clone or extract the repository to a writable directory. The analysis starts from archived SS3 estimates and hindcast predictions. It runs offline using packages distributed with R. The reference environment is 64-bit R 4.5.2 on Windows.

From the project root, run

```sh
Rscript --vanilla run_all.R
```

Alternatively, open `SS3-model-averaging.Rproj` in RStudio and run `source("run_all.R")`, or launch `run_windows.cmd` on Windows. The default is at most four workers. To run sequentially, set `Sys.setenv(MA_WORKERS = "1")` before sourcing the script.

Each run replaces the corresponding files in `results/`. The input files in `data/` and the reference tables in `reference/` remain unchanged.

## Analysis

| Script | Procedure |
| --- | --- |
| `R/01_check_inputs.R` | Verify 607 input files and match candidate identifiers across paired datasets. |
| `R/03_weights.R` | Calculate EQW, AIC-Delta, AIC-L, PNW-B, PNW-F, PNW-CPUE, PNW-AGE, POW-CPUE and POW-AGE weights. |
| `R/04_model_average.R` | Compute weighted point estimates and the 10th, 50th and 90th percentiles of each mixture distribution. |
| `R/05_performance.R` | Compare estimates with operating model (OM) values and rank the nine methods and BM. |
| `R/06_verify.R` | Align rows by identifier and compare 609 output tables with the archived results. |

Both POW methods use BFGS with a softmax parameterization, a penalty coefficient of 0.1 and a maximum of 1,000 iterations. Each mixture targets 20,000 draws. Model-specific counts are rounded independently, with at least one draw per positive weight. The replicate index sets the random seed for each method.

Spawning stock biomass (SSB) spans 1950–2023. The biomass-based exploitation rate (F) spans 1950–2022. Terminal ratios refer to 2023 for SSB/SSBMSY and 2022 for F/FMSY.

## Outputs

Each scenario has its own directory under `results/`. The following paths are relative to `results/Scenario1/`.

| File | Contents |
| --- | --- |
| `weights/Scenario1_sim001_weights.csv` | Candidate weights for one replicate |
| `estimates/Scenario1_sim001_estimates.csv` | Point estimates, medians, central 80% intervals and draw counts |
| `Scenario1_RE.csv` | Relative errors of point estimates and medians by replicate, method, variable and year |
| `Scenario1_metrics.csv` | Accuracy, bias, interval coverage, relative interval width and ranks for four quantities |
| `Scenario1_IPS.csv` | Integrated performance ranks (IPR) and scores (IPS) |

For each quantity, methods are ranked by mean absolute relative error, absolute mean relative error and absolute deviation from 80% coverage. The primary analysis uses mixture medians. The IPR averages the twelve ranks, with ties assigned their mean rank. Higher IPS values indicate better relative performance, with `IPS = 100 × (10 − IPR) / 9`.

## Verification

The final step compares each numeric entry using `abs(new - reference) / max(1, abs(reference))` with a tolerance of `1e-10`. A successful run reports `All tables passed.` and zero mismatches in all 609 rows of `results/verification.csv`. If discrepancies occur, check the R version and numerical libraries before interpreting differences.

