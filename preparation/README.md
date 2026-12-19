# Optional extraction from original SS3 runs

These scripts extract analytical inputs from previously fitted SS3 models. The main analysis uses the supplied inputs and runs independently of this step.

## Requirements

Extraction requires Windows, the original study directories, the study’s SS3 executable, R, `r4ss` and `data.table`. The reference environment uses R 4.5.2 and r4ss 1.51.0.

- `SS3_ROOT` contains Scenario1, Scenario2 and Scenario3. Each has `ensemble`, `hindcast_SS`, `hindcast_Age`, `hindcast_kell`, `TruespecFolder`, `Data_truespec`, `Data` and `CodeBase/SS.exe`.
- `SS3_REPLACEMENT` specifies the supplementary run directory.
- The Data directories contain Stock.Rdata, retrospective scores, CAAL_pred_obs.rds, hindage_origin.csv and CPUE scores. Data_truespec contains benchmark summaries. Training scales and age scores are supplied in `MASE_scales.csv` and `MASE_sim048.csv`.

## Run from the repository root

Set the two paths for your system. The paths below are examples.

```r
Sys.setenv(SS3_ROOT = "D:/study/SS3_runs",
           SS3_REPLACEMENT = "D:/study/supplementary/Scenario2",
           SS3_WORKERS = "4")
source("preparation/rebuild_inputs.R")
```

1. `01_extract_SS3_batch.R` reads model outputs and selected correlations.
2. `02_extract_Hindcast_batch.R` reads one-step predictions and recalculates missing multi-step conditional age probabilities in temporary folders. It uses fixed parameters and checks parameter and objective agreement.
3. `prepare_inputs_batch.R` extracts OM truth and BM point estimates and interval summaries.

The wrapper saves files in `rebuilt/data/`, copies the archived paired draw counts, and compares the rebuilt objects to `data/`. Inspect `rebuilt/input_checks.csv` for agreement. The scripts leave the original runs and the bundled analysis files untouched.
