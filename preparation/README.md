# Optional extraction from original SS3 runs

Skip this directory to reproduce the paper from the bundled analytical inputs. The default workflow needs only R. These scripts are provided for researchers with access to the original fitted SS3 runs. They do not simulate new data or fit the full models again.

## Requirements

Use Windows, the study's SS3 executable, R with r4ss and data.table, and the original study directories. Tested with R 4.5.2 and r4ss 1.51.0. Do not pass an untrusted executable.

- `SS3_ROOT` contains Scenario1, Scenario2 and Scenario3. Each has `ensemble`, `hindcast_SS`, `hindcast_Age`, `hindcast_kell`, `TruespecFolder`, `Data_truespec`, `Data` and `CodeBase/SS.exe`.
- `SS3_REPLACEMENT` points to the separate Scenario2 replacement tree, with its outputs filed under sim48. The extraction checks that the data file matches simulation 114.
- The Data trees include Stock.Rdata, historical retrospective scores, CAAL_pred_obs.rds, hindage_origin.csv and the replacement CPUE scores. Data_truespec contains the archived benchmark summaries. The selected historical scale and age-score inputs are included here in `MASE_scales.csv` and `MASE_sim048.csv`.

## Run from the repository root

Set the two paths for your system. The paths below are examples.

```r
Sys.setenv(SS3_ROOT = "D:/study/SS3_runs",
           SS3_REPLACEMENT = "D:/study/S2sens_114/Scenario2",
           SS3_WORKERS = "4")
source("preparation/rebuild_inputs.R")
```

1. `01_extract_SS3_batch.R` reads model outputs and selected correlations.
2. `02_extract_Hindcast_batch.R` reads one-step predictions and recalculates missing multi-step conditional age probabilities in temporary folders. It uses fixed parameters and checks parameter and objective agreement.
3. `prepare_inputs_batch.R` extracts OM truth and BM point estimates and interval summaries.

The wrapper saves files in `rebuilt/data/`, copies the archived paired draw counts, and compares the rebuilt objects to `data/`. Inspect `rebuilt/input_checks.csv` for agreement. The scripts leave the original runs and the bundled analysis files untouched.
