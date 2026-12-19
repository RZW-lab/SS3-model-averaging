# Comparing ensemble weighting methods for fisheries stock assessment under natural-mortality uncertainty

**[Read the annotated R guide](https://rzw-lab.github.io/SS3-model-averaging/)** · [Data dictionary](data/README.md) · [Input preparation](preparation/README.md)

We compare nine ensemble weighting schemes using a simulation based on the 2024 Atlantic yellowfin tuna (*Thunnus albacares*) assessment. The workflow starts from archived Stock Synthesis (SS3) estimates and conditional hindcasts.

## Simulation design

The operating model (OM) generates observations for four fleets over 1950–2022. Natural mortality (*M*) is constant across ages and years within each scenario. Beverton–Holt steepness (*h*) is 0.77 in all three OMs.

| Scenario | OM *M* (yr⁻¹) | Position in the grid | Unfished recruitment (*R*₀) |
| --- | ---: | --- | ---: |
| 1 | 0.32 | Near the centre | 28,220 |
| 2 | 0.22 | Near the lower bound | 28,495 |
| 3 | 0.38 | Near the upper bound | 28,220 |

Unfished recruitment is in model units. The 100 observation replicates within each scenario share one recruitment history and OM trajectory. The nine candidate estimation models cross *M* ∈ {0.2, 0.3, 0.4} yr⁻¹ with *h* ∈ {0.7, 0.8, 0.9}.

The **benchmark model (BM)** is fitted separately to each replicate with *M* and *h* fixed at their OM values. It enters only the performance comparison, which evaluates the BM and nine weighted ensembles against the OM trajectory.

## Reproduce the analysis

Extract the [repository ZIP](https://github.com/RZW-lab/SS3-model-averaging/archive/refs/heads/main.zip) to a writable directory and run the following command from the project root.

```sh
Rscript --vanilla run_all.R
```

Alternatively, open `SS3-model-averaging.Rproj` in RStudio and run `source("run_all.R")`, or double-click `run_windows.cmd` on Windows. The guide is also available offline at `docs/index.html`.

The workflow uses packages distributed with R. A test run on Windows with 64-bit R 4.5.2 and four workers took about four minutes. This excludes simulation, SS3 fitting and input extraction. For serial execution in RStudio, set `Sys.setenv(MA_WORKERS = "1")` before sourcing the script.

## Weighting schemes

| Scheme in the CSV files | Weighting criterion |
| --- | --- |
| EQW | Equal weights of 1/9 |
| AIC-Delta (AIC-Δ) | Exponential weights based on differences in Akaike information criterion (AIC) |
| AIC-L | Linearly rescaled AIC scores |
| PNW-B, PNW-F | Inverse absolute Mohn’s ρ for SSB/SSB<sub>MSY</sub> and F/F<sub>MSY</sub>, respectively |
| PNW-CPUE | Inverse mean absolute scaled error (MASE) across two catch-per-unit-effort indices |
| PNW-AGE | Inverse MASE of mean catch age relative to each candidate’s full-data prediction |
| POW-CPUE | MASE of the combined index predictions |
| POW-AGE | Multinomial log loss of pooled age probabilities conditional on length |

Predictive normalized weighting (PNW) scores candidates individually. Predictive optimized weighting (POW) estimates weights jointly with a quadratic penalty towards equal weights (λ = 0.1). Both POW schemes use BFGS with a maximum of 1,000 iterations. [Equations and worked examples](https://rzw-lab.github.io/SS3-model-averaging/#weights)

## Analysis and outputs

The supplied inputs include OM trajectories, BM estimates and intervals, retrospective scores, training scales and mean-age errors. Rebuilding these inputs requires the original study files. Each run replaces the corresponding outputs under `results/Scenario1/`, `results/Scenario2/` and `results/Scenario3/`.

| Script | Output or check | Manuscript figures |
| --- | --- | --- |
| [01_check_inputs.R](R/01_check_inputs.R) | 607 files and paired model identifiers | — |
| [03_weights.R](R/03_weights.R) | 300 candidate weight tables in `weights/` | — |
| [04_model_average.R](R/04_model_average.R) | 300 tables in `estimates/` with point estimates, medians, 80% intervals and draw counts | — |
| [05_performance.R](R/05_performance.R) | `*_RE.csv` — relative errors | 2, 4 |
| | `*_metrics.csv` — accuracy, bias, coverage and relative interval width | 3, 5, 6 |
| | `*_IPS.csv` — integrated ranks and scores | 7 |
| [06_verify.R](R/06_verify.R) | 609 tables compared with `reference/` by row identifiers | — |

Spawning stock biomass (SSB) spans 1950–2023. The annual biomass-based exploitation rate (*F*) spans 1950–2022. Terminal ratios use SSB in 2023 and *F* in 2022 relative to their maximum sustainable yield (MSY) reference points.

The primary analysis uses mixture medians. For each quantity, the ten procedures are ranked by mean absolute relative error, absolute mean relative error and absolute deviation from 80% coverage. The integrated performance rank (IPR) averages these three ranks across four quantities, with average ranks for ties. Higher scores indicate better relative performance (`IPS = 100 × (10 − IPR) / 9`).

## Verification

A successful run reports `All tables passed.` and zero mismatches in all 609 rows of `results/verification.csv`. The tolerance for `abs(new - reference) / max(1, abs(reference))` is `1e-10`. Numerical differences can arise across R versions and numerical libraries.
