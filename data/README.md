# Analytical inputs

Each of the three scenarios contains 100 replicates. Within each replicate, the `model` identifier links the nine candidates across the SS3 and hindcast tables.

| Path within each scenario | Content |
| --- | --- |
| `SS3/sim001.RData` through `sim100.RData` | One list named `SS3` per replicate |
| `Hindcast/sim001.RData` through `sim100.RData` | One list named `Hindcast` per replicate |
| `OM.csv` | 149 reference values shared by the 100 replicates. Key by variable and year |
| `BM.csv` | 14,900 benchmark records with point estimates, mixture medians and central 80% interval bounds. Key by replicate, variable and year |

## SS3 tables

- `model_info` gives scenario, replicate, model, natural mortality, steepness and parameter count.
- `likelihood` contains the total negative log likelihood and individual components. AIC uses the total and the number of parameters.
- `timeseries` holds SSB, F, SSB/SSBMSY, F/FMSY and standard deviations. SSB extends to 2023 and F ends in 2022. Missing F-related fields in 2023 are intentional.
- `reference_points` holds FMSY, MSY, SSBMSY and their standard deviations.
- `correlation` holds annual correlations among FMSY, F/FMSY and SSB. The two special correlations appear only in the 1950 and 2022 rows. The latter pairs the biomass ratio in 2023 with the fishing ratio in 2022.

## Hindcast tables

The forecast origin is 2022 minus the peel number. One-step targets cover 2013–2022. Two- and three-step targets cover 2018–2022. The main weighting analysis uses the ten one-step years.

- `retro` holds ten paired endpoints per candidate for the two retrospective ratios. Use one signed value of `rho_B_used` and `rho_F_used` per model. These fields contain the scores used for weighting.
- `hind_cpue` contains observed indices and predicted CPUE by fleet, year and horizon.
- `hind_age` gives mean catch age over ages 1–10 for fleet 3 under the full and peeled models.
- `hind_CAAL` contains fleet 3 observed counts and predicted probabilities for ages 0–10 by length, year and horizon.
- `training` provides the mean absolute annual difference through 2012. Two CPUE scales are shared across candidates and nine age scales are model-specific. The original ten-year one-step age MAE is supplied for age rows. Use the stored precision for optimization.

## Common files

`base_counts.csv` contains the original random-stream allocation for three paired sampling methods. Each row is keyed by scenario, replicate and candidate. The counts preserve the order of random draws when the number of draws based on the current weights changes. The weights are estimated independently from the analytical inputs.

`manifest.csv` lists the relative paths and MD5 checksums of the 607 analytical input files. The pipeline verifies these checksums before estimation.
