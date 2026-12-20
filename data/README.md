# Analytical inputs

Each of the three scenarios contains 100 replicates. Within each replicate, the `model` identifier links the nine candidates across the SS3 and hindcast tables.

| Path within each scenario | Content |
| --- | --- |
| `SS3/sim001.RData` through `sim100.RData` | One list named `SS3` per replicate |
| `Hindcast/sim001.RData` through `sim100.RData` | One list named `Hindcast` per replicate |
| `OM.csv` | 149 reference values shared by the 100 replicates. Key by variable and year |
| `BM.csv` | 14,900 benchmark records with point estimates, simulated medians and central 80% interval bounds. Key by replicate, variable and year |

## SS3 tables

- `model_info` gives scenario, replicate, model, natural mortality, steepness and parameter count.
- `likelihood` contains the total negative log likelihood and individual components. AIC uses the total and the number of parameters.
- `timeseries` holds SSB, F, SSB/SSBMSY, F/FMSY and standard deviations. SSB extends to 2023 and F ends in 2022. Missing F-related fields in 2023 are intentional.
- `reference_points` holds FMSY, MSY, SSBMSY and their standard deviations.
- `correlation` holds annual correlations among FMSY, F/FMSY and SSB. The two special correlations appear only in the 1950 and 2022 rows. The latter pairs the biomass ratio in 2023 with the fishing ratio in 2022.

## Hindcast tables

The main analysis uses one-step conditional hindcasts for 2013–2022. Two- and three-step hindcasts cover 2018–2022. The forecast origin is 2022 minus the peel number.

- `retro` holds ten paired endpoints per candidate for the two retrospective ratios. Use one signed value of `rho_B_used` and `rho_F_used` per model. These fields contain the scores used for weighting.
- `hind_cpue` contains observed indices and predicted CPUE by fleet, year and horizon.
- `hind_age` gives mean catch age over ages 1–10 for fleet 3 under the full and peeled models.
- `hind_CAAL` contains fleet 3 observed counts and predicted probabilities for ages 0–10 by length, year and horizon.
- `training` gives the mean absolute annual change in each reference series through 2012. The two CPUE scales are common to all candidates. Each candidate has its own mean-age scale and ten-year mean absolute hindcast error (`age_mae_10y_h1`), both based on its full-data predictions.

## Common files

`base_counts.csv` preserves the sequence of random draws for PNW-CPUE, PNW-AGE and POW-CPUE. The fitted weights determine how many draws each model contributes to the mixture.

`manifest.csv` lists the relative paths and MD5 checksums of the 607 analytical input files. The pipeline verifies these checksums before estimation.
