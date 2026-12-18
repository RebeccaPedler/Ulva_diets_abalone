# Ulva_diets_abalone

# Does Ulva pay? A probabilistic cost–benefit analysis of macroalgal dietary supplementation in farmed greenlip abalone (*Haliotis laevigata* Donovan)

**Manuscript in preparation**

---

## Repository structure

```
Ulva_diets_abalone/
├── code/
│   ├── 00_helpers.R                     # Loads packages, sets fonts and defines shared helper functions
│   ├── 01_clean_data.R                  # Data inspection, cleaning, ICC check and tank-level dataset
│   ├── 02_bayesian_weight_models.R      # Bayesian models of final (log) weight
│   ├── 03_bayesian_SGR_models.R         # Bayesian models of specific growth rate (SGR)
│   ├── 04_bayesian_mortality_models.R   # Effect of mortality on growth, and weekly mortality hazard models
│   ├── 05_economic_models.R             # Economic modelling (break-even Ulva meal price, days saved)
│   ├── 06_bayesian_heavy_metal_models.R # Heavy metal concentrations by diet and tissue
│   └── 07_session_info.R                # Records R session information for reproducibility
├── data/
│   ├── individual_abalone_data.csv      # Individual-level abalone measurements
│   ├── per_capita_feed.csv              # Daily feed, water temperature, running tank counts and per-capita feed
│   ├── tank_data.csv                    # Tank-level dataset (12 rows), written by 01_clean_data.R
│   ├── heavy_metals.csv                 # Heavy metal concentrations in foot and viscera, by tank
│   └── metadata.csv                     # Data dictionary for all data files
├── models/                              # Saved brms model fits (.rds), written by scripts 01–04 and 06
├── figures/                             # Figures from scripts 01–06
│   ├── diagnostics/                     # MCMC trace plots and posterior predictive checks (scripts 01–04 and 06)
│   └── icons/                           # Image used in the heavy metal forest plot
├── outputs/                             # Results from 05_economic_models.R saved as .csv files
└── README.md
```

---

## Data

### `individual_abalone_data.csv`
Individual-level records for 93,516 abalone across 12 tanks (four tanks per diet: control, *Ulva* and wakame). A full data dictionary is provided in `metadata.csv`.

### `per_capita_feed.csv`
Daily records of water temperature (minimum, maximum and average), feed delivered per tank (kg) and live abalone counts for each tank across the 131-day trial (10 November 2025 to 20 March 2026). A full data dictionary is provided in `metadata.csv`.

### `tank_data.csv`
Tank-level dataset (one row per tank) created by `01_clean_data.R` 

### `heavy_metals.csv`
Arsenic (total), cadmium, lead, mercury and iron concentrations (mg/kg) in foot muscle and viscera, with one sample of each tissue per tank. A full data dictionary is provided in `metadata.csv`.

### `metadata.csv`
Data dictionary for all data files.

---

## Code

Scripts are numbered and should be run in order within a single R session. Script 01 does not load packages itself, so source `00_helpers.R` first. Scripts 02–04 and 06 then source `00_helpers.R` again. 

### `00_helpers.R`
Loads the required packages and registers the figure font. Defines the shared helper functions used by scripts 02, 03, 04 and 06:

- `posterior_summary_table()`: summary tables of posterior estimates
- `pct()`: converts log-scale effects to percentage change
- `get_effects()` and `summarise_effects()`: extract and summarise posterior effects
- `plot_effects()`: draws posterior effect plots

### `01_clean_data.R`
Loads the individual-level and per-capita feed data, inspects and cleans the data, and compares starting conditions and moderators across diets. Fits an intercept-only model with a tank random effect to estimate the intra-class correlation. Writes `data/tank_data.csv`.

### `02_bayesian_weight_models.R`
Bayesian  models of tank mean log final weight, with diet and per-capita feed as predictors. 

### `03_bayesian_SGR_models.R`
Calculates tank-level SGR (% per day) from tank mean weight, starting weight and trial length, and fits Bayesian  models with diet, per-capita feed and starting weight. 

### `04_bayesian_mortality_models.R`
Tests whether mortality influenced growth, then fits weekly mortality hazard models (binomial, complementary log-log link) to assess the effects of water temperature, diet, starting density and starting weight. 

### `05_economic_models.R`
Builds break-even *Ulva* meal price distributions and a probability-of-saving curve across a range of *Ulva* meal prices, using the primary SGR model (`fit_sgr_final.rds`). 

### `06_bayesian_heavy_metal_models.R`
Fits one Bayesian model per metal (arsenic, cadmium, lead, mercury and iron) to log concentration, with diet, tissue and their interaction, a tank random effect, and censoring for values below the detection limit.

### `07_session_info.R`
Runs `sessionInfo()` to record the R version, operating system and package versions used for the analysis. The recorded output is reproduced under [Computational environment and reproducibility](#computational-environment-and-reproducibility).

---

## Outputs

`outputs/` contains the following files, all generated by `05_economic_models.R`:

| File | Description |
|---|---|
| `ulva_wakame_premium_curve.csv` | Diet premium vs. algal meal price for *Ulva* and wakame (Part A) |
| `ulva_sgr_economic_summary.csv` | SGR, days saved and break-even summary at the actual meal price (Part B) |
| `ulva_sgr_saving_curve.csv` | Probability of a positive saving across *Ulva* meal prices (Part C) |
| `probability_break_evens.csv` | Highest *Ulva* meal price at each profitability confidence level (Part C) |
| `days_by_target_df.csv` | Sensitivity of days saved to harvest target weight (Part D) |
| `ulva_breakeven_by_confidence.csv` | Break-even *Ulva* meal price at 50%, 95% and 99% confidence, by feed share of operating expenditure and harvest target weight |

---

## Computational environment and reproducibility

All analyses were run in R version 4.6.2 (2026-10-29 ucrt) on Windows 11 (64-bit). Bayesian models were fitted with `brms` 2.24.1 using the `rstan` backend (2.32.7).

The main packages used are `tidyverse`, `brms`, `rstan`, `posterior`, `bayesplot`, `tidybayes`, `patchwork`, `cowplot`, `ggtext`, `ggcorrplot`, `FSA`, `magick`, `ragg`, `scales` and `here`. All file paths are built with `here()` relative to the project root, so the repository can be run from any location once it is opened as an R project, or once a `.here` file is placed in the root folder.

To support computational reproducibility, the R version, operating system, attached packages and package dependencies were recorded after running the scripts, using the following function in `07_session_info.R`:

```r
sessionInfo()
```

The recorded session information is reproduced below.

<details>
<summary>Session information: 07_session_info.R</summary>

```text
R version 4.6.2 (2026-10-29 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 26200)

Matrix products: default
LAPACK version 3.12.1

locale:
[1] LC_COLLATE=English_Australia.utf8
    LC_CTYPE=English_Australia.utf8
    LC_MONETARY=English_Australia.utf8
    LC_NUMERIC=C
    LC_TIME=English_Australia.utf8

time zone: Australia/Adelaide
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base

other attached packages:
 [1] cowplot_1.2.0    magick_2.9.1     scales_1.4.0     ggtext_0.2.0     FSA_0.10.2
 [6] posterior_1.8.1  ggcorrplot_0.3.0 tidybayes_3.0.7  bayesplot_1.17.0 patchwork_1.3.2
[11] brms_2.24.1      Rcpp_1.1.1-1.1   lubridate_1.9.5  forcats_1.0.1    stringr_1.6.0
[16] dplyr_1.2.1      purrr_1.3.0      readr_2.2.0      tidyr_1.3.2      tibble_3.3.1
[21] ggplot2_4.0.5    tidyverse_2.0.0  here_1.0.2

loaded via a namespace (and not attached):
 [1] svUnit_1.0.8          tidyselect_1.2.1      farver_2.1.2          loo_2.9.0
 [5] S7_0.2.2              TH.data_1.1-5         tensorA_0.36.2.1      digest_0.6.39
 [9] estimability_1.5.1    timechange_0.4.0      lifecycle_1.0.5       StanHeaders_2.32.10
[13] survival_3.8-12       magrittr_2.0.5        compiler_4.6.2        rlang_1.3.0
[17] tools_4.6.2           utf8_1.2.6            labeling_0.4.3        bridgesampling_1.2-1
[21] bit_4.6.0             curl_7.1.0            pkgbuild_1.4.8        plyr_1.8.9
[25] xml2_1.5.2            RColorBrewer_1.1-3    multcomp_1.4-30       abind_1.4-8
[29] withr_3.0.2           grid_4.6.2            stats4_4.6.2          xtable_1.8-8
[33] inline_0.3.21         emmeans_2.0.4         MASS_7.3-65           cli_3.6.6
[37] mvtnorm_1.3-7         crayon_1.5.3          ragg_1.5.2            generics_0.1.4
[41] RcppParallel_5.1.11-2 reshape2_1.4.5        tzdb_0.5.0            commonmark_2.0.0
[45] rstan_2.32.7          splines_4.6.2         parallel_4.6.2        matrixStats_1.5.0
[49] vctrs_0.7.3           V8_8.2.0              Matrix_1.7-6          sandwich_3.1-1
[53] jsonlite_2.0.0        litedown_0.9          hms_1.1.4             arrayhelpers_1.1-0
[57] bit64_4.8.0           systemfonts_1.3.2     ggdist_3.3.3          glue_1.8.1
[61] codetools_0.2-20      distributional_0.7.0  stringi_1.8.7         gtable_0.3.6
[65] QuickJSR_1.10.0       pillar_1.11.1         Brobdingnag_1.2-9     R6_2.6.1
[69] textshaping_1.0.5     rprojroot_2.1.1       vroom_1.7.1           lattice_0.23-1
[73] markdown_2.0          backports_1.5.1       gridtext_0.1.6        rstantools_2.6.0
[77] gridExtra_2.3         coda_0.19-4.1         nlme_3.1-170          checkmate_2.3.4
[81] xfun_0.57             zoo_1.8-15            pkgconfig_2.0.3
```

</details>

---

## Citation

Citation details will be added on submission. In the meantime, if you use these data or code, please contact the corresponding author.

## Contact

Rebecca Pedler
rebecca.pedler@yumbah.com
College of Science and Engineering, Flinders University
Yumbah Aquaculture, Port Lincoln SA
