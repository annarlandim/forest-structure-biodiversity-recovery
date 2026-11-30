# HH_synthesis

Code and data for the manuscript on whether recovery time or forest structure drives biodiversity recovery across 13 communities in recovering tropical forests (Reassembly chronosequence, Ecuadorian Chocó).

Author: Anna Rebello Landim

## How to run

1. Open `HH_synthesis.Rproj` in RStudio. All paths are relative to the project root through `here()`.
2. Run `Workflow.R`. It restores the package versions in `renv.lock`, installs CmdStan if needed, and then sources every script in order: the main analysis first, then the supplementary analyses.

Fitting all models takes hours to days. Each modelling script saves its fits as `.rds` files under `Output/`, and the output scripts read those files, so a section can be rerun on its own once its fits exist. MCMC results will differ slightly between runs and machines (at the level of Monte Carlo error).

## Folder structure

```
Data/Raw/              raw explanatory (forest structure) and response (community) data
Data/Processed/        cleaned data and structure indices produced by scripts 01-03
R/Utils.R              custom functions (bootstrapped rarefaction)
Scripts/               main analysis, numbered in run order (01-08)
Scripts/Supplementary/ supplementary analyses (S1-S6)
Output/                fitted models, tables and figures
Workflow.R             master script
```

## Main analysis

| Script | What it does |
|---|---|
| `01_exp_data_cleaning.R` | Per-plot means and dispersions (δ) of the forest-structure variables |
| `02_resp_data_cleaning.R` | Abundance, raw and rarefied richness per assemblage and plot |
| `03_PCAs.R` | PCAs giving the amount of forest structure and within-plot structural heterogeneity indices; projection of old-growth plots onto the recovery axes |
| `04_VIFs.R` | Variance inflation factors among predictors (Methods) |
| `05_model_selection.R` | Choice of response families and functional forms (LOO); console output only |
| `06_assemblage_SEMs.R` | Hypothesis-specified SEMs for the 13 assemblages, horseshoe priors |
| `07_pooled_SEM.R` | Pooled hypothesis-specified SEM across assemblages, horseshoe priors, plus the plot-level structural equations (n = 45) |
| `08_outputs_figures_tables.R` | Standardized path coefficients, Bayesian R² and its decomposition, Fig. 2, Fig. S1, Fig. S3, Tables S1 and S2 |

## Supplementary analyses

Each analysis follows the same three steps as the main analysis: assemblage-specific SEMs, pooled SEM, outputs.

| SI analysis | Scripts (in `Scripts/Supplementary/`) |
|---|---|
| Full model (all paths freely estimated), Table S3 | `S1_full_model/S1_01`–`S1_03` |
| Land-use legacy as a predictor, Table S4 | `S2_legacy/S2_01`–`S2_03` |
| Rarefied richness, Fig. S4 | `S3_rarefied/S3_01`–`S3_03` |
| Vertical vegetation heterogeneity instead of the PCA indices, Fig. S5 | `S4_VVH/S4_01`–`S4_03` |
| Default instead of horseshoe priors, Fig. S6 | `S5_default_priors/S5_01`–`S5_03` |
| Correlations with other covariates (SSCI, AGB, tree diversity, forest cover), Fig. S2 | `S6_covariate_correlations.R` |

## Data

The raw data are also publicly available at: [add data repository and DOI].

Nocturnal insects were sampled but are excluded from all analyses, because their abundance values do not reflect true abundance.

## Software

R with the package versions recorded in `renv.lock` (restored by `renv::restore()`). Models are fitted with brms (Stan backend via rstan; cmdstanr for the null model of the R² decomposition in `08`).

## License

This repository is released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0). See `LICENSE`.
