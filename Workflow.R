# =============================================================================
# Project: Forest structure, recovery time and biodiversity recovery across
#          13 assemblages in the Ecuadorian Chocó (Reassembly chronosequence)
# Author:  Anna Rebello Landim
# Description: Master script. Sources every analysis script in run order.
#
# The main analysis (01-08) reproduces every result in the main text. The
# supplementary analyses (Scripts/Supplementary, S1-S6) each follow the same
# pattern: assemblage-specific SEMs, pooled SEM, outputs. They need the main
# fits, so run them after section 08.
#
# Most scripts fit brms/Stan models and take hours to days in total. Fitted
# models are saved under Output/Models/ (and Output/Legacy, Output/Rarefied,
# Output/VVH); the output scripts read those .rds files, so individual
# sections can be run on their own once the fits exist. See README.md.
# =============================================================================

# 0. Setup --------------------------------------------------------------------

renv::restore()          # Install the package versions recorded in renv.lock

library(here)

source(here("R", "Utils.R"))   # Custom functions (rarefaction)

pkgs <- c(
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "stringr",
  "vegan",
  "BIOMASS",   # above-ground biomass calculation
  "psych",     # PCAs
  "brms",      # SEMs
  "car",       # VIFs
  "GGally",
  "purrr",
  "loo",
  "posterior",
  "tidybayes",
  "patchwork",
  "svglite",
  "bayestestR",
  "flextable",
  "officer",
  "tidyverse",
  "cmdstanr",
  "writexl"
)

lapply(pkgs, library, character.only = TRUE)

# CmdStan is only needed for the null model of the R2 decomposition (08)
if (is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  cmdstanr::check_cmdstan_toolchain(fix = TRUE)
  cmdstanr::install_cmdstan(cores = 4)
}


# =============================================================================
# MAIN ANALYSIS
# =============================================================================

# 1. Data -----------------------------------------------------------------------

source(here("Scripts", "01_exp_data_cleaning.R"))    # forest structure per plot
source(here("Scripts", "02_resp_data_cleaning.R"))   # abundance and richness per assemblage

# 2. Structure indices and collinearity -----------------------------------------

source(here("Scripts", "03_PCAs.R"))                 # amount of structure, structural heterogeneity
source(here("Scripts", "04_VIFs.R"))                 # VIFs reported in the Methods

# 3. Model selection (families and functional forms) ----------------------------
# Long run, console output only: the decisions are hard-coded in 06 and in the
# SI model scripts.

source(here("Scripts", "05_model_selection.R"))

# 4. Hypothesis-specified SEMs, horseshoe priors --------------------------------

source(here("Scripts", "06_assemblage_SEMs.R"))      # 13 assemblage-specific SEMs
source(here("Scripts", "07_pooled_SEM.R"))           # pooled SEM + plot-level structural equations

# 5. Outputs, figures and tables ------------------------------------------------

source(here("Scripts", "08_outputs_figures_tables.R"))


# =============================================================================
# SUPPLEMENTARY ANALYSES
# =============================================================================

# S1. Full model (all paths freely estimated) -----------------------------------

source(here("Scripts", "Supplementary", "S1_full_model", "S1_01_assemblage_SEMs.R"))
source(here("Scripts", "Supplementary", "S1_full_model", "S1_02_pooled_SEM.R"))
source(here("Scripts", "Supplementary", "S1_full_model", "S1_03_outputs.R"))

# S2. Land-use legacy added as a predictor --------------------------------------

source(here("Scripts", "Supplementary", "S2_legacy", "S2_01_assemblage_SEMs.R"))
source(here("Scripts", "Supplementary", "S2_legacy", "S2_02_pooled_SEM.R"))
source(here("Scripts", "Supplementary", "S2_legacy", "S2_03_outputs.R"))   # needs S1_03

# S3. Rarefied richness ---------------------------------------------------------

source(here("Scripts", "Supplementary", "S3_rarefied", "S3_01_assemblage_SEMs.R"))
source(here("Scripts", "Supplementary", "S3_rarefied", "S3_02_pooled_SEM.R"))
source(here("Scripts", "Supplementary", "S3_rarefied", "S3_03_outputs.R"))

# S4. Single structural variable (VVH) instead of the PCA indices ---------------

source(here("Scripts", "Supplementary", "S4_VVH", "S4_01_assemblage_SEMs.R"))
source(here("Scripts", "Supplementary", "S4_VVH", "S4_02_pooled_SEM.R"))
source(here("Scripts", "Supplementary", "S4_VVH", "S4_03_outputs.R"))

# S5. Default priors instead of the horseshoe -----------------------------------

source(here("Scripts", "Supplementary", "S5_default_priors", "S5_01_assemblage_SEMs.R"))
source(here("Scripts", "Supplementary", "S5_default_priors", "S5_02_pooled_SEM.R"))
source(here("Scripts", "Supplementary", "S5_default_priors", "S5_03_outputs.R"))

# S6. Correlations with other plot-level covariates (SSCI, AGB, tree diversity,
#     forest cover) -------------------------------------------------------------

source(here("Scripts", "Supplementary", "S6_covariate_correlations.R"))


# =============================================================================
# End of pipeline
# =============================================================================
