# =============================================================================
# Project:  Forest Diversity — Resource Availability & Species Diversity
# Author:   Your Name
# Date:     2026-04-07
# Description: Master script. Run this file to reproduce the entire analysis.
# =============================================================================

# 0. Setup --------------------------------------------------------------------

renv::restore()          # Ensure package environment matches lockfile

# if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
library(here)

source(here("R", "Utils.R"))   # Load all custom functions

pkgs <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "stringr",
  "vegan", 
  "BIOMASS", # above-ground biomass calculation
  "psych", # PCAs
  "brms", # SEMs
  "car", # vif to check correlation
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
  "cmdstanr"
  )

# missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
# if (length(missing)) install.packages(missing)

lapply(pkgs, library, character.only = TRUE)

renv::snapshot()

# 1. Data cleaning ------------------------------------------------------------

source(here("scripts", "01_exp_data_cleaning.R"))


# 2. Preparing the final explanatory variables  -------------------------------

source(here("scripts", "02_exp_PCAs.R"))


# 3. Preparing the response variables  -------------------------------

source(here("scripts", "03_resp_data_cleaning.R"))


# 4. Modelling ----------------------------------------------------------------

source(here("scripts", "04_SEMs.R"))


# 5. Figures ------------------------------------------------------------------

source(here("scripts", "04_figures.R"))


# =============================================================================
# End of pipeline
# =============================================================================