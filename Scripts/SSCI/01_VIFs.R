##########################################################
## SSCI pipeline -- Step 1: dataset scope decision (VIF) ##
##########################################################

# Predictor set under consideration: mean_ssci, delta_ssci, R_RegTime
# Goal: pick which subset of plots (by Treatment2) to use as the
# primary dataset scope for the SSCI-based SEMs, based on collinearity
# among these three predictors in each candidate scope.
#
# This is a fresh scope decision for the SSCI pipeline -- it does not
# reuse the "data_rec" scope decision made for the PCA-based pipeline.

library(here)
library(dplyr)
library(car)   # vif()

set.seed(1)

# ---- Load data ----------------------------------------------------------

exp_data <- read.csv(here("Data/Processed/exp_data.csv"))
str(exp_data)

# Plots CR15 and PR35 have no row in exp_data at all (no predictor data),
# so they are excluded from every scope below automatically.

# ---- Global recovery-time rank ------------------------------------------

# Convention carried over from the PCA-based pipeline: RegTime == 55
# (old-growth) is recoded to 120 before ranking, and R_RegTime is computed
# once across the full dataset, then merged into every scope subset below.
# (This recoding does not change rank order since 55 was already the max
# RegTime value; kept for consistency/legibility.)

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))

exp_data <- exp_data %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

# ---- Candidate dataset scopes --------------------------------------------

pasture_lvls <- c("active pasture", "pasture regeneration early", "pasture regeneration late")
cacao_lvls   <- c("active cacao", "cacao regeneration early", "cacao regeneration late")
og_lvl       <- "old-growth forest"

datasets <- list(
  "All plots"                     = exp_data,
  "Recovery-only"                 = exp_data %>% filter(Treatment2 != og_lvl),
  "Pasture recovery + old-growth" = exp_data %>% filter(Treatment2 %in% c(pasture_lvls, og_lvl)),
  "Cacao recovery + old-growth"   = exp_data %>% filter(Treatment2 %in% c(cacao_lvls, og_lvl)),
  "Pasture recovery only"         = exp_data %>% filter(Treatment2 %in% pasture_lvls),
  "Cacao recovery only"           = exp_data %>% filter(Treatment2 %in% cacao_lvls),
  "Old-growth only"               = exp_data %>% filter(Treatment2 == og_lvl)
)

# ---- N and missingness per scope -----------------------------------------

scope_summary <- lapply(names(datasets), function(nm) {
  d <- datasets[[nm]]
  tibble(
    scope         = nm,
    n_total       = nrow(d),
    na_mean_ssci  = sum(is.na(d$mean_ssci)),
    na_delta_ssci = sum(is.na(d$delta_ssci)),
    n_complete    = sum(complete.cases(d[, c("mean_ssci", "delta_ssci", "R_RegTime")]))
  )
}) %>% bind_rows()
print(scope_summary)

# ---- VIFs per scope --------------------------------------------------------

# VIF is purely a function of the predictor design matrix, so the response
# used to fit the lm() is arbitrary (rnorm placeholder) -- results do not
# depend on it.

vif_results <- lapply(names(datasets), function(nm) {
  d <- datasets[[nm]] %>% filter(complete.cases(across(c(mean_ssci, delta_ssci, R_RegTime))))

  if (nrow(d) < 5) {
    return(tibble(scope = nm, n = nrow(d), predictor = NA, vif = NA,
                   note = "too few complete rows"))
  }

  if (sd(d$R_RegTime) == 0) {
    m <- lm(rnorm(nrow(d)) ~ scale(mean_ssci) + scale(delta_ssci), data = d)
    v <- vif(m)
    return(tibble(scope = nm, n = nrow(d), predictor = names(v), vif = as.numeric(v),
                   note = "R_RegTime excluded: zero variance in this scope"))
  }

  m <- lm(rnorm(nrow(d)) ~ scale(mean_ssci) + scale(delta_ssci) + scale(R_RegTime), data = d)
  v <- vif(m)
  tibble(scope = nm, n = nrow(d), predictor = names(v), vif = as.numeric(v), note = NA)
}) %>% bind_rows()

print(vif_results, n = 30)

# write.csv(vif_results, here("Output/SSCI/01_VIF_dataset_scope.csv"), row.names = FALSE)
