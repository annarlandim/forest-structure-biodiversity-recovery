##########################################################
## VVH pipeline -- Step 1: dataset scope decision (VIF) ##
##########################################################

# Predictor set under consideration: mean_vvh, delta_vvh, R_RegTime
# Goal: pick which subset of plots (by Treatment2) to use as the
# primary dataset scope for the VVH-based SEMs, based on collinearity
# among these three predictors in each candidate scope.
#
# This is a fresh scope decision for the VVH pipeline -- it does not
# reuse the "data_rec" scope decision made for the PCA-based pipeline,
# nor the (discarded) SSCI scope decision. SSCI was dropped because its
# laser scans span beyond the plot area, making delta_ssci unreliable;
# VVH does not have that issue.

library(here)
library(dplyr)
library(car)   # vif()

set.seed(1)

# ---- Load data ----------------------------------------------------------

exp_data <- read.csv(here("Data/Processed/exp_data.csv"))
str(exp_data)

# Plots CR15 and PR35 have no row in exp_data at all (no predictor data),
# so they are excluded from every scope below automatically.

# ---- delta_vvh limiting-value fix (PA54, PA58) ---------------------------

# delta_vvh = var_vvh / ((mean_vvh - 0) * (log(8) - mean_vvh)) is undefined
# (0/0) when mean_vvh sits at its own theoretical minimum (0), which happens
# at PA54 and PA58 (confirmed via raw subplot data: both have 5/5 subplots
# recorded, mean_vvh = 0 and var_vvh = 0 -- not missing measurements, a
# genuine boundary case of the delta formula). Treating the limiting value
# as 0 here (var -> 0 alongside mean -> 0).

stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))

exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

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

# ---- Missingness of mean_vvh / delta_vvh, by treatment -------------------

cat("=== Missingness of mean_vvh / delta_vvh by Treatment2 ===\n")
miss_by_treat <- exp_data %>%
  group_by(Treatment2) %>%
  summarise(
    n              = n(),
    na_mean_vvh    = sum(is.na(mean_vvh)),
    na_delta_vvh   = sum(is.na(delta_vvh)),
    .groups = "drop"
  )
print(miss_by_treat, n = 20)

cat("\n=== Plots with missing mean_vvh or delta_vvh ===\n")
miss_plots <- exp_data %>%
  filter(is.na(mean_vvh) | is.na(delta_vvh)) %>%
  select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh) %>%
  arrange(Treatment2, RegTime)
print(as.data.frame(miss_plots))

# ---- N and missingness per scope -----------------------------------------

scope_summary <- lapply(names(datasets), function(nm) {
  d <- datasets[[nm]]
  tibble(
    scope        = nm,
    n_total      = nrow(d),
    na_mean_vvh  = sum(is.na(d$mean_vvh)),
    na_delta_vvh = sum(is.na(d$delta_vvh)),
    n_complete   = sum(complete.cases(d[, c("mean_vvh", "delta_vvh", "R_RegTime")]))
  )
}) %>% bind_rows()
cat("\n=== N and missingness per dataset scope ===\n")
print(scope_summary, n = 10)

# ---- Pairwise correlations per scope --------------------------------------

cat("\n=== Pairwise correlations (mean_vvh, delta_vvh, R_RegTime) per scope ===\n")
cor_results <- lapply(names(datasets), function(nm) {
  d <- datasets[[nm]] %>% filter(complete.cases(across(c(mean_vvh, delta_vvh, R_RegTime))))
  if (nrow(d) < 3) {
    cat("\n---", nm, "( n =", nrow(d), ") --- too few complete rows\n")
    return(NULL)
  }
  cm <- cor(d[, c("mean_vvh", "delta_vvh", "R_RegTime")])
  cat("\n---", nm, "( n =", nrow(d), ") ---\n")
  print(round(cm, 3))
  tibble(
    scope                    = nm,
    n                        = nrow(d),
    cor_mean_delta           = cm["mean_vvh", "delta_vvh"],
    cor_mean_RRegTime        = cm["mean_vvh", "R_RegTime"],
    cor_delta_RRegTime       = cm["delta_vvh", "R_RegTime"]
  )
}) %>% bind_rows()

cat("\n=== Summary: cor(mean_vvh, R_RegTime) per scope ===\n")
print(cor_results %>% select(scope, n, cor_mean_RRegTime) %>% arrange(desc(abs(cor_mean_RRegTime))), n = 10)

# ---- VIFs per scope --------------------------------------------------------

# VIF is purely a function of the predictor design matrix, so the response
# used to fit the lm() is arbitrary (rnorm placeholder) -- results do not
# depend on it.

vif_results <- lapply(names(datasets), function(nm) {
  d <- datasets[[nm]] %>% filter(complete.cases(across(c(mean_vvh, delta_vvh, R_RegTime))))

  if (nrow(d) < 5) {
    return(tibble(scope = nm, n = nrow(d), predictor = NA, vif = NA,
                   note = "too few complete rows"))
  }

  if (sd(d$R_RegTime) == 0) {
    m <- lm(rnorm(nrow(d)) ~ scale(mean_vvh) + scale(delta_vvh), data = d)
    v <- vif(m)
    return(tibble(scope = nm, n = nrow(d), predictor = names(v), vif = as.numeric(v),
                   note = "R_RegTime excluded: zero variance in this scope"))
  }

  m <- lm(rnorm(nrow(d)) ~ scale(mean_vvh) + scale(delta_vvh) + scale(R_RegTime), data = d)
  v <- vif(m)
  tibble(scope = nm, n = nrow(d), predictor = names(v), vif = as.numeric(v), note = NA)
}) %>% bind_rows()

cat("\n=== VIFs (mean_vvh, delta_vvh, R_RegTime) per dataset scope ===\n")
print(vif_results, n = 30)

# write.csv(scope_summary, here("Output/VVH/01_scope_summary.csv"), row.names = FALSE)
# write.csv(cor_results,   here("Output/VVH/01_cor_by_scope.csv"),   row.names = FALSE)
# write.csv(vif_results,   here("Output/VVH/01_VIF_dataset_scope.csv"), row.names = FALSE)
