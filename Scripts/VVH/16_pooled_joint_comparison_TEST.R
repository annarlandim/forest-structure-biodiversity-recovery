#############################################################
## VVH pipeline -- ONE-OFF DIAGNOSTIC, not part of the regular pipeline
## (not numbered into the 01-15 sequence's execution order; TEST suffix
## deliberate).
##
## Purpose: the pooled-model deviation audit (STATUS_TABLE.md) found that
## VVH's pooled abundance/richness models (05/06_pooled_SEMs_*.R) never
## fit mean_vvh/delta_vvh jointly, unlike the main PCA-based pipeline's
## actual pooled script (11B_pooled_full_outputs_rec.R), which fits ONE
## JOINT 4-equation model (MeanIndex1 + DeltaIndex1 + abundance +
## richness, set_rescor(FALSE)) architecturally, then reports MeanIndex1/
## DeltaIndex1 coefficients from a separate plot-level fit because of a
## measured pseudo-replication SE-deflation problem. VVH's shortcut
## skips the joint-model step entirely.
##
## User declined a full rebuild (compute cost, supplementary material,
## no evidence yet that it matters) and asked instead for a narrow
## empirical check: fit the TRUE joint 4-equation version for just the
## full/default-prior case, and compare its abundance/richness
## standardized paths against the current two-separate-models shortcut
## (Output/VVH/Step3_results/checkpoints/S3_abund.rds, S3_rich.rds) for
## that same case. If close, the shortcut is empirically validated for
## THIS case and nothing else changes. If they diverge meaningfully,
## STOP here and report back before doing anything further -- no
## automatic rebuild of the horseshoe/simplified variants.
##
## Only abundance/richness paths are compared. mean_vvh/delta_vvh paths
## from this joint fit are NOT used for anything (same reason the main
## pipeline itself doesn't use its own joint-model mean/delta estimates
## -- they're pseudo-replicated by construction, stacked over 14 taxa).
#############################################################

library(here)
library(dplyr)
library(brms)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical construction to 05_pooled_SEMs_default.R) -----------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))
exp_data <- exp_data %>% left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data, names(resp_data))

cat("=== Taxa included ===\n", paste(names(data_rec), collapse=", "), "\n")
cat("N taxa:", length(data_rec), "(expect 14)\n")

data_rec_long <- bind_rows(data_rec)

data_pooled <- data_rec_long %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s   = as.numeric(scale(R_RegTime)),
    mean_vvh_s  = as.numeric(scale(mean_vvh)),
    delta_vvh_s = as.numeric(scale(delta_vvh))
  )

cat("N rows pooled (14 taxa):", nrow(data_pooled), "\n")

# ---- Checkpointing --------------------------------------------------------

out_dir  <- here("Output/VVH/Step3_results")
ckpt_dir <- here("Output/VVH/Step3_results/checkpoints")
checkpoint <- function(path, expr) {
  if (file.exists(path)) {
    message("Checkpoint found, loading: ", path)
    return(readRDS(path))
  }
  result <- expr
  saveRDS(result, path)
  result
}

#############################################################
## TRUE JOINT 4-EQUATION MODEL, default priors
## mean_vvh + delta_vvh + abundance + richness, set_rescor(FALSE) --
## matches the main pipeline's actual architecture (11B), fit on the
## SAME stacked 14-taxon data_pooled used by the current shortcut.
#############################################################

bf_pooled_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_pooled_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

bf_pooled_abund <- bf(
  abundance ~ RegTime_s + mean_vvh_s + delta_vvh_s +
    (1 + RegTime_s + mean_vvh_s + delta_vvh_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_pooled_rich <- bf(
  raw_rich ~ RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s +
    (1 + RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

fit_joint <- checkpoint(file.path(ckpt_dir, "S3_JOINT_TEST.rds"), {
  gc()
  brm(
    bf_pooled_mean + bf_pooled_delta + bf_pooled_abund + bf_pooled_rich + set_rescor(FALSE),
    data = data_pooled,
    prior = c(
      prior(exponential(2), class = "sd", dpar = "shape", resp = "abundance"),
      prior(exponential(2), class = "sd", dpar = "shape", resp = "rawrich")
    ),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Joint 4-equation model convergence ===\n")
cat("Rhat max:", max(rhat(fit_joint), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_joint)$Value[nuts_params(fit_joint)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_joint), na.rm = TRUE), "\n")

# =============================================================
# Standardize abundance/richness paths from BOTH the joint fit and the
# current shortcut (separate single-equation) fits, same variance-
# decomposition method as 14_pooled_full_outputs.R.
# =============================================================

dist_var_negbinomial_multivariate <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  shape_col <- paste0("b_shape_", resp_name, "_Intercept")
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found")
  theta <- exp(draws[[shape_col]])
  log(1 + 1 / mu_by_draw + 1 / theta)
}

standardize_path_multivariate <- function(fit, resp_name, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta     <- draws[[beta_col]]
  epred    <- posterior_epred(fit, resp = resp_name)
  var_eta  <- apply(log(epred), 1, stats::var)
  var_dist <- dist_var_negbinomial_multivariate(fit, resp_name)
  beta_std <- beta / sqrt(var_eta + var_dist)
  tibble(param = paste0(resp_name, "_", predictor_name), source = "joint_4eq",
         beta_std_median = stats::median(beta_std),
         beta_std_lo = stats::quantile(beta_std, 0.025),
         beta_std_hi = stats::quantile(beta_std, 0.975),
         pd = max(mean(beta_std > 0), mean(beta_std < 0)))
}

dist_var_negbinomial_single <- function(fit) {
  epred      <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  theta <- exp(draws[["b_shape_Intercept"]])
  log(1 + 1 / mu_by_draw + 1 / theta)
}

standardize_path_single_eq <- function(fit, predictor_name, label) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta     <- draws[[beta_col]]
  epred    <- posterior_epred(fit)
  var_eta  <- apply(log(epred), 1, stats::var)
  var_dist <- dist_var_negbinomial_single(fit)
  beta_std <- beta / sqrt(var_eta + var_dist)
  tibble(param = predictor_name, source = label,
         beta_std_median = stats::median(beta_std),
         beta_std_lo = stats::quantile(beta_std, 0.025),
         beta_std_hi = stats::quantile(beta_std, 0.975),
         pd = max(mean(beta_std > 0), mean(beta_std < 0)))
}

fit_shortcut_abund <- readRDS(file.path(ckpt_dir, "S3_abund.rds"))
fit_shortcut_rich  <- readRDS(file.path(ckpt_dir, "S3_rich.rds"))

abund_predictors <- c("RegTime_s", "mean_vvh_s", "delta_vvh_s")
rich_predictors  <- c("RegTime_s", "mean_vvh_s", "delta_vvh_s", "log_abund_s")

comparison <- bind_rows(
  bind_rows(lapply(abund_predictors, function(p) standardize_path_multivariate(fit_joint, "abundance", p))) %>% mutate(equation = "abundance"),
  bind_rows(lapply(rich_predictors,  function(p) standardize_path_multivariate(fit_joint, "rawrich",   p))) %>% mutate(equation = "richness"),
  bind_rows(lapply(abund_predictors, function(p) standardize_path_single_eq(fit_shortcut_abund, p, "shortcut_separate"))) %>% mutate(equation = "abundance"),
  bind_rows(lapply(rich_predictors,  function(p) standardize_path_single_eq(fit_shortcut_rich,  p, "shortcut_separate"))) %>% mutate(equation = "richness")
)

comparison_wide <- comparison %>%
  mutate(param_clean = gsub("^(abundance_|rawrich_)", "", param)) %>%
  select(equation, param_clean, source, beta_std_median, pd) %>%
  tidyr::pivot_wider(names_from = source, values_from = c(beta_std_median, pd)) %>%
  mutate(abs_diff = abs(beta_std_median_joint_4eq - beta_std_median_shortcut_separate),
         pd_diff  = abs(pd_joint_4eq - pd_shortcut_separate))

cat("\n=== Joint 4-equation vs. current shortcut: abundance/richness standardized paths ===\n")
print(as.data.frame(comparison_wide))

write.csv(comparison, file.path(out_dir, "joint_vs_shortcut_comparison_long.csv"), row.names = FALSE)
write.csv(comparison_wide, file.path(out_dir, "joint_vs_shortcut_comparison.csv"), row.names = FALSE)

max_abs_diff <- max(comparison_wide$abs_diff, na.rm = TRUE)
max_pd_diff  <- max(comparison_wide$pd_diff, na.rm = TRUE)
cat("\nMax |beta_std difference| across all abundance/richness paths:", round(max_abs_diff, 4), "\n")
cat("Max |pd difference|:", round(max_pd_diff, 4), "\n")

cat("\nDONE -- STOP HERE. Do not proceed to any further rebuild without\n")
cat("reporting these numbers back and getting explicit direction.\n")
