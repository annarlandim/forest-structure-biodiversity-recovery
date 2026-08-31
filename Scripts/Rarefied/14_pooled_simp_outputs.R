#############################################################
## Rarefied pipeline -- Step 6: standardized path effects, POOLED
## SIMPLIFIED model
##
## Same method and naming-convention verification as 13_pooled_full_
## outputs.R (single-equation pooled fits, no "b_<resp>_" prefix --
## confirmed against variables(fit) on the actual checkpoints). PCA_mean/
## PCA_delta paths reuse the SAME plot-level-only structural fits as the
## full model (10_pooled_structural_paths.R) -- the simplified pooled
## model doesn't touch MeanIndex1/DeltaIndex1 as responses either, and
## the structural paths (R_RegTime->MeanIndex1, R_RegTime->DeltaIndex1)
## don't depend on the abundance/richness predictor set, so there's no
## separate "simplified" version to fit.
#############################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(loo)
library(tibble)

ckpt_dir <- here("Output/Rarefied/Step5_results/checkpoints")
out_dir  <- here("Output/Rarefied/Step6_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fit_simp_abund_default <- readRDS(file.path(ckpt_dir, "S3_abund.rds"))
fit_simp_rich_default  <- readRDS(file.path(ckpt_dir, "S3_rich.rds"))
fit_simp_abund_hs      <- readRDS(file.path(ckpt_dir, "S4_abund.rds"))
fit_simp_rich_hs       <- readRDS(file.path(ckpt_dir, "S4_rich.rds"))

structural_fits <- readRDS(file.path(out_dir, "structural_path_fits_PROVISIONAL.rds"))

dist_var_negbinomial_pooled <- function(fit) {
  epred      <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  shape_col <- "b_shape_Intercept"
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found -- check names(draws)")
  theta <- exp(draws[[shape_col]])
  log(1 + 1 / mu_by_draw + 1 / theta)
}

standardize_path_pooled <- function(fit, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]

  fam      <- fit$family$family
  resp_col <- as.character(fit$formula$formula[[2]])

  if (fam %in% c("gaussian", "skew_normal")) {
    beta_std <- beta / stats::sd(fit$data[[resp_col]])
  } else if (fam == "negbinomial") {
    epred    <- posterior_epred(fit)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- dist_var_negbinomial_pooled(fit)
    beta_std <- beta / sqrt(var_eta + var_dist)
  } else {
    stop("family not handled: ", fam)
  }

  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", predictor_name)
  }

  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = predictor_name, beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf(
      "SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI) -- this is not a valid posterior result.",
      n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
  if (nrow(df) < min_n_for_fraction_check) {
    message(sprintf(
      "pd sanity check: zero-width CI check passed (0 flagged). Skipping the %%-extreme threshold check -- only %d rows (%.1f%% pd-extreme).",
      nrow(df), 100 * frac_extreme))
    return(invisible(df))
  }
  if (frac_extreme > extreme_threshold) {
    stop(sprintf(
      "SANITY CHECK FAILED: %.1f%% of rows have pd exactly 0 or 1 (%d/%d) -- implausibly high, investigate before trusting this table.",
      100 * frac_extreme, sum(df$pd %in% c(0, 1)), nrow(df)))
  }
  message(sprintf("pd sanity check passed: %.1f%% pd-extreme rows, 0 zero-width CIs.", 100 * frac_extreme))
  invisible(df)
}

extract_all_paths_pooled <- function(fit) {
  draws      <- as_draws_df(fit)
  all_b      <- grep("^b_", names(draws), value = TRUE)
  predictors <- setdiff(all_b, "b_Intercept")
  predictors <- predictors[!grepl("^b_(shape|sigma|alpha)_", predictors)]
  predictors <- gsub("^b_", "", predictors)
  if (length(predictors) == 0) {
    stop("No structural fixed-effect predictors found for this pooled fit -- check variables(fit) for a naming-convention mismatch.")
  }
  map_dfr(predictors, ~ standardize_path_pooled(fit, .x))
}

add_thickness <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9),
    significant = pd > 0.95,
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

simp_std_effects <- bind_rows(
  extract_all_paths_pooled(fit_simp_abund_default) %>% mutate(model = "default",   equation = "abundance"),
  extract_all_paths_pooled(fit_simp_rich_default)  %>% mutate(model = "default",   equation = "richness"),
  extract_all_paths_pooled(fit_simp_abund_hs)       %>% mutate(model = "horseshoe", equation = "abundance"),
  extract_all_paths_pooled(fit_simp_rich_hs)        %>% mutate(model = "horseshoe", equation = "richness"),
  standardize_path_pooled(structural_fits$mean_default,  "scalelogR_RegTime") %>% mutate(model = "default",   equation = "PCA_mean"),
  standardize_path_pooled(structural_fits$delta_default, "scaleR_RegTime")    %>% mutate(model = "default",   equation = "PCA_delta"),
  standardize_path_pooled(structural_fits$mean_hs,       "scalelogR_RegTime") %>% mutate(model = "horseshoe", equation = "PCA_mean"),
  standardize_path_pooled(structural_fits$delta_hs,      "scaleR_RegTime")    %>% mutate(model = "horseshoe", equation = "PCA_delta")
) %>% add_thickness() %>%
  mutate(source = if_else(equation %in% c("PCA_mean", "PCA_delta"),
                           "PROVISIONAL: plot-level-only fit (n=45), not the pooled multivariate fit -- pseudo-replication workaround, open question (same status as VVH's identical workaround)",
                           "pooled multivariate fit"))

check_pd_sanity(simp_std_effects)
write.csv(simp_std_effects, file.path(out_dir, "pooled_simp_std_effects.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "pooled_simp_std_effects.csv"), "\n")
print(as.data.frame(simp_std_effects))

# =============================================================
# Bayes R2
# =============================================================

extract_bayes_r2_pooled <- function(fit_abund, fit_rich, model_name) {
  r2_abund <- bayes_R2(fit_abund)
  r2_rich  <- bayes_R2(fit_rich)
  tibble(model = model_name, equation = c("abundance", "richness"),
         R2 = c(r2_abund[1,"Estimate"], r2_rich[1,"Estimate"]),
         R2_lower = c(r2_abund[1,"Q2.5"], r2_rich[1,"Q2.5"]),
         R2_upper = c(r2_abund[1,"Q97.5"], r2_rich[1,"Q97.5"]))
}

simp_r2 <- bind_rows(
  extract_bayes_r2_pooled(fit_simp_abund_default, fit_simp_rich_default, "default"),
  extract_bayes_r2_pooled(fit_simp_abund_hs,      fit_simp_rich_hs,      "horseshoe")
)
write.csv(simp_r2, file.path(out_dir, "pooled_simp_bayes_r2.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "pooled_simp_bayes_r2.csv"), "\n")
print(as.data.frame(simp_r2))

# =============================================================
# Default vs horseshoe shrinkage comparison
# =============================================================

compare_fixef <- function(def, hs, eqn) {
  common <- intersect(rownames(def), rownames(hs))
  def <- def[common, ]; hs <- hs[common, ]
  tibble(equation = eqn, coefficient = common,
         default_estimate = def$Estimate, default_lower = def$Q2.5, default_upper = def$Q97.5,
         default_excl_zero = (def$Q2.5 > 0 & def$Q97.5 > 0) | (def$Q2.5 < 0 & def$Q97.5 < 0),
         hs_estimate = hs$Estimate, hs_lower = hs$Q2.5, hs_upper = hs$Q97.5,
         hs_excl_zero = (hs$Q2.5 > 0 & hs$Q97.5 > 0) | (hs$Q2.5 < 0 & hs$Q97.5 < 0)) %>%
    mutate(conclusion_changed = default_excl_zero != hs_excl_zero)
}

simp_shrinkage <- bind_rows(
  compare_fixef(as.data.frame(fixef(fit_simp_abund_default)), as.data.frame(fixef(fit_simp_abund_hs)), "abundance"),
  compare_fixef(as.data.frame(fixef(fit_simp_rich_default)),  as.data.frame(fixef(fit_simp_rich_hs)),  "richness")
)
write.csv(simp_shrinkage, file.path(out_dir, "pooled_simp_shrinkage_comparison.csv"), row.names = FALSE)
cat("\n=== Pooled simplified: paths where conclusion changed ===\n")
print(as.data.frame(simp_shrinkage %>% filter(conclusion_changed)))
print(as.data.frame(simp_shrinkage))

# =============================================================
# Full vs simplified LOO comparison (pooled level, horseshoe)
# =============================================================

full_ckpt_dir <- here("Output/Rarefied/Step3_results/checkpoints")
fit_full_abund_hs <- readRDS(file.path(full_ckpt_dir, "S4_abund.rds"))
fit_full_rich_hs  <- readRDS(file.path(full_ckpt_dir, "S4_rich.rds"))

cat("\nComputing full-vs-simplified LOO comparison (pooled, horseshoe)...\n")
loo_full_abund <- loo(fit_full_abund_hs, moment_match = TRUE)
loo_simp_abund <- loo(fit_simp_abund_hs, moment_match = TRUE)
loo_full_rich  <- loo(fit_full_rich_hs,  moment_match = TRUE)
loo_simp_rich  <- loo(fit_simp_rich_hs,  moment_match = TRUE)

cat("\n=== Abundance: full vs simplified ===\n")
print(loo_compare(loo_full_abund, loo_simp_abund))
cat("\n=== Richness: full vs simplified ===\n")
print(loo_compare(loo_full_rich, loo_simp_rich))

pooled_full_vs_simp <- bind_rows(
  tibble(equation = "abundance",
         best = rownames(loo_compare(loo_full_abund, loo_simp_abund))[1],
         elpd_diff = loo_compare(loo_full_abund, loo_simp_abund)[2, "elpd_diff"],
         se_diff   = loo_compare(loo_full_abund, loo_simp_abund)[2, "se_diff"]),
  tibble(equation = "richness",
         best = rownames(loo_compare(loo_full_rich, loo_simp_rich))[1],
         elpd_diff = loo_compare(loo_full_rich, loo_simp_rich)[2, "elpd_diff"],
         se_diff   = loo_compare(loo_full_rich, loo_simp_rich)[2, "se_diff"])
)
write.csv(pooled_full_vs_simp, file.path(out_dir, "pooled_full_vs_simp_loo.csv"), row.names = FALSE)

cat("\nSTEP 6 (pooled simplified) COMPLETE.\n")
