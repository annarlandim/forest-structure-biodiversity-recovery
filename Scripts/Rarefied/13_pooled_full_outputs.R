#############################################################
## Rarefied pipeline -- Step 6: standardized path effects, POOLED FULL
## model
##
## abundance/richness paths come from the pooled model (Step3_results/
## checkpoints/S3_*.rds [default], S4_*.rds [horseshoe]). MeanIndex1/
## DeltaIndex1 paths come from the PROVISIONAL plot-level-only fits
## (10_pooled_structural_paths.R) -- the pooled model never jointly
## models MeanIndex1/DeltaIndex1 (avoids pseudo-replication by
## construction, same as VVH), so there is no pooled estimate of the
## R_RegTime->MeanIndex1 / R_RegTime->DeltaIndex1 paths to extract.
## Flagged PROVISIONAL, same open-question status as VVH's identical
## workaround -- not a settled methodological decision.
##
## IMPORTANT parameter-naming note (verified directly against the fitted
## checkpoints, not assumed): the pooled abundance/richness models here
## are SINGLE-EQUATION fits (shape/sigma/alpha are dpar sub-formulas of
## the same response, not separate multivariate responses), so brms does
## NOT prefix fixed-effect parameter names with the response name --
## params come out as "b_MeanIndex1_s", "b_shape_Intercept", etc., not
## "b_abundance_MeanIndex1_s". Confirmed via variables(fit) on the actual
## checkpoints before writing this script. (VVH's analogous 14_pooled_
## full_outputs.R assumes the "b_<resp>_<pred>" multivariate-style prefix
## for its pooled models -- checked against its own checkpoints and found
## to be WRONG, silently producing 0 abundance/richness rows in
## pooled_full_std_effects.csv; flagged separately, not fixed here, per
## "flag, don't fix unilaterally" convention -- this script uses the
## verified-correct unprefixed naming from the start.)
#############################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(tibble)

ckpt_dir <- here("Output/Rarefied/Step3_results/checkpoints")
out_dir  <- here("Output/Rarefied/Step6_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fit_pooled_abund_default <- readRDS(file.path(ckpt_dir, "S3_abund.rds"))
fit_pooled_rich_default  <- readRDS(file.path(ckpt_dir, "S3_rich.rds"))
fit_pooled_abund_hs      <- readRDS(file.path(ckpt_dir, "S4_abund.rds"))
fit_pooled_rich_hs       <- readRDS(file.path(ckpt_dir, "S4_rich.rds"))

structural_fits <- readRDS(file.path(out_dir, "structural_path_fits_PROVISIONAL.rds"))

# =============================================================
# Distribution-specific variance, single-equation pooled-model version.
# shape ~ (1|group): use the population-level b_shape_Intercept (average
# log(shape) across taxa) for standardizing the fixed effect.
# =============================================================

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

# Exclude the main Intercept and any dpar (shape/sigma/alpha) intercepts --
# those aren't structural predictors of the mean model.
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

# =============================================================
# Standardized effects: abundance/richness from pooled model,
# PCA_mean/PCA_delta from the PROVISIONAL plot-level fits
# =============================================================

pooled_std_effects <- bind_rows(
  extract_all_paths_pooled(fit_pooled_abund_default) %>% mutate(model = "default",   equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_rich_default)  %>% mutate(model = "default",   equation = "richness"),
  extract_all_paths_pooled(fit_pooled_abund_hs)       %>% mutate(model = "horseshoe", equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_rich_hs)        %>% mutate(model = "horseshoe", equation = "richness"),
  standardize_path_pooled(structural_fits$mean_default,  "scalelogR_RegTime") %>% mutate(model = "default",   equation = "PCA_mean"),
  standardize_path_pooled(structural_fits$delta_default, "scaleR_RegTime")    %>% mutate(model = "default",   equation = "PCA_delta"),
  standardize_path_pooled(structural_fits$mean_hs,       "scalelogR_RegTime") %>% mutate(model = "horseshoe", equation = "PCA_mean"),
  standardize_path_pooled(structural_fits$delta_hs,      "scaleR_RegTime")    %>% mutate(model = "horseshoe", equation = "PCA_delta")
) %>% add_thickness() %>%
  mutate(source = if_else(equation %in% c("PCA_mean", "PCA_delta"),
                           "PROVISIONAL: plot-level-only fit (n=45), not the pooled multivariate fit -- pseudo-replication workaround, open question (same status as VVH's identical workaround)",
                           "pooled multivariate fit"))

check_pd_sanity(pooled_std_effects)
write.csv(pooled_std_effects, file.path(out_dir, "pooled_full_std_effects.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "pooled_full_std_effects.csv"), "\n")
print(as.data.frame(pooled_std_effects))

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

pooled_r2 <- bind_rows(
  extract_bayes_r2_pooled(fit_pooled_abund_default, fit_pooled_rich_default, "default"),
  extract_bayes_r2_pooled(fit_pooled_abund_hs,      fit_pooled_rich_hs,      "horseshoe")
)

structural_r2 <- tibble(
  model = c("default", "default", "horseshoe", "horseshoe"),
  equation = c("PCA_mean", "PCA_delta", "PCA_mean", "PCA_delta"),
  R2 = c(bayes_R2(structural_fits$mean_default)[1,"Estimate"],
         bayes_R2(structural_fits$delta_default)[1,"Estimate"],
         bayes_R2(structural_fits$mean_hs)[1,"Estimate"],
         bayes_R2(structural_fits$delta_hs)[1,"Estimate"]),
  R2_lower = c(bayes_R2(structural_fits$mean_default)[1,"Q2.5"],
               bayes_R2(structural_fits$delta_default)[1,"Q2.5"],
               bayes_R2(structural_fits$mean_hs)[1,"Q2.5"],
               bayes_R2(structural_fits$delta_hs)[1,"Q2.5"]),
  R2_upper = c(bayes_R2(structural_fits$mean_default)[1,"Q97.5"],
               bayes_R2(structural_fits$delta_default)[1,"Q97.5"],
               bayes_R2(structural_fits$mean_hs)[1,"Q97.5"],
               bayes_R2(structural_fits$delta_hs)[1,"Q97.5"])
)

pooled_r2_all <- bind_rows(pooled_r2, structural_r2)
write.csv(pooled_r2_all, file.path(out_dir, "pooled_full_bayes_r2.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "pooled_full_bayes_r2.csv"), "\n")
print(as.data.frame(pooled_r2_all))

# =============================================================
# Default vs horseshoe shrinkage comparison
# =============================================================

def   <- as.data.frame(fixef(fit_pooled_abund_default))
def_r <- as.data.frame(fixef(fit_pooled_rich_default))
hs    <- as.data.frame(fixef(fit_pooled_abund_hs))
hs_r  <- as.data.frame(fixef(fit_pooled_rich_hs))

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

pooled_shrinkage <- bind_rows(
  compare_fixef(def, hs, "abundance"),
  compare_fixef(def_r, hs_r, "richness")
)
write.csv(pooled_shrinkage, file.path(out_dir, "pooled_full_shrinkage_comparison.csv"), row.names = FALSE)
cat("\n=== Pooled full: paths where conclusion changed ===\n")
print(as.data.frame(pooled_shrinkage %>% filter(conclusion_changed)))
print(as.data.frame(pooled_shrinkage))

cat("\nSTEP 6 (pooled full) COMPLETE.\n")
