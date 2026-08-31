#############################################################
## VVH pipeline -- Step 5: standardized path effects, POOLED FULL model
##
## Mirrors 11B_pooled_full_outputs_rec.R. abundance/richness paths come
## from the pooled model (Step3_results/checkpoints/S3_*.rds, S4_*.rds).
## VVH_mean/VVH_delta paths come from the PROVISIONAL plot-level-only
## fits (11_pooled_structural_paths.R) -- see that script's header for
## why: the pooled model never jointly models mean_vvh/delta_vvh
## (avoids pseudo-replication by construction), so there is no pooled
## estimate of R_RegTime->mean_vvh / R_RegTime->delta_vvh to extract.
## This mirrors the PCA-based pipeline's workaround for the identical
## underlying problem, which was NOT attributed to sign-off in those
## scripts -- flagging identically here: PROVISIONAL, same open-question
## status as the pseudo-replication issue on the list for Carsten.
#############################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(tibble)

ckpt_dir <- here("Output/VVH/Step3_results/checkpoints")
out_dir  <- here("Output/VVH/Step5_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fit_pooled_abund_default <- readRDS(file.path(ckpt_dir, "S3_abund.rds"))
fit_pooled_rich_default  <- readRDS(file.path(ckpt_dir, "S3_rich.rds"))
fit_pooled_abund_hs      <- readRDS(file.path(ckpt_dir, "S4_abund.rds"))
fit_pooled_rich_hs       <- readRDS(file.path(ckpt_dir, "S4_rich.rds"))

structural_fits <- readRDS(file.path(out_dir, "structural_path_fits_PROVISIONAL.rds"))

# =============================================================
# Distribution-specific variance, pooled-model versions
#
# BUG FIX (2026-08-26): these pooled abundance/richness models are
# SINGLE-EQUATION fits (shape ~ (1|group) is a dpar sub-formula of the
# SAME response, not a second multivariate response) -- confirmed
# directly via variables(fit) on the actual checkpoints, which come out
# as "b_MeanIndex1_s"/"b_shape_Intercept" etc, NOT "b_abundance_
# MeanIndex1_s"/"b_shape_abundance_Intercept". The previous version of
# this script assumed multivariate-style "b_<resp>_<pred>" naming
# (copied from the per-taxon SEM scripts, which genuinely are
# multivariate), which never matched any real column here -- extract_
# all_paths_pooled() silently returned 0 rows for every predictor, so
# pooled_full_std_effects.csv contained ONLY the VVH_mean/VVH_delta
# structural rows, with abundance and richness paths missing entirely,
# with no error at any point. Found while building the Rarefied
# pipeline's analogous output scripts and checking real parameter names
# before trusting the extraction logic; confirmed empirically against
# this file's own output on disk. Fixed here to use the verified-correct
# unprefixed naming ("b_<pred>", "b_shape_Intercept").
#
# shape ~ (1|group): use the population-level b_shape_Intercept (average
# log(shape) across groups) for standardizing the FIXED effect, same
# logic as 11B.
# =============================================================

dist_var_poisson_pooled <- function(fit) {
  epred      <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  log(1 + 1 / mu_by_draw)
}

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

  if (fam == "gaussian") {
    beta_std <- beta / stats::sd(fit$data[[resp_col]])
  } else {
    epred    <- posterior_epred(fit)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- switch(fam,
                       "poisson"     = dist_var_poisson_pooled(fit),
                       "negbinomial" = dist_var_negbinomial_pooled(fit),
                       stop("family not handled: ", fam))
    beta_std <- beta / sqrt(var_eta + var_dist)
  }

  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", predictor_name)
  }

  # Compute summary scalars under DISTINCT names before the tibble() call.
  # Bug precedent (found 2026-08-06): naming a tibble column "beta_std" and
  # then referencing "beta_std" again on a LATER line within the SAME
  # tibble() call resolves to the just-created scalar column, not the
  # original draws vector -- silently collapsing beta_std_lo/hi/pd to the
  # median and pinning pd at exactly 0 or 1. Never reuse a column's own
  # name as a variable reference inside the same tibble() call.
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = predictor_name,
         beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

# NOTE: single-equation gaussian model, not multivariate -- resp/predictor
# names come straight off the plain model, no "b_<resp>_" prefix needed.
standardize_path_single <- function(fit, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", predictor_name)
  beta <- draws[[beta_col]]
  beta_std <- beta / stats::sd(fit$data[[as.character(fit$formula$formula[[2]])]])

  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", predictor_name)
  }

  # See standardize_path_pooled() above for why these must be named
  # distinctly from the tibble columns they populate.
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = predictor_name, beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

# Table-level sanity check (added 2026-08-06 after the tibble-shadowing bug
# above was found producing pd == 1 for every single row in this pipeline's
# simplified/pooled outputs). A zero-width CI is essentially impossible for
# a genuine continuous posterior and is the specific fingerprint of that
# bug; a large share of pd exactly 0/1 is a softer but related red flag.
# Treat both as fatal rather than silently trusting the table.
check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  # Zero-width CI is the deterministic fingerprint of the tibble-shadowing
  # bug and is checked unconditionally, regardless of table size.
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf(
      "SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI) -- this is not a valid posterior result. Check standardize_path() for tibble self-shadowing or a masked var()/sd().",
      n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
  # The %-extreme threshold is a statistical heuristic that isn't
  # meaningful on very small tables (e.g. this script's 4-row structural-
  # path table, where 2 genuinely strong single-predictor effects
  # trivially exceed 30%) -- skip it below min_n_for_fraction_check and
  # rely on the zero-width check alone.
  if (nrow(df) < min_n_for_fraction_check) {
    message(sprintf(
      "pd sanity check: zero-width CI check passed (0 flagged). Skipping the %%-extreme threshold check -- only %d rows, too few for that check to be meaningful (%.1f%% pd-extreme).",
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

# Exclude the main Intercept and any dpar (shape) intercept -- those
# aren't structural predictors of the mean model.
extract_all_paths_pooled <- function(fit) {
  draws      <- as_draws_df(fit)
  all_b      <- grep("^b_", names(draws), value = TRUE)
  predictors <- setdiff(all_b, "b_Intercept")
  predictors <- predictors[!grepl("^b_shape_", predictors)]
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
# VVH_mean/VVH_delta from the PROVISIONAL plot-level fits
# =============================================================

pooled_std_effects <- bind_rows(
  extract_all_paths_pooled(fit_pooled_abund_default) %>% mutate(model = "default", equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_rich_default)  %>% mutate(model = "default", equation = "richness"),
  extract_all_paths_pooled(fit_pooled_abund_hs)      %>% mutate(model = "horseshoe", equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_rich_hs)       %>% mutate(model = "horseshoe", equation = "richness"),
  standardize_path_single(structural_fits$mean_default,  "scalelogR_RegTime") %>% mutate(model = "default",   equation = "VVH_mean"),
  standardize_path_single(structural_fits$delta_default, "scaleR_RegTime")    %>% mutate(model = "default",   equation = "VVH_delta"),
  standardize_path_single(structural_fits$mean_hs,       "scalelogR_RegTime") %>% mutate(model = "horseshoe", equation = "VVH_mean"),
  standardize_path_single(structural_fits$delta_hs,      "scaleR_RegTime")    %>% mutate(model = "horseshoe", equation = "VVH_delta")
) %>% add_thickness() %>%
  mutate(source = if_else(equation %in% c("VVH_mean", "VVH_delta"),
                           "PROVISIONAL: plot-level-only fit (n=45), not the pooled multivariate fit -- pseudo-replication workaround, open question for Carsten",
                           "pooled multivariate fit"))

check_pd_sanity(pooled_std_effects)
write.csv(pooled_std_effects, file.path(out_dir, "pooled_full_std_effects.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "pooled_full_std_effects.csv"), "\n")
print(as.data.frame(pooled_std_effects))

# =============================================================
# Bayes R2
# =============================================================

extract_bayes_r2_pooled <- function(fit_abund, fit_rich, model_name) {
  # Same single-equation fix as standardize_path_pooled() above -- these
  # fits are not multivariate, so no resp= argument.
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
  equation = c("VVH_mean", "VVH_delta", "VVH_mean", "VVH_delta"),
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

def <- as.data.frame(fixef(fit_pooled_abund_default))
def_r <- as.data.frame(fixef(fit_pooled_rich_default))
hs  <- as.data.frame(fixef(fit_pooled_abund_hs))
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

cat("\nSTEP 5 (pooled full) COMPLETE.\n")
