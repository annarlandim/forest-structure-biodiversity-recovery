#############################################################
## VVH pipeline -- Step 5: standardized path effects, PER-TAXON
## SIMPLIFIED SEMs
##
## Same method as 12_full_outputs.R (variance-decomposition
## standardization, pd > 0.95 significance, 5-class thickness). See
## that script for full method documentation.
#############################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(tibble)

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc", "trmt")

ckpt_dir <- here("Output/VVH/Step4_results/checkpoints")
out_dir  <- here("Output/VVH/Step5_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

hs_fits_simp  <- map(taxa_names, ~ readRDS(file.path(ckpt_dir, paste0("S2_", .x, ".rds")))) %>% set_names(taxa_names)
sem_fits_simp <- map(taxa_names, ~ readRDS(file.path(ckpt_dir, paste0("S1_", .x, ".rds")))) %>% set_names(taxa_names)

dist_var_poisson <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  log(1 + 1 / mu_by_draw)
}
dist_var_negbinomial <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  shape_col <- paste0("shape_", resp_name)
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found for ", resp_name)
  theta <- draws[[shape_col]]
  log(1 + 1 / mu_by_draw + 1 / theta)
}
dist_var_zi_total <- function(fit, resp_name) {
  yrep <- posterior_predict(fit, resp = resp_name)
  apply(yrep, 1, function(x) stats::var(log(x + 1)))
}
get_family_type <- function(fit, resp_name) fit$formula$forms[[resp_name]]$family$family

# see 12_full_outputs.R for why this mapping is needed (brms strips
# underscores from response names for parameter names, but fit$data keeps
# the original column name)
resp_data_col <- function(resp_name) {
  switch(resp_name, meanvvh = "mean_vvh", deltavvh = "delta_vvh", resp_name)
}

standardize_path <- function(fit, resp_name, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]
  fam <- get_family_type(fit, resp_name)

  if (fam == "gaussian") {
    beta_std <- beta / stats::sd(fit$data[[resp_data_col(resp_name)]])
  } else if (fam %in% c("zero_inflated_poisson", "zero_inflated_negbinomial")) {
    var_total <- dist_var_zi_total(fit, resp_name)
    beta_std  <- beta / sqrt(var_total)
  } else {
    epred    <- posterior_epred(fit, resp = resp_name)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- switch(fam,
                       "poisson"     = dist_var_poisson(fit, resp_name),
                       "negbinomial" = dist_var_negbinomial(fit, resp_name),
                       stop("family not handled: ", fam))
    beta_std <- beta / sqrt(var_eta + var_dist)
  }

  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", resp_name, "_", predictor_name)
  }

  # Compute summary scalars under DISTINCT names before the tibble() call.
  # Bug precedent (found 2026-08-06): naming a tibble column "beta_std" and
  # then referencing "beta_std" again on a LATER line within the SAME
  # tibble() call resolves to the just-created scalar column, not the
  # original draws vector -- silently collapsing beta_std_lo/hi/pd to the
  # median and pinning pd at exactly 0 or 1 (this is exactly what happened
  # in the original version of this function -- 100% of this script's
  # output rows had pd == 1 and a zero-width CI). Never reuse a column's
  # own name as a variable reference inside the same tibble() call.
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = paste0(resp_name, "_", predictor_name),
         beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

# Table-level sanity check (see comment above) -- a zero-width CI is
# essentially impossible for a genuine continuous posterior and is the
# specific fingerprint of the tibble-shadowing bug; a large share of pd
# exactly 0/1 is a softer but related red flag. Treat both as fatal.
check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf(
      "SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI) -- this is not a valid posterior result. Check standardize_path() for tibble self-shadowing or a masked var()/sd().",
      n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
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

extract_all_paths <- function(fit, resp_name) {
  draws      <- as_draws_df(fit)
  b_cols     <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  predictors <- gsub(paste0("^b_", resp_name, "_"), "", b_cols)
  predictors <- setdiff(predictors, "Intercept")
  map_dfr(predictors, ~ standardize_path(fit, resp_name, .x))
}

add_thickness <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9),
    significant = pd > 0.95,
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

build_table <- function(fits, label) {
  map_dfr(names(fits), function(taxon) {
    fit <- fits[[taxon]]
    bind_rows(
      extract_all_paths(fit, "abundance") %>% mutate(taxon = taxon, equation = "abundance"),
      extract_all_paths(fit, "rawrich")   %>% mutate(taxon = taxon, equation = "richness"),
      extract_all_paths(fit, "meanvvh")   %>% mutate(taxon = taxon, equation = "VVH_mean"),
      extract_all_paths(fit, "deltavvh")  %>% mutate(taxon = taxon, equation = "VVH_delta")
    )
  }) %>% add_thickness() %>% mutate(prior = label)
}

cat("Building standardized-effects table (simplified): horseshoe...\n")
simp_std_effects_hs <- build_table(hs_fits_simp, "horseshoe")
cat("Building standardized-effects table (simplified): default...\n")
simp_std_effects_default <- build_table(sem_fits_simp, "default")

simp_std_effects <- bind_rows(simp_std_effects_hs, simp_std_effects_default)
check_pd_sanity(simp_std_effects)
write.csv(simp_std_effects, file.path(out_dir, "simp_std_effects.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "simp_std_effects.csv"), "\n")

extract_bayes_r2 <- function(fit, taxon_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rawrich")
  tibble(taxon = taxon_name, equation = c("abundance", "richness"),
         R2 = c(r2_abund[1, "Estimate"], r2_rich[1, "Estimate"]),
         R2_lower = c(r2_abund[1, "Q2.5"], r2_rich[1, "Q2.5"]),
         R2_upper = c(r2_abund[1, "Q97.5"], r2_rich[1, "Q97.5"]))
}

cat("Computing Bayes R2 (horseshoe)...\n")
simp_r2_hs <- map_dfr(names(hs_fits_simp), ~ extract_bayes_r2(hs_fits_simp[[.x]], .x)) %>% mutate(prior = "horseshoe")
cat("Computing Bayes R2 (default)...\n")
simp_r2_default <- map_dfr(names(sem_fits_simp), ~ extract_bayes_r2(sem_fits_simp[[.x]], .x)) %>% mutate(prior = "default")
simp_r2 <- bind_rows(simp_r2_hs, simp_r2_default)
write.csv(simp_r2, file.path(out_dir, "simp_bayes_r2.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "simp_bayes_r2.csv"), "\n")

compare_shrinkage <- function(taxon_name, default_fit, hs_fit) {
  def <- as.data.frame(fixef(default_fit)); hs <- as.data.frame(fixef(hs_fit))
  common_rows <- intersect(rownames(def), rownames(hs))
  def <- def[common_rows, ]; hs <- hs[common_rows, ]
  excl_zero_default <- (def$Q2.5 > 0 & def$Q97.5 > 0) | (def$Q2.5 < 0 & def$Q97.5 < 0)
  excl_zero_hs      <- (hs$Q2.5  > 0 & hs$Q97.5  > 0) | (hs$Q2.5  < 0 & hs$Q97.5  < 0)
  tibble(taxon = taxon_name, coefficient = common_rows,
         default_estimate = def$Estimate, default_lower = def$Q2.5, default_upper = def$Q97.5,
         default_excl_zero = excl_zero_default,
         hs_estimate = hs$Estimate, hs_lower = hs$Q2.5, hs_upper = hs$Q97.5,
         hs_excl_zero = excl_zero_hs,
         conclusion_changed = excl_zero_default != excl_zero_hs)
}

cat("Computing default-vs-horseshoe shrinkage comparison (simplified)...\n")
simp_shrinkage_comparison <- map_dfr(taxa_names, ~ compare_shrinkage(.x, sem_fits_simp[[.x]], hs_fits_simp[[.x]]))
write.csv(simp_shrinkage_comparison, file.path(out_dir, "simp_shrinkage_comparison.csv"), row.names = FALSE)

cat("\n=== Paths where conclusion changed (simplified) ===\n")
print(as.data.frame(simp_shrinkage_comparison %>% filter(conclusion_changed)))

cat("\nSTEP 5 (per-taxon simplified) COMPLETE.\n")
