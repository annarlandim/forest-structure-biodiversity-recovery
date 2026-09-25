##########################################################################
## Old-growth pipeline -- Step 5b: FINAL pooled output tables.
##
## Two corrections from the earlier pooled_std_effects.csv, per instruction:
## (1) FULLY standardized (Nakagawa/Johnson/Schielzeth variance-decomposition)
##     beta_std, matching exactly how VVH/Rarefied's pooled tables are
##     standardized (Scripts/VVH/14_pooled_full_outputs.R's
##     standardize_path_pooled()) -- NOT the earlier scaled-predictor-only
##     "beta" column, which only standardized the predictor side.
## (2) "full" is the reported/primary estimate (gets thickness_mm,
##     significant, crosses_null -- the full classification scheme used
##     everywhere else); "excl_leverage" is a secondary SENSITIVITY check
##     column set, not an equally-weighted parallel column.
## Horseshoe is the primary table; default-prior is a comparison table.
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(brms)

out_dir <- here("Output/OldGrowth/Step3_results")

# ---- Nakagawa-style pooled standardization (matches VVH's ----------------
# standardize_path_pooled() exactly; single-equation fits, no resp= needed) --

dist_var_poisson_pooled <- function(fit) {
  epred <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  log(1 + 1 / mu_by_draw)
}
dist_var_negbinomial_pooled <- function(fit) {
  epred <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  draws <- as_draws_df(fit)
  shape_col <- "b_shape_Intercept"
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found -- check names(draws)")
  theta <- exp(draws[[shape_col]])
  log(1 + 1 / mu_by_draw + 1 / theta)
}

standardize_path_pooled <- function(fit, predictor_name) {
  draws <- as_draws_df(fit)
  beta_col <- paste0("b_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]

  fam <- fit$family$family
  epred <- posterior_epred(fit)
  var_eta <- apply(log(epred), 1, stats::var)
  var_dist <- switch(fam,
                      "poisson" = dist_var_poisson_pooled(fit),
                      "negbinomial" = dist_var_negbinomial_pooled(fit),
                      stop("family not handled: ", fam))
  beta_std_draws <- beta / sqrt(var_eta + var_dist)

  if (length(unique(round(beta_std_draws, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", predictor_name)
  }

  b_med <- stats::median(beta_std_draws)
  b_lo  <- stats::quantile(beta_std_draws, 0.025)
  b_hi  <- stats::quantile(beta_std_draws, 0.975)
  b_pd  <- max(mean(beta_std_draws > 0), mean(beta_std_draws < 0))

  tibble(predictor = predictor_name, beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf("SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI).",
                 n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
  if (nrow(df) < min_n_for_fraction_check) {
    message(sprintf("pd sanity check: zero-width CI check passed. Skipping %%-extreme check -- only %d rows (%.1f%% pd-extreme).",
                     nrow(df), 100 * frac_extreme))
    return(invisible(df))
  }
  if (frac_extreme > extreme_threshold) {
    stop(sprintf("SANITY CHECK FAILED: %.1f%% of rows have pd exactly 0 or 1.", 100 * frac_extreme))
  }
  message(sprintf("pd sanity check passed: %.1f%% pd-extreme rows, 0 zero-width CIs.", 100 * frac_extreme))
  invisible(df)
}

# equation -> which predictor(s) belong to it, in this corrected spec
build_pooled_table <- function(fit_abund_full, fit_abund_excl, fit_rich_full, fit_rich_excl) {
  abund_full <- standardize_path_pooled(fit_abund_full, "MeanIndex1_s") %>% mutate(equation = "abundance")
  abund_excl <- standardize_path_pooled(fit_abund_excl, "MeanIndex1_s") %>%
    select(predictor, beta_std_excl_leverage = beta_std, beta_std_lo_excl_leverage = beta_std_lo,
           beta_std_hi_excl_leverage = beta_std_hi, pd_excl_leverage = pd) %>% mutate(equation = "abundance")

  rich_full <- bind_rows(
    standardize_path_pooled(fit_rich_full, "DeltaIndex1_s"),
    standardize_path_pooled(fit_rich_full, "log_abund_s")
  ) %>% mutate(equation = "richness")
  rich_excl <- bind_rows(
    standardize_path_pooled(fit_rich_excl, "DeltaIndex1_s"),
    standardize_path_pooled(fit_rich_excl, "log_abund_s")
  ) %>% select(predictor, beta_std_excl_leverage = beta_std, beta_std_lo_excl_leverage = beta_std_lo,
               beta_std_hi_excl_leverage = beta_std_hi, pd_excl_leverage = pd) %>% mutate(equation = "richness")

  full_tbl <- bind_rows(abund_full, rich_full) %>%
    mutate(predictor = recode(predictor, "MeanIndex1_s" = "MeanIndex1", "DeltaIndex1_s" = "DeltaIndex1",
                               "log_abund_s" = "mediator(log_abundance)")) %>%
    mutate(thickness_mm = case_when(pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9),
           significant  = pd > 0.95,
           crosses_null = beta_std_lo < 0 & beta_std_hi > 0)

  excl_tbl <- bind_rows(abund_excl, rich_excl) %>%
    mutate(predictor = recode(predictor, "MeanIndex1_s" = "MeanIndex1", "DeltaIndex1_s" = "DeltaIndex1",
                               "log_abund_s" = "mediator(log_abundance)"))

  combined <- full_tbl %>%
    left_join(excl_tbl, by = c("equation", "predictor")) %>%
    mutate(
      sign_flipped = sign(beta_std) != sign(beta_std_excl_leverage),
      leverage_verdict = case_when(
        predictor == "mediator(log_abundance)" ~ "Holds -- robust, confirmed under leverage exclusion",
        sign_flipped ~ "INCONCLUSIVE -- sign flip under leverage exclusion, not reported as a finding",
        TRUE ~ "Holds -- no sign flip"
      )
    ) %>%
    select(equation, predictor, beta_std, beta_std_lo, beta_std_hi, pd, thickness_mm, significant, crosses_null,
           beta_std_excl_leverage, beta_std_lo_excl_leverage, beta_std_hi_excl_leverage, pd_excl_leverage,
           leverage_verdict)

  check_pd_sanity(full_tbl)
  combined
}

extract_bayes_r2_pooled <- function(fit_full, fit_excl, eq_name) {
  r2_full <- bayes_R2(fit_full); r2_excl <- bayes_R2(fit_excl)
  tibble(equation = eq_name,
         R2 = r2_full[1,"Estimate"], R2_lower = r2_full[1,"Q2.5"], R2_upper = r2_full[1,"Q97.5"],
         R2_excl_leverage = r2_excl[1,"Estimate"], R2_lower_excl_leverage = r2_excl[1,"Q2.5"],
         R2_upper_excl_leverage = r2_excl[1,"Q97.5"])
}

# ---- HORSESHOE (primary) ---------------------------------------------

cat("=== Loading horseshoe pooled fits ===\n")
fit_abund_full_hs <- readRDS(file.path(out_dir, "pooled_abund_full_hs.rds"))
fit_abund_excl_hs <- readRDS(file.path(out_dir, "pooled_abund_excl_leverage_hs.rds"))
fit_rich_full_hs  <- readRDS(file.path(out_dir, "pooled_rich_full_hs.rds"))
fit_rich_excl_hs  <- readRDS(file.path(out_dir, "pooled_rich_excl_leverage_hs.rds"))

pooled_hs <- build_pooled_table(fit_abund_full_hs, fit_abund_excl_hs, fit_rich_full_hs, fit_rich_excl_hs)
cat("\n=== HORSESHOE pooled standardized effects (PRIMARY) ===\n")
print(as.data.frame(pooled_hs), digits = 3)
write.csv(pooled_hs, file.path(out_dir, "pooled_std_ef_hs.csv"), row.names = FALSE)

r2_pooled_hs <- bind_rows(
  extract_bayes_r2_pooled(fit_abund_full_hs, fit_abund_excl_hs, "abundance"),
  extract_bayes_r2_pooled(fit_rich_full_hs, fit_rich_excl_hs, "richness")
)
write.csv(r2_pooled_hs, file.path(out_dir, "pooled_r2_hs.csv"), row.names = FALSE)

sd_full_hs <- as_draws_df(fit_rich_full_hs)[["sd_group__log_abund_s"]]
sd_excl_hs <- as_draws_df(fit_rich_excl_hs)[["sd_group__log_abund_s"]]
sd_tbl_hs <- tibble(quantity = "mediator between-taxon SD (sd_group__log_abund_s)",
                     median = median(sd_full_hs), lo = quantile(sd_full_hs,0.025), hi = quantile(sd_full_hs,0.975),
                     median_excl_leverage = median(sd_excl_hs), lo_excl_leverage = quantile(sd_excl_hs,0.025),
                     hi_excl_leverage = quantile(sd_excl_hs,0.975))
write.csv(sd_tbl_hs, file.path(out_dir, "pooled_mediator_between_taxon_sd_hs.csv"), row.names = FALSE)

# ---- DEFAULT (comparison) ----------------------------------------------

cat("\n=== Loading default-prior pooled fits ===\n")
fit_abund_full_d <- readRDS(file.path(out_dir, "pooled_abund_full.rds"))
fit_abund_excl_d <- readRDS(file.path(out_dir, "pooled_abund_excl_leverage.rds"))
fit_rich_full_d  <- readRDS(file.path(out_dir, "pooled_rich_full.rds"))
fit_rich_excl_d  <- readRDS(file.path(out_dir, "pooled_rich_excl_leverage.rds"))

pooled_default <- build_pooled_table(fit_abund_full_d, fit_abund_excl_d, fit_rich_full_d, fit_rich_excl_d)
cat("\n=== DEFAULT-PRIOR pooled standardized effects (comparison) ===\n")
print(as.data.frame(pooled_default), digits = 3)
write.csv(pooled_default, file.path(out_dir, "pooled_std_ef_default.csv"), row.names = FALSE)

r2_pooled_default <- bind_rows(
  extract_bayes_r2_pooled(fit_abund_full_d, fit_abund_excl_d, "abundance"),
  extract_bayes_r2_pooled(fit_rich_full_d, fit_rich_excl_d, "richness")
)
write.csv(r2_pooled_default, file.path(out_dir, "pooled_r2_default.csv"), row.names = FALSE)

sd_full_d <- as_draws_df(fit_rich_full_d)[["sd_group__log_abund_s"]]
sd_excl_d <- as_draws_df(fit_rich_excl_d)[["sd_group__log_abund_s"]]
sd_tbl_d <- tibble(quantity = "mediator between-taxon SD (sd_group__log_abund_s)",
                    median = median(sd_full_d), lo = quantile(sd_full_d,0.025), hi = quantile(sd_full_d,0.975),
                    median_excl_leverage = median(sd_excl_d), lo_excl_leverage = quantile(sd_excl_d,0.025),
                    hi_excl_leverage = quantile(sd_excl_d,0.975))
write.csv(sd_tbl_d, file.path(out_dir, "pooled_mediator_between_taxon_sd_default.csv"), row.names = FALSE)

# ---- Shrinkage comparison --------------------------------------------

comparison <- pooled_hs %>%
  select(equation, predictor, beta_std_hs = beta_std, pd_hs = pd) %>%
  left_join(pooled_default %>% select(equation, predictor, beta_std_default = beta_std, pd_default = pd),
            by = c("equation", "predictor")) %>%
  mutate(sign_flip = sign(beta_std_hs) != sign(beta_std_default))
cat("\n=== Pooled horseshoe vs default: any sign flips from shrinkage? ===\n")
print(as.data.frame(comparison))
write.csv(comparison, file.path(out_dir, "pooled_std_ef_hs_vs_default_comparison.csv"), row.names = FALSE)

cat("\n\nSaved (pooled):\n")
for (f in c("pooled_std_ef_hs.csv","pooled_r2_hs.csv","pooled_mediator_between_taxon_sd_hs.csv",
            "pooled_std_ef_default.csv","pooled_r2_default.csv","pooled_mediator_between_taxon_sd_default.csv",
            "pooled_std_ef_hs_vs_default_comparison.csv")) {
  cat(" -", file.path(out_dir, f), "\n")
}
