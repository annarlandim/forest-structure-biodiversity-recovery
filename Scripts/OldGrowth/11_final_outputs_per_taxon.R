##########################################################################
## Old-growth pipeline -- Step 5: FINAL per-taxon output tables, matching
## the main/VVH/Rarefied pipelines' exact convention:
##   - horseshoe(df=3) is the PRIMARY reported specification; default-prior
##     is a comparison table only (per Carsten: "I probably would only show
##     the shrunken model, and put the comparison into the appendix").
##   - thickness_mm (5-class scheme from pd), crosses_null, significant
##     (pd>0.95) columns, identical formulas to 09B_full_outputs_rec.R /
##     VVH's 12_full_outputs.R.
##   - check_pd_sanity() table-level validation (zero-width-CI + %-extreme
##     pd checks) before trusting any table -- same convention, given this
##     project's own history of a tibble-shadowing bug producing exactly
##     that fingerprint (pd==1, zero-width CI) undetected until checked.
##   - R2/R2_lower/R2_upper column names (not R2_lo/R2_hi, which the
##     earlier old-growth scripts used inconsistently with the rest of the
##     project).
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(brms)

ckpt_dir <- here("Output/OldGrowth/Step1_results/checkpoints")
out_dir  <- here("Output/OldGrowth/Step2_results")

taxa_in <- c("ants", "bats", "bees", "dbtl", "sbtl", "f_birds", "g_mmls", "moths")
rich_mediator_log <- c("g_mmls", "moths")
rich_family <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")

abund_ckpt_default <- setNames(paste0("abund_", taxa_in, "_negbinomial.rds"), taxa_in)
abund_ckpt_default["moths"] <- "abund_moths_negbinomial_regprior.rds"
abund_ckpt_hs <- setNames(paste0("abund_", taxa_in, "_hs.rds"), taxa_in)

rich_ckpt_default <- setNames(
  ifelse(taxa_in %in% rich_mediator_log,
         paste0("rich_", taxa_in, "_logmediator.rds"),
         paste0("rich_", taxa_in, "_", rich_family[taxa_in], ".rds")),
  taxa_in
)
rich_ckpt_hs <- setNames(paste0("rich_", taxa_in, "_hs.rds"), taxa_in)

load_fits <- function(ckpt_vec) setNames(lapply(ckpt_vec, function(f) readRDS(file.path(ckpt_dir, f))), names(ckpt_vec))

# ---- Variance-decomposition standardization (Nakagawa, Johnson & Schielzeth 2017) ----

dist_var_poisson <- function(fit) {
  epred <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  log(1 + 1 / mu_by_draw)
}
dist_var_negbinomial <- function(fit) {
  epred <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  draws <- as_draws_df(fit)
  if (!"shape" %in% names(draws)) stop("shape parameter not found")
  theta <- draws[["shape"]]
  log(1 + 1 / mu_by_draw + 1 / theta)
}
get_family <- function(fit) fit$family$family

standardize_path <- function(fit, predictor_col) {
  draws <- as_draws_df(fit)
  beta_col <- paste0("b_", predictor_col)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]

  fam <- get_family(fit)
  epred <- posterior_epred(fit)
  var_eta <- apply(log(epred), 1, stats::var)
  var_dist <- switch(fam,
                      "poisson" = dist_var_poisson(fit),
                      "negbinomial" = dist_var_negbinomial(fit),
                      stop("family not handled: ", fam))
  beta_std_draws <- beta / sqrt(var_eta + var_dist)

  if (length(unique(round(beta_std_draws, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", predictor_col,
         " -- check for a masked var()/sd() or scalar distribution-variance term")
  }

  # Compute scalars into DISTINCTLY-named locals before the tibble() call --
  # see this project's documented tibble-self-shadowing bug (naming a
  # column "beta_std" and then referencing "beta_std" again later in the
  # SAME tibble() call resolves to the just-created scalar, not the
  # original draws vector -- collapses lo/hi/pd silently).
  b_med <- stats::median(beta_std_draws)
  b_lo  <- stats::quantile(beta_std_draws, 0.025)
  b_hi  <- stats::quantile(beta_std_draws, 0.975)
  b_pd  <- max(mean(beta_std_draws > 0), mean(beta_std_draws < 0))

  tibble(predictor = predictor_col, beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

extract_all_paths <- function(fit) {
  draws <- as_draws_df(fit)
  b_cols <- grep("^b_", names(draws), value = TRUE)
  predictors <- setdiff(gsub("^b_", "", b_cols), "Intercept")
  map_dfr(predictors, ~ standardize_path(fit, .x))
}

add_classification <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9),
    significant  = pd > 0.95,
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

# Table-level sanity check (same convention/thresholds as VVH's
# 14_pooled_full_outputs.R check_pd_sanity()) -- fatal on a zero-width CI
# (the tibble-shadowing bug's deterministic fingerprint), a softer flag on
# an implausible share of pd exactly 0/1.
check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf("SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI) -- not a valid posterior result.",
                 n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
  if (nrow(df) < min_n_for_fraction_check) {
    message(sprintf("pd sanity check: zero-width CI check passed (0 flagged). Skipping %%-extreme check -- only %d rows (%.1f%% pd-extreme).",
                     nrow(df), 100 * frac_extreme))
    return(invisible(df))
  }
  if (frac_extreme > extreme_threshold) {
    stop(sprintf("SANITY CHECK FAILED: %.1f%% of rows have pd exactly 0 or 1 (%d/%d) -- investigate before trusting this table.",
                 100 * frac_extreme, sum(df$pd %in% c(0, 1)), nrow(df)))
  }
  message(sprintf("pd sanity check passed: %.1f%% pd-extreme rows, 0 zero-width CIs.", 100 * frac_extreme))
  invisible(df)
}

build_std_effects <- function(abund_fits, rich_fits) {
  abund_effects <- map_dfr(taxa_in, function(tx) extract_all_paths(abund_fits[[tx]]) %>% mutate(taxon = tx, equation = "abundance"))
  rich_effects  <- map_dfr(taxa_in, function(tx) extract_all_paths(rich_fits[[tx]])  %>% mutate(taxon = tx, equation = "richness"))
  bind_rows(abund_effects, rich_effects) %>%
    select(taxon, equation, predictor, beta_std, beta_std_lo, beta_std_hi, pd) %>%
    arrange(match(taxon, taxa_in), equation) %>%
    add_classification()
}

extract_bayes_r2 <- function(abund_fits, rich_fits) {
  map_dfr(taxa_in, function(tx) {
    r2_a <- bayes_R2(abund_fits[[tx]]); r2_r <- bayes_R2(rich_fits[[tx]])
    tibble(taxon = tx, equation = c("abundance", "richness"),
           R2 = c(r2_a[1,"Estimate"], r2_r[1,"Estimate"]),
           R2_lower = c(r2_a[1,"Q2.5"], r2_r[1,"Q2.5"]),
           R2_upper = c(r2_a[1,"Q97.5"], r2_r[1,"Q97.5"]))
  })
}

# ---- HORSESHOE (primary) ----------------------------------------------

cat("=== Loading horseshoe fits ===\n")
abund_fits_hs <- load_fits(abund_ckpt_hs)
rich_fits_hs  <- load_fits(rich_ckpt_hs)

std_effects_hs <- build_std_effects(abund_fits_hs, rich_fits_hs)
check_pd_sanity(std_effects_hs)
cat("\n=== HORSESHOE standardized path effects (PRIMARY) ===\n")
print(as.data.frame(std_effects_hs), digits = 3)
write.csv(std_effects_hs, file.path(out_dir, "std_ef_full_hs.csv"), row.names = FALSE)

r2_hs <- extract_bayes_r2(abund_fits_hs, rich_fits_hs)
cat("\n=== HORSESHOE Bayesian R^2 (PRIMARY) ===\n")
print(as.data.frame(r2_hs), digits = 3)
write.csv(r2_hs, file.path(out_dir, "r2_full_hs.csv"), row.names = FALSE)

# ---- DEFAULT (comparison / appendix) -----------------------------------

cat("\n=== Loading default-prior fits ===\n")
abund_fits_default <- load_fits(abund_ckpt_default)
rich_fits_default  <- load_fits(rich_ckpt_default)

std_effects_default <- build_std_effects(abund_fits_default, rich_fits_default)
check_pd_sanity(std_effects_default)
cat("\n=== DEFAULT-PRIOR standardized path effects (comparison) ===\n")
print(as.data.frame(std_effects_default), digits = 3)
write.csv(std_effects_default, file.path(out_dir, "std_ef_full_default.csv"), row.names = FALSE)

r2_default <- extract_bayes_r2(abund_fits_default, rich_fits_default)
write.csv(r2_default, file.path(out_dir, "r2_full_default.csv"), row.names = FALSE)

# ---- Shrinkage comparison: does horseshoe change any conclusion? ----------

comparison <- std_effects_hs %>%
  select(taxon, equation, predictor, beta_std_hs = beta_std, pd_hs = pd) %>%
  left_join(std_effects_default %>% select(taxon, equation, predictor, beta_std_default = beta_std, pd_default = pd),
            by = c("taxon", "equation", "predictor")) %>%
  mutate(sign_flip = sign(beta_std_hs) != sign(beta_std_default))

cat("\n=== Horseshoe vs default: any sign flips from shrinkage? ===\n")
print(as.data.frame(comparison %>% filter(sign_flip)))
if (!any(comparison$sign_flip)) cat("None -- horseshoe shrinkage does not reverse any path's direction.\n")
write.csv(comparison, file.path(out_dir, "std_ef_hs_vs_default_comparison.csv"), row.names = FALSE)

cat("\n\nSaved:\n")
for (f in c("std_ef_full_hs.csv", "r2_full_hs.csv", "std_ef_full_default.csv", "r2_full_default.csv", "std_ef_hs_vs_default_comparison.csv")) {
  cat(" -", file.path(out_dir, f), "\n")
}
