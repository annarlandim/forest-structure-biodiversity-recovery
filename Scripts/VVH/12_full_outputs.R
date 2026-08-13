#############################################################
## VVH pipeline -- Step 5: standardized path effects, PER-TAXON FULL SEMs
##
## Mirrors 09B_full_outputs_rec.R's method exactly (verified compatible
## with this brms version/data structure before writing this script):
## variance-decomposition standardization (Nakagawa, Johnson & Schielzeth
## 2017). For each path, beta_std = beta / sqrt(Var(eta) + sigma^2_dist):
##   Poisson : log(1 + 1/mu)
##   NegBin  : log(1 + 1/mu + 1/theta)          [theta = shape]
##   ZI      : no analytic term -> simulated TOTAL variance from
##             posterior_predict (var(eta) NOT added again for ZI)
##   Gaussian (identity link): beta_std = beta / sd(y)
##
## Significance criterion: pd > 0.95 ALONE (not pd+ROPE), 5-class arrow
## thickness by pd category, per instruction.
##
## ZI taxa this pipeline: g_birds AND trmt (two, not just g_birds as in
## the PCA-based pipeline) -- both use the simulated-variance fallback.
#############################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(tibble)

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc", "trmt")

ckpt_dir <- here("Output/VVH/Step3_results/checkpoints")
out_dir  <- here("Output/VVH/Step5_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

hs_fits <- map(taxa_names, ~ readRDS(file.path(ckpt_dir, paste0("S2_", .x, ".rds")))) %>% set_names(taxa_names)
sem_fits <- map(taxa_names, ~ readRDS(file.path(ckpt_dir, paste0("S1_", .x, ".rds")))) %>% set_names(taxa_names)

# =============================================================
# Distribution-specific variance terms (per-draw VECTORS)
# =============================================================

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

# brms strips underscores from response names for internal parameter names
# (mean_vvh -> meanvvh) but fit$data keeps the ORIGINAL column name -- map
# back explicitly rather than assume resp_name == data column name (this
# didn't matter for the PCA pipeline's MeanIndex1/DeltaIndex1, which have
# no underscores to strip; it does matter here).
resp_data_col <- function(resp_name) {
  switch(resp_name, meanvvh = "mean_vvh", deltavvh = "delta_vvh", resp_name)
}

# =============================================================
# Standardize one path
# =============================================================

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
    stop("beta_std collapsed to a constant for ", resp_name, "_", predictor_name,
         " -- check for a masked var()/sd() or a scalar distribution-variance term")
  }

  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = paste0(resp_name, "_", predictor_name),
         beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

extract_all_paths <- function(fit, resp_name) {
  draws      <- as_draws_df(fit)
  b_cols     <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  predictors <- gsub(paste0("^b_", resp_name, "_"), "", b_cols)
  predictors <- setdiff(predictors, "Intercept")
  map_dfr(predictors, ~ standardize_path(fit, resp_name, .x))
}

# Table-level sanity check, added 2026-08-06 after a tibble-self-shadowing
# bug was found producing pd == 1 for 100% of rows in this pipeline's
# simplified/pooled output scripts (13/14/15) -- absent here since this
# script already computed b_med/b_lo/b_hi/b_pd under distinct names before
# the tibble() call, but adding the check anyway so this stays true by
# verification, not by accident, and so any future edit here is caught too.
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

add_thickness <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(
      pd < 0.75 ~ 0.1,
      pd < 0.90 ~ 0.3,
      pd < 0.95 ~ 0.5,
      pd < 0.99 ~ 0.7,
      TRUE      ~ 0.9
    ),
    significant = pd > 0.95,   # pd-only criterion, per instruction (not pd+ROPE)
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

# =============================================================
# FULL TABLE -- all 14 taxa, all 4 equations, both prior types
# =============================================================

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

cat("Building standardized-effects table: horseshoe (primary)...\n")
all_std_effects_hs <- build_table(hs_fits, "horseshoe")
cat("Building standardized-effects table: default (appendix)...\n")
all_std_effects_default <- build_table(sem_fits, "default")

all_std_effects <- bind_rows(all_std_effects_hs, all_std_effects_default)
check_pd_sanity(all_std_effects)
write.csv(all_std_effects, file.path(out_dir, "full_std_effects.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "full_std_effects.csv"), "\n")

# =============================================================
# Bayes R2
# =============================================================

extract_bayes_r2 <- function(fit, taxon_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rawrich")
  tibble(taxon = taxon_name, equation = c("abundance", "richness"),
         R2 = c(r2_abund[1, "Estimate"], r2_rich[1, "Estimate"]),
         R2_lower = c(r2_abund[1, "Q2.5"], r2_rich[1, "Q2.5"]),
         R2_upper = c(r2_abund[1, "Q97.5"], r2_rich[1, "Q97.5"]))
}

cat("Computing Bayes R2 (horseshoe)...\n")
all_r2_hs <- map_dfr(names(hs_fits), ~ extract_bayes_r2(hs_fits[[.x]], .x)) %>% mutate(prior = "horseshoe")
cat("Computing Bayes R2 (default)...\n")
all_r2_default <- map_dfr(names(sem_fits), ~ extract_bayes_r2(sem_fits[[.x]], .x)) %>% mutate(prior = "default")
all_r2 <- bind_rows(all_r2_hs, all_r2_default)
write.csv(all_r2, file.path(out_dir, "full_bayes_r2.csv"), row.names = FALSE)
cat("Saved:", file.path(out_dir, "full_bayes_r2.csv"), "\n")

# =============================================================
# Default vs horseshoe shrinkage comparison (appendix)
# =============================================================

compare_shrinkage <- function(taxon_name, default_fit, hs_fit) {
  def <- as.data.frame(fixef(default_fit))
  hs  <- as.data.frame(fixef(hs_fit))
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

cat("Computing default-vs-horseshoe shrinkage comparison...\n")
shrinkage_comparison <- map_dfr(taxa_names, ~ compare_shrinkage(.x, sem_fits[[.x]], hs_fits[[.x]]))
write.csv(shrinkage_comparison, file.path(out_dir, "full_shrinkage_comparison.csv"), row.names = FALSE)

cat("\n=== Paths where conclusion (excludes-zero) changed between default and horseshoe ===\n")
print(as.data.frame(shrinkage_comparison %>% filter(conclusion_changed)))

cat("\n=== Per-taxon flip summary ===\n")
print(as.data.frame(shrinkage_comparison %>%
  filter(!grepl("Intercept", coefficient)) %>%
  group_by(taxon) %>%
  summarise(n_paths = n(), n_flipped = sum(conclusion_changed))))

cat("\nSTEP 5 (per-taxon full) COMPLETE.\n")
