#############################################################
## Rarefied pipeline -- Step 6: standardized path effects, PER-TAXON FULL
## SEMs
##
## Mirrors VVH's 12_full_outputs.R method exactly: variance-decomposition
## standardization (Nakagawa, Johnson & Schielzeth 2017). For each path,
## beta_std = beta / sqrt(Var(eta) + sigma^2_dist):
##   NegBin (log link, abundance)        : log(1 + 1/mu + 1/theta)
##   Gaussian/skew_normal (identity link, MeanIndex1/DeltaIndex1/richness)
##                                        : beta_std = beta / sd(y) directly
##                                          (mu already on the response
##                                          scale, no log-eta decomposition
##                                          needed)
##
## Richness family is NOT uniform across taxa here (gaussian for 8, skew_
## normal for 4, per Step 1 -- see STATUS_TABLE.md) -- read directly from
## each fit object (fit$formula$forms$rrrichmn$family$family), not assumed,
## same "verify don't narrate" standard used throughout this pipeline.
##
## Significance criterion: pd > 0.95 ALONE, 5-class arrow thickness by pd
## category, matching every other output script in this project.
##
## Final 12-taxon scope: trmt and g_birds both excluded (see STATUS_TABLE.md
## Step 2 -- rarefied continuous richness cannot represent either taxon's
## near-binary zero-heavy structure; confirmed via posterior-predictive
## check, not assumed).
#############################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(tibble)

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "fbirds",
                "gmmls", "llart", "moths", "nocinsc", "sdlngs")

ckpt_dir <- here("Output/Rarefied/Step2_results/checkpoints")
out_dir  <- here("Output/Rarefied/Step6_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sem_fits <- map(taxa_names, ~ readRDS(file.path(ckpt_dir, paste0("S1_", .x, ".rds")))) %>% set_names(taxa_names)
hs_fits  <- map(taxa_names, ~ readRDS(file.path(ckpt_dir, paste0("S2_", .x, ".rds")))) %>% set_names(taxa_names)

# =============================================================
# Distribution-specific variance term (NegBin only -- the sole log-link
# equation in this pipeline; richness/MeanIndex1/DeltaIndex1 are all
# identity-link and use beta/sd(y) directly, see standardize_path())
# =============================================================

dist_var_negbinomial <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  shape_col <- paste0("shape_", resp_name)
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found for ", resp_name)
  theta <- draws[[shape_col]]
  log(1 + 1 / mu_by_draw + 1 / theta)
}

get_family_type <- function(fit, resp_name) fit$formula$forms[[resp_name]]$family$family

# brms strips underscores from response names for the internal resp
# identifier (rr_rich_mn -> rrrichmn) but fit$data keeps the ORIGINAL
# column name -- documented trap, caught once already in this pipeline
# (Step 2's g_birds zero-boundary check, see STATUS_TABLE.md). Map back
# explicitly rather than assume resp_name == data column name.
resp_data_col <- function(resp_name) {
  switch(resp_name, rrrichmn = "rr_rich_mn", resp_name)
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

  if (fam %in% c("gaussian", "skew_normal")) {
    beta_std <- beta / stats::sd(fit$data[[resp_data_col(resp_name)]])
  } else if (fam == "negbinomial") {
    epred    <- posterior_epred(fit, resp = resp_name)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- dist_var_negbinomial(fit, resp_name)
    beta_std <- beta / sqrt(var_eta + var_dist)
  } else {
    stop("family not handled: ", fam, " for ", resp_name)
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
         beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd,
         family = fam)
}

extract_all_paths <- function(fit, resp_name) {
  draws      <- as_draws_df(fit)
  b_cols     <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  predictors <- gsub(paste0("^b_", resp_name, "_"), "", b_cols)
  predictors <- setdiff(predictors, "Intercept")
  map_dfr(predictors, ~ standardize_path(fit, resp_name, .x))
}

# Table-level sanity check -- see VVH's 12_full_outputs.R for the bug
# precedent (tibble self-shadowing collapsing beta_std_lo/hi/pd). Absent
# here since summary scalars are already named distinctly above, but
# checked anyway so this stays true by verification.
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

add_thickness <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(
      pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9
    ),
    significant = pd > 0.95,
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

# =============================================================
# FULL TABLE -- all 12 taxa, all 4 equations, both prior types
# =============================================================

build_table <- function(fits, label) {
  map_dfr(names(fits), function(taxon) {
    fit <- fits[[taxon]]
    bind_rows(
      extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
      extract_all_paths(fit, "rrrichmn")    %>% mutate(taxon = taxon, equation = "richness"),
      extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "PCA_mean"),
      extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "PCA_delta")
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
  r2_rich  <- bayes_R2(fit, resp = "rrrichmn")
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

cat("\nSTEP 6 (per-taxon full) COMPLETE.\n")
