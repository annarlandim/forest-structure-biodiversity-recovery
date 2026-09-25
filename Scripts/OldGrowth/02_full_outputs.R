##########################################################################
## Old-growth pipeline -- Step 2: standardized path effects (final result)
##
## Answers the two questions old-growth data can support:
##   H2: does structural heterogeneity (OG_MeanIndex1/OG_DeltaIndex1)
##       predict abundance and/or richness?
##   Mediator: does abundance -> richness still hold outside a recovery
##       gradient?
##
## Method: variance-decomposition standardization (Nakagawa, Johnson &
## Schielzeth 2017), same as the main/VVH pipelines' full_outputs scripts:
##   beta_std = beta / sqrt(Var(eta) + sigma^2_distribution)
##   Poisson : sigma^2_dist = log(1 + 1/mu)
##   NegBin  : sigma^2_dist = log(1 + 1/mu + 1/theta)
## Unlike those pipelines' multivariate bf() SEMs, each old-growth equation
## here is its own univariate brm() fit (no time path to jointly model), so
## parameter names have no resp_name prefix and shape is just "shape", not
## "shape_<resp>".
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(brms)

ckpt_dir <- here("Output/OldGrowth/Step1_results/checkpoints")
out_dir  <- here("Output/OldGrowth/Step2_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Final specification per taxon (must match Scripts/OldGrowth/01_family_form_calibration.R) ----

taxa_in <- c("ants", "bats", "bees", "dbtl", "sbtl", "f_birds", "g_mmls", "moths")
# excluded:
## g_birds and termites: too sparse at n = 17 to fit meaningfully. g_birds has only 0-4 abundance values and termites 0-2.
## frogs, ll_art and seedlings: only 8 of the 17 old-growth plots were sampled.
## noc_insc: excluded 2026-09-07, same decision as VVH/Rarefied -- documented
## taxon-level distributional fragility (NB shape instability) in 3 separate
## contexts now, not a one-off. See STATUS_TABLE.md Scope decision section.

abund_ckpt <- setNames(paste0("abund_", taxa_in, "_negbinomial.rds"), taxa_in)
abund_ckpt["moths"] <- "abund_moths_negbinomial_regprior.rds"  # see 01_family_form_calibration.R

rich_family <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")
rich_mediator_log <- c("g_mmls", "moths")   # see 01_family_form_calibration.R
rich_ckpt <- setNames(
  ifelse(taxa_in %in% rich_mediator_log,
         paste0("rich_", taxa_in, "_logmediator.rds"),
         paste0("rich_", taxa_in, "_", rich_family[taxa_in], ".rds")),
  taxa_in
)
# bats/moths use the "poisson" tag (not family-suffixed for log taxa); verify all files exist
stopifnot(all(file.exists(file.path(ckpt_dir, abund_ckpt))))
stopifnot(all(file.exists(file.path(ckpt_dir, rich_ckpt))))

abund_fits <- setNames(lapply(abund_ckpt, function(f) readRDS(file.path(ckpt_dir, f))), taxa_in)
rich_fits  <- setNames(lapply(rich_ckpt,  function(f) readRDS(file.path(ckpt_dir, f))), taxa_in)

# ---- Distribution-specific variance terms (univariate fits: no resp= needed) ----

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

  # NOTE: compute scalars into distinctly-named locals BEFORE building the
  # tibble. tibble() evaluates columns sequentially, so naming a column
  # "beta_std" and then referencing "beta_std" again in a later column
  # expression (e.g. for the CI) would silently resolve to the just-created
  # SCALAR column instead of the posterior vector -- quantile(scalar, .)
  # trivially returns that scalar, collapsing lo/hi/median to one value and
  # pd to exactly 1. Caught via the sanity check below (pd < 0.55 count),
  # not the pre-tibble guard above, since the vector is still fine at that
  # point -- the corruption happens inside tibble()'s own evaluation.
  b_med <- stats::median(beta_std_draws)
  b_lo  <- stats::quantile(beta_std_draws, 0.025)
  b_hi  <- stats::quantile(beta_std_draws, 0.975)
  b_pd  <- max(mean(beta_std_draws > 0), mean(beta_std_draws < 0))

  tibble(
    predictor   = predictor_col,
    beta_std    = b_med,
    beta_std_lo = b_lo,
    beta_std_hi = b_hi,
    pd          = b_pd
  )
}

extract_all_paths <- function(fit) {
  draws <- as_draws_df(fit)
  b_cols <- grep("^b_", names(draws), value = TRUE)
  predictors <- setdiff(gsub("^b_", "", b_cols), "Intercept")
  map_dfr(predictors, ~ standardize_path(fit, .x))
}

# ---- Build the full table ----

abund_effects <- map_dfr(taxa_in, function(tx) {
  extract_all_paths(abund_fits[[tx]]) %>% mutate(taxon = tx, equation = "abundance")
})

rich_effects <- map_dfr(taxa_in, function(tx) {
  extract_all_paths(rich_fits[[tx]]) %>% mutate(taxon = tx, equation = "richness")
})

all_effects <- bind_rows(abund_effects, rich_effects) %>%
  select(taxon, equation, predictor, beta_std, beta_std_lo, beta_std_hi, pd) %>%
  arrange(match(taxon, taxa_in), equation)

cat("=== Old-growth standardized path effects (all", length(taxa_in), "taxa, both equations) ===\n")
print(as.data.frame(all_effects), digits = 3)

# sanity check: fraction of pd values in the uninformative extremes (<0.55 or
# effectively unresolved) -- flags if something broke silently, not a
# significance filter
n_low_pd <- sum(all_effects$pd < 0.55)
cat("\nn paths with pd < 0.55 (weak/no directional signal):", n_low_pd, "of", nrow(all_effects), "\n")

write.csv(all_effects, file.path(out_dir, "std_effects.csv"), row.names = FALSE)
saveRDS(all_effects, file.path(out_dir, "std_effects.rds"))

cat("\n\n#####################################################\n")
cat("OLD-GROWTH STEP 2 (standardized path effects) COMPLETE.\n")
cat("#####################################################\n")
