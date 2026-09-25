##########################################################################
## Old-growth pipeline -- Step 3: pooled model, 8 taxa
##
## Architecture decided by scoping proposal (see conversation record /
## STATUS_TABLE.md), NOT assumed to mirror the other pipelines' pooled
## models:
## - Mean/DeltaIndex1: FIXED (population-level) slopes only, no random
##   slope by taxon. Per-taxon leave-one-out work showed several of these
##   effects flip sign when a single plot is removed -- not a well-posed
##   question to ask for between-taxon variance at only 8 groups.
## - Mediator (abundance -> richness): TAXON-VARYING (random) slope,
##   uncorrelated with the random intercept (||). This is the one effect
##   that was robust and taxon-consistent in the per-taxon leave-one-out
##   checks, so a random slope is asking a much better-posed question here.
## - Richness family: plain POISSON, no shape/dispersion term at all. All
##   8 taxa individually settled on Poisson for richness (no Poisson-vs-NB
##   heterogeneity to absorb via shape~(1|group), unlike VVH/Rarefied where
##   that heterogeneity was the reason for a group-varying shape).
## - Abundance family: negbinomial for all 8 taxa (uniform), so
##   shape~(1|group) is used to let dispersion MAGNITUDE vary across taxa's
##   very different abundance scales (ants 0-105 vs sbtl 0-914) -- but
##   regularized (exponential(2) prior on the group-SD, same convention as
##   Rarefied/VVH) from the start, not added reactively after a divergence,
##   since only 8 groups is thin for an unregularized variance component.
## - No time path anywhere (Mean/Delta are covariates, not RegTime
##   outcomes, within old-growth) -- this is a 2-equation joint question,
##   architecturally simpler than the other pipelines' 4-equation joints,
##   not "the same thing minus 2 equations."
## - Mediator functional form: log(abundance+1) applied UNIFORMLY across
##   all 8 taxa in the pooled equation, following the Rarefied/VVH pooled-
##   model precedent of a single shared transform regardless of each
##   taxon's own individually-settled per-taxon form (only g_mmls/moths
##   individually preferred log; the other 6 were ambiguous/hump-shaped,
##   not positively confirmed as raw-preferred over log).
##
## LEVERAGE-POINT CHECK BUILT IN FROM THE START (not a follow-up): the
## same 3 plots (OG39, OG41, OG47) that showed up across multiple taxa's
## individual pareto-k flags are structurally present in EVERY taxon's
## copy of the stacked data (Mean/Delta are literally the same 17 values
## repeated 8x). Both equations are fit twice -- full 8x17=136 rows, and
## excluding all 8 taxa's copies of these 3 plots (8x14=112 rows) -- and
## the mediator's random-slope comparison is included, not just Mean/Delta,
## since the case for giving it a random slope rests on it being robust,
## and that was only confirmed per-taxon, not at the pooled level with
## these plots removed.
##
## EXPLICIT THRESHOLD, DECIDED BEFORE FITTING: if a pooled Mean/Delta (or
## mediator) estimate flips sign or its pd collapses toward non-decisive
## (moving into the ~0.5-0.6 range from a previously decisive value, or
## vice versa) between the full and excl-3-plots fits, that estimate is
## reported as INCONCLUSIVE / leverage-dependent, not as a stated finding
## -- same standard already applied to the per-taxon results.
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(brms)

set.seed(2601)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

out_dir <- here("Output/OldGrowth/Step3_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Build pooled data ----------------------------------------------------

og_data <- readRDS(here("Output/OldGrowth/Step1_results/og_data.rds"))
taxa_in <- names(og_data)
stopifnot(length(taxa_in) == 8)

data_pooled <- bind_rows(og_data) %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    MeanIndex1_s  = as.numeric(scale(OG_MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(OG_DeltaIndex1))
  )

cat("=== data_pooled structure ===\n")
cat("n rows:", nrow(data_pooled), " (expect 8*17 = 136)\n")
print(table(data_pooled$group))

# Fresh per-taxon pareto-k pass on the corrected (reduced-predictor) models
# (Scripts/OldGrowth/04_pareto_k_check.R, 2026-09-16) flagged a smaller,
# more spread-out set than the old full-predictor version's OG39/41/47:
# f_birds richness (OG39, OG44), moths richness (OG46), sbtl richness
# (OG41), dbtl abundance (OG40) -- 4 models, union of 5 distinct plots, no
# single plot dominating across most models the way OG39/41/47 did before.
# Excluding the full union for the pooled-level check, consistent with the
# per-taxon methodology.
leverage_plots <- c("OG39", "OG40", "OG41", "OG44", "OG46")
data_pooled_excl <- data_pooled %>% filter(!Plot_ID %in% leverage_plots)
cat("\nn rows excl. leverage plots:", nrow(data_pooled_excl), " (expect 8*12 = 96)\n")

prior_shape <- prior(exponential(2), class = "sd", dpar = "shape")

# ---- ABUNDANCE: negbinomial, fixed MeanIndex1 only, (1|group) intercept + -
# regularized shape~(1|group). DeltaIndex1_s dropped -- corrected 2026-09-15
# spec (abundance ~ MeanIndex1 only). ---------------------------------------

## Retry wrapper: this session repeatedly hit transient Stan C++-compile
## failures (cc1plus.exe out of memory / "invalid connection" in sink()),
## confirmed as environment resource pressure, not a statistical problem
## (identical settings succeed on retry). Same fix as
## Scripts/OldGrowth/05_loo_refit_flagged.R.
with_retry <- function(expr_fn, max_tries = 3) {
  for (attempt in seq_len(max_tries)) {
    result <- tryCatch(expr_fn(), error = function(e) {
      message("Attempt ", attempt, "/", max_tries, " FAILED: ", conditionMessage(e))
      NULL
    })
    if (!is.null(result)) return(result)
    if (attempt < max_tries) Sys.sleep(15)
  }
  stop("Exhausted ", max_tries, " attempts")
}

fit_abund <- function(data) {
  with_retry(function() brm(
    bf(abundance ~ MeanIndex1_s + (1 | group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data, prior = prior_shape,
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12),
    refresh = 0, silent = 2
  ))
}

cat("\n=== Fitting pooled abundance: FULL (n=136) ===\n")
fit_abund_full <- fit_abund(data_pooled)
saveRDS(fit_abund_full, file.path(out_dir, "pooled_abund_full.rds"))
cat("rhat_max:", max(rhat(fit_abund_full), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_abund_full)$Value[nuts_params(fit_abund_full)$Parameter == "divergent__"]), "\n")

cat("\n=== Fitting pooled abundance: EXCL. leverage plots (n=96) ===\n")
fit_abund_excl <- fit_abund(data_pooled_excl)
saveRDS(fit_abund_excl, file.path(out_dir, "pooled_abund_excl_leverage.rds"))
cat("rhat_max:", max(rhat(fit_abund_excl), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_abund_excl)$Value[nuts_params(fit_abund_excl)$Parameter == "divergent__"]), "\n")

# ---- RICHNESS: plain poisson, fixed DeltaIndex1 only + mediator, ----------
# (1 + log_abund_s || group) random intercept + mediator slope -------------
# MeanIndex1_s dropped -- corrected 2026-09-15 spec (richness ~ DeltaIndex1
# + mediator only).
#
## Earlier bug (now folded in, fixed here from the start): log_abund_s must
## appear in BOTH the fixed-effects part AND the random-effects term.
## Putting it only in the random part (as an earlier version of this script
## did) makes brms fit ONLY taxon-specific deviations (sd_group__log_abund_s)
## around an implicit zero, with NO population-level mediator slope at all
## (confirmed at the time: variables(fit) had no b_log_abund_s) -- a
## no-pooling-on-the-mean model by accident, not the intended partial-
## pooling structure.
fit_rich <- function(data) {
  with_retry(function() brm(
    bf(raw_rich ~ DeltaIndex1_s + log_abund_s + (1 + log_abund_s || group),
       family = poisson()),
    data = data,
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12),
    refresh = 0, silent = 2
  ))
}

cat("\n=== Fitting pooled richness: FULL (n=136) ===\n")
fit_rich_full <- fit_rich(data_pooled)
saveRDS(fit_rich_full, file.path(out_dir, "pooled_rich_full.rds"))
cat("rhat_max:", max(rhat(fit_rich_full), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_rich_full)$Value[nuts_params(fit_rich_full)$Parameter == "divergent__"]), "\n")

cat("\n=== Fitting pooled richness: EXCL. leverage plots (n=96) ===\n")
fit_rich_excl <- fit_rich(data_pooled_excl)
saveRDS(fit_rich_excl, file.path(out_dir, "pooled_rich_excl_leverage.rds"))
cat("rhat_max:", max(rhat(fit_rich_excl), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_rich_excl)$Value[nuts_params(fit_rich_excl)$Parameter == "divergent__"]), "\n")

# ---- Compare fixed effects, full vs excl-leverage --------------------------

extract_fixed <- function(fit, params) {
  draws <- as_draws_df(fit)
  map_dfr(params, function(p) {
    v <- draws[[p]]
    tibble(param = p, median = median(v), lo = quantile(v, 0.025), hi = quantile(v, 0.975),
           pd = max(mean(v > 0), mean(v < 0)))
  })
}

cat("\n\n=== ABUNDANCE: MeanIndex1 fixed effect, full vs excl-leverage ===\n")
abund_comp <- bind_rows(
  extract_fixed(fit_abund_full, c("b_MeanIndex1_s")) %>% mutate(scope = "full"),
  extract_fixed(fit_abund_excl, c("b_MeanIndex1_s")) %>% mutate(scope = "excl_leverage")
)
print(as.data.frame(abund_comp))

cat("\n\n=== RICHNESS: DeltaIndex1 fixed effect, full vs excl-leverage ===\n")
rich_comp <- bind_rows(
  extract_fixed(fit_rich_full, c("b_DeltaIndex1_s")) %>% mutate(scope = "full"),
  extract_fixed(fit_rich_excl, c("b_DeltaIndex1_s")) %>% mutate(scope = "excl_leverage")
)
print(as.data.frame(rich_comp))

cat("\n\n=== MEDIATOR: population-level slope + between-taxon SD, full vs excl-leverage ===\n")
mediator_comp <- bind_rows(
  extract_fixed(fit_rich_full, c("b_log_abund_s")) %>% mutate(scope = "full"),
  extract_fixed(fit_rich_excl, c("b_log_abund_s")) %>% mutate(scope = "excl_leverage")
)
print(as.data.frame(mediator_comp))

sd_full <- as_draws_df(fit_rich_full)[["sd_group__log_abund_s"]]
sd_excl <- as_draws_df(fit_rich_excl)[["sd_group__log_abund_s"]]
cat("\nmediator between-taxon SD: full median =", median(sd_full), " 95% CI [", quantile(sd_full,0.025), ",", quantile(sd_full,0.975), "]\n")
cat("mediator between-taxon SD: excl_leverage median =", median(sd_excl), " 95% CI [", quantile(sd_excl,0.025), ",", quantile(sd_excl,0.975), "]\n")

results <- list(abund_comp = abund_comp, rich_comp = rich_comp, mediator_comp = mediator_comp,
                 mediator_sd_full = sd_full, mediator_sd_excl = sd_excl)
saveRDS(results, file.path(out_dir, "pooled_leverage_comparison.rds"))

cat("\n\n#####################################################\n")
cat("OLD-GROWTH STEP 3 (pooled model + leverage check) COMPLETE.\n")
cat("#####################################################\n")
