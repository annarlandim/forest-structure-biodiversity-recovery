##########################################################################
## Old-growth pipeline -- Step 1: data build, functional-form screen
## (loess only, no formal LOO -- n=17 can't support that test), family
## carry-over from the recovery-only pipeline, and pct_rank zero
## calibration check.
##
## Scope decision (see conversation record, not re-derived here):
## - No time path: R_RegTime has zero variance within old-growth (all 17
##   plots share RegTime = 55). Confirmed in Scripts/VVH/01_VIFs.R.
## - Predictors: Rec_MeanIndex1 / Rec_DeltaIndex1 FROM
##   Data/Processed/pca_indexes_rec_og_proj.csv -- old-growth plots PROJECTED
##   onto the recovery-fitted PCA loadings (n=45), not a standalone PCA fit
##   on old-growth alone. CORRECTED FROM AN EARLIER VERSION of this script
##   that used OG_MeanIndex1/OG_DeltaIndex1 (Scripts/02_exp_PCAs.R:1076-1140,
##   a PCA fit on the old-growth subset alone, n=17) -- a PCA with only 17
##   observations is far less stable than projecting onto loadings estimated
##   from 45. That earlier run (all Step 1/2 fits, standardized effects, R^2,
##   and LOO-robustness refits) is archived at
##   Output/OldGrowth_superseded_ownPCA/, not deleted. Values differ
##   substantially in scale/sign, not just numerically: the standalone
##   old-growth PCA was forced to center at 0 (mean_index1 range roughly
##   -2.1 to 1.6); the projected version correctly shows old-growth sitting
##   uniformly high on the recovery structural gradient (Rec_MeanIndex1
##   range ~1.0-2.5, no negative values) rather than artificially centered.
##   Renamed to OG_MeanIndex1/OG_DeltaIndex1 internally below purely to keep
##   the rest of this pipeline's variable names unchanged -- the VALUES are
##   the projected Rec_* scores, not a fresh old-growth-only PCA.
## - Model per taxon, CORRECTED 2026-09-15 (replaces the Mean+Delta-in-both-
##   equations spec used in every prior run of this pipeline, archived at
##   Output/OldGrowth_superseded_fullpredictors/, not deleted):
##     abundance ~ MeanIndex1                    (DeltaIndex1 dropped)
##     raw_rich  ~ DeltaIndex1 + mediator(abundance)   (MeanIndex1 dropped)
##   This is a genuinely different regression for whichever predictor
##   remains in each equation, not a formatting change -- a coefficient
##   from a 1-predictor model is not the same number as from a 2-predictor
##   model, so every fit in this pipeline needed a full refit, not just a
##   filtered output table.
## - The mediator functional-form work (log vs raw abundance, per taxon) is
##   carried forward as a starting assumption -- it was based on the
##   bivariate raw_rich~abundance screen, independent of whether Mean is
##   also in the model -- but re-verified via convergence + calibration on
##   the refit models below, not assumed to transfer silently (same standard
##   applied to every other carried-over decision in this pipeline).
## - Taxa: 14 total, 9 taken forward here (screened via a standalone
##   profiling pass, not reproduced as code in this script):
##     - ants, bats, bees, dbtl, sbtl, f_birds, g_mmls, moths, noc_insc
##   Excluded, by explicit decision:
##     - g_birds, trmt: too sparse at n=17 (mostly 0/1, not worth a formal fit)
##     - frogs, ll_art, sdlngs: n=8 (9 of 17 old-growth plots never sampled
##       for these three taxa -- same 9 plots for all three, a real
##       survey-design gap, not a merge artifact). Dropped from formal
##       fitting entirely, no exploratory version.
##########################################################################

library(here)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(brms)
library(tibble)

set.seed(2601)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA -------------------------------------------------------------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
pca_og    <- read.csv(here("Data/Processed/pca_indexes_rec_og_proj.csv"))

taxa_in   <- c("ants", "bats", "bees", "dbtl", "sbtl", "f_birds", "g_mmls", "moths")
taxa_excl_sparse <- c("g_birds", "trmt")
taxa_excl_n8     <- c("frogs", "ll_art", "sdlngs")
## noc_insc EXCLUDED (2026-09-07), same decision as VVH/Rarefied: documented
## taxon-level fragility, not a one-off old-growth artifact. NB shape blew up
## to a boundary value in this exact taxon/equation across three separate
## contexts now (Rarefied/VVH pipelines' documented "unexplained bimodal
## abundance structure -- not fixable by family or prior" finding, and now
## old-growth's abundance model, which needed a regularizing shape prior +
## tighter sampler just to converge at all). Investigation was mid-way
## through a prior-sensitivity check (normal(0,20) vs normal(0,10) vs
## gamma(2,0.5)) when this exclusion decision came in -- moot now, not
## completed, no further action needed. Superseded fit checkpoints for
## noc_insc kept under Output/OldGrowth/Step1_results/checkpoints/ for the
## record but not used anywhere downstream.

og_plots <- pca_og %>% filter(Treatment2 == "old-growth forest") %>%
  rename(OG_MeanIndex1 = Rec_MeanIndex1, OG_DeltaIndex1 = Rec_DeltaIndex1)
stopifnot(nrow(og_plots) == 17)

og_data <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    inner_join(og_plots %>% select(Plot_ID, OG_MeanIndex1, OG_DeltaIndex1),
               by = "Plot_ID") %>%
    select(Plot_ID, OG_MeanIndex1, OG_DeltaIndex1, abundance, raw_rich) %>%
    mutate(group = taxon_name)
}, resp_data[taxa_in], taxa_in)

n_check <- map_dfr(taxa_in, function(tx) tibble(taxon = tx, n = nrow(og_data[[tx]])))
cat("=== n per taxon (expect 17 for all) ===\n")
print(as.data.frame(n_check))
stopifnot(all(n_check$n == 17))

# ---- Family carry-over from the recovery-only pipeline (04B) -----------
# Abundance: negbinomial for all taxa taken forward (g_birds/trmt's ZINB
# need doesn't apply -- both excluded here).
# Richness: poisson for ants/bats/bees/dbtl/f_birds/g_mmls/sbtl,
# negbinomial for moths (noc_insc/ll_art excluded here).

abund_family <- setNames(rep("negbinomial", length(taxa_in)), taxa_in)
rich_family  <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")
# moths richness: carried-over NB failed here (rhat 3.42, 17 divergences,
# shape posterior diverging to ~1e78 -- the NB->Poisson boundary case).
# At n=17, once abundance is conditioned on, there's no residual
# overdispersion left for NB's shape to explain, so shape is unidentified.
# Refit with Poisson: converged cleanly (rhat 1.0012, 0 divergences), and
# observed var(raw_rich)=281 sits well inside the Poisson posterior
# predictive variance interval (165-520) -- Poisson is not contradicted by
# the data. Superseded NB checkpoint kept as rich_moths_negbinomial_superseded.rds.

fam_fun <- function(name) switch(name, poisson = poisson(), negbinomial = negbinomial())

# ---- Checkpointing / helpers --------------------------------------------

out_dir  <- here("Output/OldGrowth/Step1_results")
ckpt_dir <- file.path(out_dir, "checkpoints")
screen_dir <- file.path(out_dir, "screening")
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(screen_dir, recursive = TRUE, showWarnings = FALSE)
ckpt_path <- function(...) file.path(ckpt_dir, paste0(paste(..., sep = "_"), ".rds"))

checkpoint <- function(path, expr) {
  if (file.exists(path)) { message("Checkpoint found, loading: ", path); return(readRDS(path)) }
  result <- expr
  saveRDS(result, path)
  result
}

safe_brm <- function(...) {
  tryCatch(brm(...), error = function(e) { message("FIT FAILED: ", conditionMessage(e)); NULL })
}

##############################################################################
## PART 1 -- FUNCTIONAL FORM SCREEN (loess only, no formal LOO test: n=17
## cannot support the 2*se_diff decisiveness rule meaningfully, so we do not
## pretend otherwise). Default to linear; only flag a predictor as
## nonlinear if the loess curve shows an unmistakable hump/saturation, to be
## noted as a caveat rather than fit as a quadratic term.
##############################################################################

og_long <- bind_rows(og_data)

plot_relationship <- function(yvar, ylab, xvar, xlab) {
  p <- ggplot(og_long, aes(x = .data[[xvar]], y = .data[[yvar]])) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", se = TRUE, span = 1.5) +
    facet_wrap(~ group, scales = "free") +
    labs(x = xlab, y = ylab, title = paste(ylab, "~", xlab, "(old-growth, n=17 per panel)")) +
    theme_bw(base_size = 9)
  fname <- paste0(gsub("[^a-zA-Z0-9]", "", yvar), "_vs_", gsub("[^a-zA-Z0-9]", "", xvar), ".png")
  ggsave(file.path(screen_dir, fname), p, width = 12, height = 9)
  fname
}

cat("\n=== Saving functional-form screening plots ===\n")
plot_relationship("abundance", "abundance", "OG_MeanIndex1", "OG_MeanIndex1")
plot_relationship("abundance", "abundance", "OG_DeltaIndex1", "OG_DeltaIndex1")
plot_relationship("raw_rich", "raw_rich", "OG_MeanIndex1", "OG_MeanIndex1")
plot_relationship("raw_rich", "raw_rich", "OG_DeltaIndex1", "OG_DeltaIndex1")
plot_relationship("raw_rich", "raw_rich", "abundance", "abundance")
cat("Screening plots saved to", screen_dir, "\n")

##############################################################################
## PART 2 -- BASELINE FITS (linear form, carried-over family) + pct_rank
## zero calibration check
##############################################################################

## noc_insc EXCLUDED as of 2026-09-07 (see taxa_in note above) -- the block
## below that used to special-case its abundance fit (NB + regularizing
## shape prior + tighter sampler, needed because plain NB's shape diverged
## to ~1e99 with the projected predictors) is removed since fit_abund is
## never called with "noc_insc" now. That investigation (including a
## prior-sensitivity check that was interrupted mid-run) is preserved in
## STATUS_TABLE.md and in the superseded checkpoints under
## Output/OldGrowth/Step1_results/checkpoints/, for the record only.

## moths abundance: with the reduced single-predictor formula (MeanIndex1
## only), plain NB's shape parameter diverged to a boundary value (rhat
## 1.60, 3 divergences, 997/4000 max-treedepth hits, shape range up to
## 2.3e42) -- the same NB-shape-blowup pattern as noc_insc's abundance
## model in the earlier full-predictor version, and moths' own richness
## model even earlier still. var/mean ratio = 58.7 (genuine overdispersion,
## rules out Poisson). Fixed the same way as noc_insc: regularizing prior
## (normal(0,20), lb=0) on shape + tighter sampler (adapt_delta=0.999,
## max_treedepth=15, iter=6000/warmup=3000). Converges genuinely (rhat
## 1.0011, 0 divergences, 0 max-treedepth hits, ESS 6700-7500), shape
## well-identified (median 3.57, 95% CI [1.76,6.55]), and the
## posterior-predictive variance check passes (observed 15378 contained in
## [6044, 79354]) -- both standards met, not just convergence. Superseded
## plain-NB checkpoint kept as abund_moths_negbinomial_superseded.rds.
moths_shape_prior <- prior(normal(0, 20), class = "shape", lb = 0)

fit_abund <- function(taxon_name) {
  fam <- fam_fun(abund_family[[taxon_name]])
  if (taxon_name == "moths") {
    return(checkpoint(ckpt_path("abund", taxon_name, "negbinomial_regprior"),
               safe_brm(bf(abundance ~ scale(OG_MeanIndex1), family = fam),
                        data = og_data[[taxon_name]], prior = moths_shape_prior,
                        cores = 4, chains = 4, iter = 6000, warmup = 3000,
                        control = list(adapt_delta = 0.999, max_treedepth = 15),
                        save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)))
  }
  checkpoint(ckpt_path("abund", taxon_name, abund_family[[taxon_name]]),
             safe_brm(bf(abundance ~ scale(OG_MeanIndex1), family = fam),
                      data = og_data[[taxon_name]], cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE),
                      refresh = 0, silent = 2))
}

## Mediator functional form (abundance -> richness): loess screen
## (Output/OldGrowth/Step1_results/screening/rawrich_vs_abundance.png,
## per-taxon detail in screening/mediator_individual/) showed a saturating
## (diminishing-returns) curve on the RAW abundance scale for several taxa,
## unlike the Mean/DeltaIndex1 screens where any curvature was tail-noise
## inside wide, zero-crossing CI bands. log(abundance+1) fixes this where
## the curve genuinely straightens out on the log scale (no added
## parameter, so it doesn't hit the "n=17 can't support extra curvature
## parameters" problem that rules out quadratic terms) -- but user review of
## the individual raw-vs-log plots caught that this doesn't hold uniformly:
## - g_mmls, moths, noc_insc: log confirmed (see STATUS_TABLE.md for
##   per-taxon confidence -- moths clean, g_mmls solid but small integer
##   richness range (0-8), noc_insc ambiguous/single-point-driven rather
##   than a clean diagnostic finding, kept as the reasonable default anyway)
## - bats: log REJECTED after review -- the log-scale curve still bends
##   downward at the high end (same hump shape as dbtl/sbtl), just
##   compressed on the x-axis. log does not linearize a hump, so bats stays
##   on raw abundance and is flagged as an unfixed hump, same as dbtl/sbtl,
##   rather than forced into a transform that doesn't resolve the curvature.
## dbtl, sbtl: genuine hump, not fixable by log; flagged as a limitation
## rather than fit as a quadratic (n=17 power concern). ants/bees/f_birds:
## linear-ish/ambiguous -- left on raw abundance, default-to-linear rule.
rich_mediator_log <- c("g_mmls", "moths")   # noc_insc excluded, see taxa_in note above

fit_rich <- function(taxon_name) {
  fam <- fam_fun(rich_family[[taxon_name]])
  med_term <- if (taxon_name %in% rich_mediator_log) "scale(log(abundance + 1))" else "scale(abundance)"
  med_tag  <- if (taxon_name %in% rich_mediator_log) "logmediator" else rich_family[[taxon_name]]
  form <- as.formula(paste("raw_rich ~ scale(OG_DeltaIndex1) +", med_term))
  checkpoint(ckpt_path("rich", taxon_name, med_tag),
             safe_brm(bf(form, family = fam),
                      data = og_data[[taxon_name]], cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE),
                      refresh = 0, silent = 2))
}

cat("\n=== Fitting abundance models (", length(taxa_in), " taxa) ===\n")
abund_fits <- setNames(lapply(taxa_in, fit_abund), taxa_in)

cat("\n=== Fitting richness models (", length(taxa_in), " taxa) ===\n")
rich_fits <- setNames(lapply(taxa_in, fit_rich), taxa_in)

check_zero_fit <- function(fit, data, response_col) {
  if (is.null(fit)) return(tibble(obs_zero_pct = NA, rep_zero_pct_mean = NA, pct_rank = NA))
  yrep  <- posterior_predict(fit)
  y_obs <- data[[response_col]]
  rep_zero_pct <- apply(yrep, 1, function(x) mean(x == 0))
  tibble(
    obs_zero_pct      = mean(y_obs == 0),
    rep_zero_pct_mean = mean(rep_zero_pct),
    pct_rank          = mean(rep_zero_pct < mean(y_obs == 0))
  )
}
# pct_rank near 0.5 -> family already handles the zeros, no flag needed
# pct_rank near 0/1 -> model badly miscalibrated on zero-generation, flag it

cat("\n=== pct_rank calibration check: abundance ===\n")
abund_calib <- map_dfr(taxa_in, function(tx) {
  bind_cols(taxon = tx, check_zero_fit(abund_fits[[tx]], og_data[[tx]], "abundance"))
})
print(as.data.frame(abund_calib))

cat("\n=== pct_rank calibration check: richness ===\n")
rich_calib <- map_dfr(taxa_in, function(tx) {
  bind_cols(taxon = tx, check_zero_fit(rich_fits[[tx]], og_data[[tx]], "raw_rich"))
})
print(as.data.frame(rich_calib))

# rhat / divergence convergence summary, since n=17 models can be fragile
conv_summary <- function(fits, eq_name) {
  map_dfr(names(fits), function(tx) {
    f <- fits[[tx]]
    if (is.null(f)) return(tibble(equation = eq_name, taxon = tx, rhat_max = NA, divergences = NA))
    np <- nuts_params(f)
    tibble(equation = eq_name, taxon = tx,
           rhat_max = max(rhat(f), na.rm = TRUE),
           divergences = sum(np$Value[np$Parameter == "divergent__"]))
  })
}
convergence <- bind_rows(conv_summary(abund_fits, "abundance"), conv_summary(rich_fits, "richness"))
cat("\n=== Convergence summary ===\n")
print(as.data.frame(convergence))

# ---- Save everything ------------------------------------------------------

saveRDS(og_data, file.path(out_dir, "og_data.rds"))
saveRDS(abund_calib, file.path(out_dir, "abund_calibration.rds"))
saveRDS(rich_calib, file.path(out_dir, "rich_calibration.rds"))
saveRDS(convergence, file.path(out_dir, "convergence_summary.rds"))

cat("\n\n#####################################################\n")
cat("OLD-GROWTH STEP 1 (data build + form screen + family calibration) COMPLETE.\n")
cat("#####################################################\n")
