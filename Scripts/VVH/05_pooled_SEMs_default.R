#############################################################
## VVH pipeline -- Step 3, Stage 3: Pooled model, DEFAULT PRIORS
##
## REFIT (13-taxon set, 2026-08-26): noc_insc is now EXCLUDED from the
## pooled (taxon-stacked) models only -- per-taxon SEMs for noc_insc (and
## every other taxon) are unaffected, unchanged, not refit. User decision,
## applies identically to VVH and the Rarefied-richness pipeline. Old
## 14-taxon pooled checkpoints archived as *_14taxa_nocinsc_superseded.rds
## (not patched -- refit clean since the taxon-stacked dataframe changed).
##
## Prior history: ants is no longer a placeholder (recomputed from
## dead-wood emergence subset) and trmt was added as a 14th taxon -- both
## already included before this noc_insc exclusion (the still-earlier
## 12-taxon, ants-excluded fits are archived as *_12taxa_noants_
## superseded.rds).
##
## Pools abundance + richness across 13 taxa (noc_insc excluded), as two
## separate
## single-equation models. VVH-mean/VVH-delta are plot-level, not
## taxon-varying, so they are NOT part of the pooled hierarchical model
## here -- they enter only as given predictors of abundance/richness, and
## are handled separately by 11_pooled_structural_paths.R's plot-level
## fit.
##
## CORRECTION (2026-08-26): this header previously claimed that omitting
## VVH-mean/VVH-delta from the pooled model "matches the PCA-based
## pipeline's precedent exactly." That is not accurate -- checked
## directly against the line-by-line pooled-model deviation audit in
## Output/Rarefied/STATUS_TABLE.md. The main PCA-based pipeline
## (11B_pooled_full_outputs_rec.R) actually fits ONE JOINT 4-equation
## model per prior regime (MeanIndex1 + DeltaIndex1 + abundance +
## richness, architecturally combined via set_rescor(FALSE)), then
## separately measures a pseudo-replication SE-deflation problem
## (~sqrt(12), confirmed against a dedicated plot-level-only fit) and
## reports MeanIndex1/DeltaIndex1 coefficients from that plot-level fit
## specifically because of it -- a narrow, quantified, documented call,
## not an architectural omission. This script never fits the joint
## 4-equation version at all; it goes straight to two separate
## single-equation models plus a plot-level-only fit. The RESULT is
## similar (both report structural paths from a plot-level fit), but the
## METHOD differs, and the claim of exact precedent-matching was false.
## Not changed here pending the user's call on whether to redo this as a
## true joint fit (see STATUS_TABLE.md's "VVH pooled-model architecture"
## open item) -- comment corrected to state what this script actually
## does.
##
## Pooled family: negbinomial for both abundance and richness, with a
## taxon-varying shape ~ (1|group). This lets the hierarchical shape
## term absorb the real Poisson-vs-NB heterogeneity across taxa (some
## taxa genuinely Poisson, some NB) within one shared family -- large
## per-taxon shape ~ Poisson-like, small shape ~ overdispersed. Matches
## PCA-pipeline precedent. NOTE: this is a known simplification for
## zero-inflated taxa (g_birds previously, now also trmt at 64% zero
## abundance) -- the pooled model does not add zero-inflation on top,
## matching how g_birds was already handled in the prior 12-taxon pooled
## fit (individually ZI, pooled as plain NB). Flagging trmt specifically
## as worth a closer look at pooled PPC/diagnostics given its more
## extreme zero-inflation than g_birds had.
##
## Mediator: log(abundance+1), scaled PER TAXON GROUP (raw abundance
## magnitudes vary hugely by taxon, e.g. noc_insc ~47000 vs g_birds ~2).
## Applied uniformly across all 13 taxa in the pooled model even though
## per-taxon Stage 1-2 SEMs used a mix of log/linear -- a pooled model
## needs one shared transformed predictor for the random slope to be
## comparable across groups. Matches PCA-pipeline precedent.
##
## Random slopes: UNCORRELATED (||) across taxa -- carried over per the
## task's explicit instruction (now 13 groups after the noc_insc
## exclusion, still non-identifiable if correlated). Sanity check RE-RUN
## below at the new 13-taxon count, not assumed to carry over unchanged.
##
## Zero-inflation: previously an ASSUMED simplification, never formally
## tested in this pipeline (unlike the main PCA-based pipeline's
## 11B_pooled_full_outputs_rec.R, which tested zi ~ (1|group) via LOO and
## found it non-decisive, ratio 1.52). Since g_birds and trmt -- both
## genuinely zero-inflated at the per-taxon level -- remain in this
## 13-taxon pooled set, this is a live question here, not a formality.
## Formally tested below for the first time, at the new 13-taxon count.
##
## Sampler settings (adapt_delta=0.99, max_treedepth=12) are a STARTING
## POINT per the task, not assumed sufficient -- checking diagnostics
## below and adjusting if needed.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA ---------------------------------------------------------------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))
exp_data <- exp_data %>% left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

# 13-taxon set -- noc_insc EXCLUDED from the pooled stack (2026-08-26 user
# decision; per-taxon noc_insc fits elsewhere are untouched). Dropped from
# resp_data BEFORE the Map() below, so it never enters data_pooled at all
# -- not just excluded from interpretation downstream.
resp_data[["noc_insc"]] <- NULL

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data, names(resp_data))

cat("=== Taxa included in pooled model ===\n", paste(names(data_rec), collapse=", "), "\n")
cat("N taxa:", length(data_rec), "(expect 13, noc_insc excluded)\n")
stopifnot(!"noc_insc" %in% names(data_rec))

data_rec_long <- bind_rows(data_rec)

data_pooled <- data_rec_long %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s   = as.numeric(scale(R_RegTime)),
    mean_vvh_s  = as.numeric(scale(mean_vvh)),
    delta_vvh_s = as.numeric(scale(delta_vvh))
  )

# Explicit record of exactly what changed with the noc_insc exclusion
# (user's item 2): group count and row count, verified directly on the
# final data_pooled frame, not inferred from the taxa list above.
cat("=== data_pooled: n_distinct(group) =", dplyr::n_distinct(data_pooled$group),
    "| nrow =", nrow(data_pooled), "(expect 13 groups, noc_insc excluded) ===\n")
stopifnot(dplyr::n_distinct(data_pooled$group) == 13, !"noc_insc" %in% unique(data_pooled$group))

cat("=== per-group log_abund_s sanity check (mean~0, sd~1 within group) ===\n")
print(as.data.frame(data_pooled %>% group_by(group) %>%
                       summarise(mean_la = mean(log_abund_s), sd_la = sd(log_abund_s))))

# ---- Checkpointing --------------------------------------------------------

out_dir  <- here("Output/VVH/Step3_results")
ckpt_dir <- here("Output/VVH/Step3_results/checkpoints")
ckpt_path <- function(...) file.path(ckpt_dir, paste0(paste(..., sep = "_"), ".rds"))

checkpoint <- function(path, expr) {
  if (file.exists(path)) {
    message("Checkpoint found, loading: ", path)
    return(readRDS(path))
  }
  result <- expr
  saveRDS(result, path)
  result
}

#############################################################
## SANITY CHECK -- correlated vs uncorrelated random slopes
## Cheap exploratory run (short chains) on the richness equation only,
## just to confirm the carried-over `||` decision still holds for VVH
## predictors before committing full compute to the uncorrelated model.
#############################################################

fit_cor_test <- checkpoint(ckpt_path("S3", "cortest"), {
  gc()
  brm(
    bf(raw_rich ~ RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s | group),
       family = negbinomial()),
    data = data_pooled,
    cores = 4, chains = 4, iter = 1000, warmup = 500,
    control = list(adapt_delta = 0.9)
  )
})

cat("\n=== Correlated-slopes sanity check ===\n")
cat("Rhat max:", max(rhat(fit_cor_test), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_cor_test)$Value[nuts_params(fit_cor_test)$Parameter == "divergent__"]), "\n")
cor_summary <- summary(fit_cor_test)$random$group
cat("Random-effect correlation CIs (span close to +-1 => non-identifiable, confirms `||`):\n")
print(cor_summary)
saveRDS(cor_summary, file.path(out_dir, "Stage3_cortest_summary.rds"))
rm(fit_cor_test); gc()

#############################################################
## NEW CHECK -- zero-inflation, formally tested for the first time in
## this pipeline (item 4). Previously an assumed simplification here; the
## main pipeline's 11B tested it formally (zi ~ (1|group), non-decisive,
## ratio 1.52) and that precedent is now applied here too, at the new
## 13-taxon count, since g_birds and trmt (both genuinely zero-inflated
## per-taxon) remain in this pooled set. Moderate iteration count
## (2000/1000) -- a decisiveness check, not a final-numbers fit.
#############################################################

fit_zi_test <- checkpoint(ckpt_path("S3", "zitest"), {
  gc()
  brm(
    bf(abundance ~ RegTime_s + mean_vvh_s + delta_vvh_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s || group),
       shape ~ (1 | group),
       zi ~ (1 | group),
       family = zero_inflated_negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 2000, warmup = 1000,
    control = list(adapt_delta = 0.95, max_treedepth = 12)
  )
})

fit_nozi_test <- checkpoint(ckpt_path("S3", "nozitest"), {
  gc()
  brm(
    bf(abundance ~ RegTime_s + mean_vvh_s + delta_vvh_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 2000, warmup = 1000,
    control = list(adapt_delta = 0.95, max_treedepth = 12)
  )
})

cat("\n=== Zero-inflation test: NB vs ZI-NB, 13-taxon pooled abundance ===\n")
cat("NB Rhat max:", max(rhat(fit_nozi_test), na.rm = TRUE),
    "| ZI-NB Rhat max:", max(rhat(fit_zi_test), na.rm = TRUE), "\n")

# BUG FIX (found on first run, 2026-09-04, and confirmed with a standalone
# diagnostic after a second run failed identically even with plain PSIS-
# LOO): moment_match=TRUE crashed with "Error: All inputs should have
# class 'loo'." The diagnostic isolated this to loo_compare() ITSELF --
# not moment matching, not a malformed loo object. Two independent plain
# loo() calls both returned correctly-classed objects
# (class = c("psis_loo","importance_sampling_loo","loo")), confirmed via
# inherits(), and loo_compare() STILL failed on them with the identical
# error. This points to an S3 method-dispatch conflict in this
# environment (likely brms and loo both exporting a "loo_compare" generic,
# with resolution landing on a stricter/default method rather than
# loo:::loo_compare.loo), not a data or model problem. Bypassing
# loo_compare()'s dispatch entirely: compute elpd_diff/se_diff manually
# from the two loo objects' own $pointwise matrices, which is exactly what
# loo_compare() does internally -- same result, no dependency on the
# broken dispatch.
loo_nozi <- loo(fit_nozi_test)
loo_zi   <- loo(fit_zi_test)
pointwise_diff <- loo_zi$pointwise[, "elpd_loo"] - loo_nozi$pointwise[, "elpd_loo"]
elpd_diff <- sum(pointwise_diff)
se_diff   <- sqrt(length(pointwise_diff) * stats::var(pointwise_diff))
cat("Manual elpd_diff (ZI-NB minus NB):", elpd_diff, "| se_diff:", se_diff, "\n")
zi_ratio <- abs(elpd_diff) / se_diff
zi_decisive <- zi_ratio > 2
cat(sprintf("elpd_diff=%.2f, se_diff=%.2f, ratio=%.2f, decisive=%s\n",
            elpd_diff, se_diff, zi_ratio, zi_decisive))
cat(if (zi_decisive) "DECISIVE -- best model wins.\n" else "NON-DECISIVE -- keep simpler (NB, no zero-inflation), consistent with 11B's precedent rule.\n")
saveRDS(list(elpd_diff = elpd_diff, se_diff = se_diff, ratio = zi_ratio, decisive = zi_decisive),
        file.path(out_dir, "Stage3_zitest_summary.rds"))
rm(fit_zi_test, fit_nozi_test, loo_nozi, loo_zi); gc()

#############################################################
## POOLED ABUNDANCE MODEL, default priors
#############################################################

fit_pooled_abund <- checkpoint(ckpt_path("S3", "abund"), {
  gc()
  brm(
    bf(abundance ~ RegTime_s + mean_vvh_s + delta_vvh_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled ABUNDANCE model (default priors) convergence ===\n")
cat("Rhat max:", max(rhat(fit_pooled_abund), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund), na.rm = TRUE), "\n")
n_treedepth <- sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth, "\n")

#############################################################
## POOLED RICHNESS MODEL, default priors
#############################################################

fit_pooled_rich <- checkpoint(ckpt_path("S3", "rich"), {
  gc()
  brm(
    bf(raw_rich ~ RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled RICHNESS model (default priors) convergence ===\n")
cat("Rhat max:", max(rhat(fit_pooled_rich), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SUMMARY -------------------------------------------------------------

stage3_summary <- tibble(
  model = c("abundance", "richness"),
  rhat_max = c(max(rhat(fit_pooled_abund), na.rm = TRUE), max(rhat(fit_pooled_rich), na.rm = TRUE)),
  divergences = c(sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]),
                   sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"])),
  min_neff_ratio = c(min(neff_ratio(fit_pooled_abund), na.rm = TRUE), min(neff_ratio(fit_pooled_rich), na.rm = TRUE)),
  n_max_treedepth = c(n_treedepth, n_treedepth_r)
)
cat("\n\n=====================================================\n")
cat("STAGE 3 COMPLETE (pooled, default priors) -- convergence summary:\n")
print(as.data.frame(stage3_summary))
cat("=====================================================\n")
saveRDS(stage3_summary, file.path(out_dir, "Stage3_convergence_summary.rds"))
