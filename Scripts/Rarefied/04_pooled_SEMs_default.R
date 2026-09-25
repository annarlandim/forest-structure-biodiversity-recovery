#############################################################
## Rarefied-richness robustness rerun -- Step 3, Stage 1: Pooled model,
## DEFAULT PRIORS
##
## Pools abundance + richness across 11 included taxa (trmt and g_birds
## excluded -- see Output/Rarefied/STATUS_TABLE.md "Review decisions":
## rarefied richness collapses both to a near-binary quantity that no
## tested continuous family can represent, confirmed via a decisive
## posterior-predictive check for each; ALSO noc_insc, per a separate,
## later user decision below).
##
## REFIT (11-taxon set, 2026-08-26): noc_insc is now EXCLUDED from the
## pooled (taxon-stacked) models only -- per-taxon SEMs for noc_insc are
## unaffected, unchanged, not refit. Applies identically to VVH's pooled
## models (see Scripts/VVH/05_pooled_SEMs_default.R's header for the same
## decision and its full rationale there). Old 12-taxon pooled checkpoints
## archived as *_12taxa_nocinsc_superseded.rds.
##
## Random slopes: previously "uncorrelated (||), carried over from VVH/
## PCA precedent" WITHOUT an independent test on this pipeline's own data
## -- never actually checked for Rarefied's predictor set before. Formally
## tested below for the first time, at the new 11-taxon count (same
## methodology as VVH's 05_pooled_SEMs_default.R sanity check).
##
## Zero-inflation: does NOT apply to this pipeline's pooled models --
## abundance is uniformly negbinomial (no ZI taxa remain in the 11-taxon
## set; g_birds/trmt, the only ZI-abundance taxa, are already excluded for
## the richness-representability reason above) and richness is continuous
## (skew_normal/gaussian, no zero-inflated-continuous concept applies).
## Noting this explicitly per instruction to check and report rather than
## silently skip, not because a test was run and found non-applicable.
##
## MeanIndex1/DeltaIndex1 are plot-level, not taxon-varying -- matching
## the VVH and PCA-based pipelines' precedent exactly, they are NOT part
## of the pooled hierarchical model, only the per-taxon SEMs (Step 2).
## Structural-path reporting (R_RegTime -> MeanIndex1/DeltaIndex1) will
## use a plot-level-only fit at the outputs stage (Step 6), same
## provisional-fit workaround as VVH/PCA pipelines for the identical
## pseudo-replication reason.
##
## POOLED ABUNDANCE FAMILY: negbinomial for all 12 (matches main pipeline
## -- g_birds was the only ZI-abundance taxon and it's excluded here), no
## group-varying complication beyond the standard shape ~ (1|group).
##
## POOLED RICHNESS FAMILY: this is the one real adaptation from the VVH/
## PCA precedent. rr_rich_mn is continuous, so there is no negbinomial-
## style single dispersion parameter to let absorb cross-taxon
## heterogeneity. Among the 12 included taxa, Step 1 found 8 taxa
## decisively/best gaussian and 4 decisively skew_normal (ants, dbtl,
## ll_art, moths). skew_normal nests gaussian at alpha = 0, so using
## skew_normal() UNIFORMLY with BOTH sigma ~ (1|group) (taxa have hugely
## different rr_rich_mn scales -- e.g. ants spans 0-3.45, others are
## mostly 0-2) AND alpha ~ (1|group) (lets skewness vary, so
## gaussian-like taxa can have alpha near 0 and skewed taxa can have
## alpha far from 0 within one shared family) is the direct analog of
## VVH's "one family, let shape ~ (1|group) absorb Poisson-vs-NB
## heterogeneity" approach -- extended to two group-varying dpars because
## a location-scale-shape family separates what negbinomial's single
## shape parameter conflated. Same exponential(2) regularizing prior
## convention on both group-level SDs. If this proves poorly identified
## (plausible -- alpha already showed wide per-taxon CIs in Step 1),
## the fallback is to drop alpha ~ (1|group) and use one shared alpha.
##
## Mediator: log(abundance+1), scaled PER TAXON GROUP, applied uniformly
## across all 11 taxa in the pooled model even though per-taxon SEMs used
## a mix of log/linear (ants, bees, sbtl were linear) -- matches VVH/PCA
## precedent: a pooled model needs one shared transformed predictor for
## the random slope to be comparable across groups.
##
## Random slopes: UNCORRELATED (||) across taxa -- see the new formal
## test above (was previously just carried over from VVH/PCA precedent).
##
## Sampler settings (adapt_delta=0.99, max_treedepth=12) are STARTING
## POINTS per the task, not assumed sufficient -- checking diagnostics
## below and escalating if needed (Step 2's horseshoe stage already
## needed 0.99 uniformly, so starting there directly rather than at 0.8).
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical construction to Steps 1-2, all 14 taxa loaded then
# trmt/g_birds/noc_insc dropped for the pooled stack) ------------------------

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

resp_data$noc_insc <- resp_data$noc_insc %>%
  mutate(across(c(abundance, raw_rich, rr_rich_mn, rr_rich_sd),
                ~ if_else(plot %in% c("CR09", "PR29"), NA_real_, .)))

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(pca_ind_rec %>% select(-R_RegTime), by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime,
           MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
              by = "Plot_ID") %>%
    filter(!is.na(MeanIndex1))
}, resp_data, names(resp_data))

data_rec$noc_insc <- data_rec$noc_insc %>% filter(!is.na(abundance))

# trmt/g_birds excluded per the richness-representability finding (Step 1
# review); noc_insc excluded per the separate 2026-08-26 user decision --
# dropped from data_rec BEFORE the stack, not just excluded downstream.
excluded_taxa <- c("trmt", "g_birds", "noc_insc")
data_rec <- data_rec[!names(data_rec) %in% excluded_taxa]

cat("=== Taxa included in pooled model ===\n", paste(names(data_rec), collapse=", "), "\n")
cat("N taxa:", length(data_rec), "(expect 11, noc_insc now also excluded)\n")
stopifnot(!"noc_insc" %in% names(data_rec))

data_rec_long <- bind_rows(data_rec)

data_pooled <- data_rec_long %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s     = as.numeric(scale(R_RegTime)),
    MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(DeltaIndex1))
  )

# Explicit record of exactly what changed (user's item 2): group count and
# row count, verified directly on the final data_pooled frame.
cat("=== data_pooled: n_distinct(group) =", dplyr::n_distinct(data_pooled$group),
    "| nrow =", nrow(data_pooled), "(expect 11 groups, noc_insc excluded) ===\n")
stopifnot(dplyr::n_distinct(data_pooled$group) == 11, !"noc_insc" %in% unique(data_pooled$group))

cat("=== per-group log_abund_s sanity check (mean~0, sd~1 within group) ===\n")
print(as.data.frame(data_pooled %>% group_by(group) %>%
                       summarise(mean_la = mean(log_abund_s), sd_la = sd(log_abund_s))))

# ---- Checkpointing --------------------------------------------------------

out_dir  <- here("Output/Rarefied/Step3_results")
ckpt_dir <- here("Output/Rarefied/Step3_results/checkpoints")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)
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
## NEW CHECK -- correlated vs uncorrelated random slopes (item 4). Never
## formally tested for this pipeline before (the `||` choice was carried
## over from VVH/PCA precedent without an independent check on Rarefied's
## own predictor set). Tested here on the richness equation (most random-
## slope terms: RegTime_s, MeanIndex1_s, DeltaIndex1_s, log_abund_s),
## same skew_normal family and cheap short-chain approach as VVH's
## analogous sanity check (05_pooled_SEMs_default.R).
#############################################################

fit_cor_test <- checkpoint(ckpt_path("S3", "cortest"), {
  gc()
  brm(
    bf(rr_rich_mn ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
         (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s | group),
       sigma ~ (1 | group),
       alpha ~ (1 | group),
       family = skew_normal()),
    data = data_pooled,
    cores = 4, chains = 4, iter = 1000, warmup = 500,
    control = list(adapt_delta = 0.9)
  )
})

cat("\n=== Correlated-slopes sanity check (richness, 11-taxon) ===\n")
cat("Rhat max:", max(brms::rhat(fit_cor_test), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_cor_test)$Value[nuts_params(fit_cor_test)$Parameter == "divergent__"]), "\n")
cor_summary <- summary(fit_cor_test)$random$group
cat("Random-effect correlation CIs (span close to +-1 => non-identifiable, confirms `||`):\n")
print(cor_summary)
saveRDS(cor_summary, file.path(out_dir, "Stage1_cortest_summary.rds"))
rm(fit_cor_test); gc()

#############################################################
## POOLED ABUNDANCE MODEL, default priors
#############################################################

fit_pooled_abund <- checkpoint(ckpt_path("S3", "abund"), {
  gc()
  brm(
    bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
         (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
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
cat("Rhat max:", max(brms::rhat(fit_pooled_abund), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund), na.rm = TRUE), "\n")
n_treedepth <- sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth, "\n")

#############################################################
## POOLED RICHNESS MODEL, default priors -- skew_normal, sigma AND alpha
## both group-varying (see header for rationale)
#############################################################

fit_pooled_rich <- checkpoint(ckpt_path("S3", "rich"), {
  gc()
  brm(
    bf(rr_rich_mn ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
         (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
       sigma ~ (1 | group),
       alpha ~ (1 | group),
       family = skew_normal()),
    data = data_pooled,
    prior = c(prior(exponential(2), class = "sd", dpar = "sigma"),
              prior(exponential(2), class = "sd", dpar = "alpha")),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled RICHNESS model (default priors) convergence ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_rich), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SUMMARY -------------------------------------------------------------

stage3_summary <- tibble(
  model = c("abundance", "richness"),
  rhat_max = c(max(brms::rhat(fit_pooled_abund), na.rm = TRUE), max(brms::rhat(fit_pooled_rich), na.rm = TRUE)),
  divergences = c(sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]),
                   sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"])),
  min_neff_ratio = c(min(neff_ratio(fit_pooled_abund), na.rm = TRUE), min(neff_ratio(fit_pooled_rich), na.rm = TRUE)),
  n_max_treedepth = c(n_treedepth, n_treedepth_r)
)
cat("\n\n=====================================================\n")
cat("STAGE 1 (pooled, default priors) COMPLETE -- convergence summary:\n")
print(as.data.frame(stage3_summary))
cat("=====================================================\n")
saveRDS(stage3_summary, file.path(out_dir, "Stage1_convergence_summary.rds"))
