#############################################################
## Rarefied-richness robustness rerun -- Step 2: Full per-taxon SEMs,
## DEFAULT PRIORS
##
## Joint MeanIndex1 + DeltaIndex1 + abundance + richness equations per
## taxon, set_rescor(FALSE). Richness response is rr_rich_mn (continuous
## rarefaction bootstrap mean) instead of raw_rich -- this is the one
## deliberate change from the main PCA pipeline. Everything else (mean/
## delta equations, abundance equation+family, mediator functional form)
## is HELD FIXED at the main pipeline's settled forms, pulled from the
## executable formulas in Scripts/05B_full_SEMs_rec.R -- see
## Output/Rarefied/STATUS_TABLE.md "Review decisions" for the full
## reasoning (this is a robustness check meant to isolate the effect of
## the richness metric, so nothing else should move).
##
## trmt is EXCLUDED from this script (and this entire robustness check):
## rarefaction collapses its richness to a near-binary quantity (64.4%
## exact 0, 29% exact 1) that no tested continuous family can represent
## coherently (16.6% of posterior draws negative, 86.7% of observations
## with a 95% CI crossing zero, no real discrimination between the 0 and
## 1 rows). trmt remains fully in the main analysis under its raw-count
## ZI-Poisson family, where its zero-heavy structure is handled properly.
## See STATUS_TABLE.md for the full diagnostic.
##
## CONFIRMED CONFIG (Step 1, this pipeline):
##
## RICHNESS family : gaussian    - bats, bees, sbtl, frogs, f_birds,
##                                  g_mmls, noc_insc, sdlngs
##                    skew_normal - ants, dbtl, g_birds, ll_art, moths
##
## STRUCTURAL PREDICTORS: linear for ALL taxa, all three predictors
##   (R_RegTime, MeanIndex1, DeltaIndex1). No curvature survived.
##
## ABUNDANCE MEDIATOR in the richness equation (HELD FIXED from 05B):
##   log(abundance+1) : bats, dbtl, frogs, f_birds, ll_art, moths,
##                       g_mmls, sdlngs, noc_insc
##   linear            : ants, bees, sbtl
##   quadratic log      : g_birds (already the settled main-pipeline form)
##
## g_birds carries the pre-existing low-confidence caveat (~64% zero
## rr_rich_mn; boundary diagnostic put it closer to trmt's problem than
## to ants', though with more real discrimination than trmt -- see
## STATUS_TABLE.md). Not excluded, but flagged for a harder look once
## its pp_checks land here.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)
library(purrr)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Step 1) --------------------------------------------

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

# ---- Checkpointing / helpers -----------------------------------------------

out_dir  <- here("Output/Rarefied/Step2_results")
ckpt_dir <- here("Output/Rarefied/Step2_results/checkpoints")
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

diagnose <- function(fit, taxon) {
  if (is.null(fit)) {
    return(tibble(taxon = taxon, rhat_max = NA, divergences = NA, min_neff_ratio = NA, fit_ok = FALSE))
  }
  tibble(
    taxon = taxon,
    rhat_max = max(brms::rhat(fit), na.rm = TRUE),
    divergences = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]),
    min_neff_ratio = min(neff_ratio(fit), na.rm = TRUE),
    fit_ok = TRUE
  )
}

# =============================================================
# SHARED EQUATIONS (identical across all taxa, carried over from 05B)
# =============================================================

bf_mean  <- bf(MeanIndex1  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime),       family = gaussian())

# =============================================================
# STAGE 1 -- Per-taxon full SEMs, DEFAULT PRIORS (13 taxa, trmt excluded)
# =============================================================

stage1_diag <- list()

## ants -- NB / skew_normal, linear mediator -----------------------------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_ants  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = skew_normal())
fit_sem_ants <- checkpoint(ckpt_path("S1", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$ants <- diagnose(fit_sem_ants, "ants")
rm(fit_sem_ants); gc()

## bats -- NB / gaussian, LOG mediator ------------------------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_bats  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = gaussian())
fit_sem_bats <- checkpoint(ckpt_path("S1", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$bats <- diagnose(fit_sem_bats, "bats")
rm(fit_sem_bats); gc()

## bees -- NB / gaussian, linear mediator ---------------------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_bees  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_sem_bees <- checkpoint(ckpt_path("S1", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$bees <- diagnose(fit_sem_bees, "bees")
rm(fit_sem_bees); gc()

## dbtl -- NB / skew_normal, LOG mediator ---------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_dbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = skew_normal())
fit_sem_dbtl <- checkpoint(ckpt_path("S1", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$dbtl <- diagnose(fit_sem_dbtl, "dbtl")
rm(fit_sem_dbtl); gc()

## sbtl -- NB / gaussian, linear mediator ---------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_sbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_sem_sbtl <- checkpoint(ckpt_path("S1", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$sbtl <- diagnose(fit_sem_sbtl, "sbtl")
rm(fit_sem_sbtl); gc()

## frogs -- NB / gaussian, LOG mediator (n = 30) --------------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_frogs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_sem_frogs <- checkpoint(ckpt_path("S1", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$frogs <- diagnose(fit_sem_frogs, "frogs")
rm(fit_sem_frogs); gc()

## ll_art -- NB / skew_normal, LOG mediator (n = 22, thin) ----------------
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_llart  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_sem_llart <- checkpoint(ckpt_path("S1", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$llart <- diagnose(fit_sem_llart, "llart")
rm(fit_sem_llart); gc()

## moths -- NB / skew_normal, LOG mediator --------------------------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_moths  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_sem_moths <- checkpoint(ckpt_path("S1", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$moths <- diagnose(fit_sem_moths, "moths")
rm(fit_sem_moths); gc()

## f_birds -- NB / gaussian, LOG mediator ---------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
bf_rich_fbirds  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_sem_fbirds <- checkpoint(ckpt_path("S1", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$fbirds <- diagnose(fit_sem_fbirds, "fbirds")
rm(fit_sem_fbirds); gc()

## g_birds -- ZI-NB / skew_normal, QUADRATIC LOG mediator (caveat: see -----
## header + STATUS_TABLE.md; ~64% zero rr_rich_mn, watch pp_check closely)
bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2),
                      family = skew_normal())
fit_sem_gbirds <- checkpoint(ckpt_path("S1", "gbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
      data = data_rec$g_birds, cores = 4, chains = 4,
      control = list(adapt_delta = 0.95),
      save_pars = save_pars(all = TRUE))
})
stage1_diag$gbirds <- diagnose(fit_sem_gbirds, "gbirds")

## g_birds zero-boundary check on the ACTUAL full-SEM fit (not just the
## Step 1 base-formula fit) -- flagged in STATUS_TABLE.md review decisions
## as needing a harder look once this fit landed.
if (!is.null(fit_sem_gbirds)) {
  # fit$data keeps the ORIGINAL column name (underscores intact); only the
  # internal parameter/resp identifier gets underscores stripped by brms
  # (documented trap from the VVH pipeline -- resp_data_col() bug fix in
  # 12_full_outputs.R/13_simp_outputs.R). Don't repeat it here.
  y_obs_gb <- fit_sem_gbirds$data$rr_rich_mn
  yrep_gb  <- posterior_predict(fit_sem_gbirds, resp = "rrrichmn")
  fitted_mean_gb <- colMeans(yrep_gb)
  gbirds_boundary_check <- tibble(
    taxon = "g_birds", stage = "Stage1_full_SEM",
    pct_zero = round(100 * mean(y_obs_gb == 0), 1),
    pct_draws_negative = round(100 * mean(yrep_gb < 0), 2),
    pct_obs_ci_crosses_zero = round(100 * mean(apply(yrep_gb, 2, quantile, 0.025) < 0), 1),
    discrimination_gap = round(mean(fitted_mean_gb[y_obs_gb > 0]) - mean(fitted_mean_gb[y_obs_gb == 0]), 3),
    cor_fitted_vs_obs = round(cor(fitted_mean_gb, y_obs_gb), 3)
  )
  cat("\n=== g_birds zero-boundary check (full SEM richness equation) ===\n")
  print(as.data.frame(gbirds_boundary_check))
  saveRDS(gbirds_boundary_check, file.path(out_dir, "gbirds_zero_boundary_check.rds"))
}
rm(fit_sem_gbirds); gc()

## g_mmls -- NB / gaussian, LOG mediator ----------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_gmmls  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_sem_gmmls <- checkpoint(ckpt_path("S1", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$gmmls <- diagnose(fit_sem_gmmls, "gmmls")
rm(fit_sem_gmmls); gc()

## sdlngs -- NB / gaussian, LOG mediator (n = 24) -------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
bf_rich_sdlngs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_sem_sdlngs <- checkpoint(ckpt_path("S1", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$sdlngs <- diagnose(fit_sem_sdlngs, "sdlngs")
rm(fit_sem_sdlngs); gc()

## noc_insc -- NB / gaussian, LOG mediator --------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                       family = negbinomial())
bf_rich_nocinsc  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                         scale(log(abundance + 1)),
                       family = gaussian())
fit_sem_nocinsc <- checkpoint(ckpt_path("S1", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$nocinsc <- diagnose(fit_sem_nocinsc, "nocinsc")
rm(fit_sem_nocinsc); gc()

# ---- STAGE 1 CONVERGENCE SUMMARY -------------------------------------------

stage1_summary <- bind_rows(stage1_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STAGE 1 COMPLETE (per-taxon, default priors, 13 taxa) -- convergence summary:\n")
print(as.data.frame(stage1_summary))
cat("=====================================================\n")
saveRDS(stage1_summary, file.path(out_dir, "Stage1_convergence_summary.rds"))
