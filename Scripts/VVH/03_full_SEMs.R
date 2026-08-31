#############################################################
## VVH pipeline -- Step 3: Full per-taxon + pooled SEMs
##
## Joint VVH-mean + VVH-delta + abundance + richness equations per taxon,
## set_rescor(FALSE). Nothing carried over from the PCA-based pipeline --
## families and functional forms below come from Step 2 (fresh VVH
## retesting, Recovery-only scope, n=45).
##
## CONFIRMED CONFIG (Step 2, VVH, Recovery-only):
##
## VVH-mean equation  : mean_vvh ~ scale(log(R_RegTime))   [gaussian]
## VVH-delta equation : delta_vvh ~ scale(R_RegTime)        [gaussian]
##   (delta stays LINEAR here -- differs from the PCA pipeline's
##   DeltaIndex1, which needed a quadratic term. Genuine VVH-specific
##   result, not carried over.)
##
## ABUNDANCE family : negbinomial for all
##                    EXCEPT g_birds -> zero_inflated_negbinomial
##                    (64% zeros; no test needed, unambiguous)
##
## RICHNESS family  : poisson   - bats, bees, dbtl, sbtl, frogs, g_mmls
##                    negbinomial - f_birds, ll_art, moths, noc_insc, sdlngs
##                    ZI-pois  - g_birds
##                    (bees is BORDERLINE poisson: ratio 1.98, non-decisive)
##
## STRUCTURAL PREDICTORS: linear for ALL taxa, all three predictors, in
##   both abundance and richness equations. Nothing survived the
##   2*se_diff threshold (matches the PCA-rec precedent).
##
## ABUNDANCE MEDIATOR in the richness equation:
##   log(abundance+1) : dbtl, f_birds, sdlngs (all decisive, ratio > 3)
##   linear (default) : bats, bees, sbtl, frogs (non-decisive)
##   linear (UNTESTED) : g_birds, g_mmls, ll_art, moths, noc_insc
##     -- these 5 taxa's log-vs-linear LOO comparison failed on a
##     moment-matching error (pathological posterior), not a genuine
##     non-decisive result. Defaulted to linear per the "keep simpler"
##     rule, but this is a soft default, not a confirmed finding --
##     flagged as a limitation.
##
## ANTS: abundance == raw_rich for every row (unresolved data bug,
## excluded from Step 2 retesting). Fitted here as a PLACEHOLDER so the
## pipeline runs end-to-end, using the same simple defaults as the
## PCA-rec pipeline's ants placeholder (negbinomial abundance, poisson
## richness, linear mediator) -- untested for VVH, DO NOT interpret.
## Matches precedent: included in per-taxon SEMs, dropped from pooled
## models (Stage 3-4) below.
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

# ---- DATA -------------------------------------------------------------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))

exp_data <- exp_data %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

# delta_vvh limiting-value fix (PA54, PA58) -- see Step 1/2.
stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

# Recovery-only scope, ALL 13 taxa (ants included as flagged placeholder)
data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data, names(resp_data))

str(data_rec$sbtl)

# ---- Checkpointing / helpers -------------------------------------------

out_dir  <- here("Output/VVH/Step3_results")
ckpt_dir <- here("Output/VVH/Step3_results/checkpoints")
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
    rhat_max = max(rhat(fit), na.rm = TRUE),
    divergences = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]),
    min_neff_ratio = min(neff_ratio(fit), na.rm = TRUE),
    fit_ok = TRUE
  )
}

# =============================================================
# SHARED EQUATIONS (identical across all taxa)
# =============================================================

bf_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

# =============================================================
# STAGE 1 -- Per-taxon full SEMs, DEFAULT PRIORS
# =============================================================

stage1_diag <- list()

## ants -- NB / Poisson, linear mediator (PLACEHOLDER, data bug) --------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = poisson())
fit_sem_ants <- checkpoint(ckpt_path("S1", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$ants <- diagnose(fit_sem_ants, "ants")
rm(fit_sem_ants); gc()

## bats -- NB / Poisson, linear mediator ---------------------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = poisson())
fit_sem_bats <- checkpoint(ckpt_path("S1", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$bats <- diagnose(fit_sem_bats, "bats")
rm(fit_sem_bats); gc()

## bees -- NB / Poisson, linear mediator ---------------------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = negbinomial())  # corrected 2026-08-20: LOO-only decision (ratio 1.98,
                    # non-decisive) mechanically kept poisson, but pp_check calibration audit found
                    # this severely miscalibrated (pct_rank 0.9905, variance under-predicted); NB
                    # confirmed well-calibrated (pct_rank 0.24) via family-swap counterfactual --
                    # see Output/Rarefied/STATUS_TABLE.md "Side investigations" for full diagnostic
fit_sem_bees <- checkpoint(ckpt_path("S1", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$bees <- diagnose(fit_sem_bees, "bees")
rm(fit_sem_bees); gc()

## dbtl -- NB / Poisson, LOG mediator ------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_sem_dbtl <- checkpoint(ckpt_path("S1", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$dbtl <- diagnose(fit_sem_dbtl, "dbtl")
rm(fit_sem_dbtl); gc()

## sbtl -- NB / Poisson, linear mediator ---------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = poisson())
fit_sem_sbtl <- checkpoint(ckpt_path("S1", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$sbtl <- diagnose(fit_sem_sbtl, "sbtl")
rm(fit_sem_sbtl); gc()

## frogs -- NB / Poisson, linear mediator (n = 30) -----------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = poisson())
fit_sem_frogs <- checkpoint(ckpt_path("S1", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$frogs <- diagnose(fit_sem_frogs, "frogs")
rm(fit_sem_frogs); gc()

## ll_art -- NB / NB, linear mediator (n = 22, thin, UNTESTED mediator) --
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())  # re-corrected 2026-08-20: the Step 2b "poisson,
                     # non-decisive keep simpler" call was itself wrong -- pp_check calibration
                     # audit found poisson severely miscalibrated here (pct_rank 1.0000, variance
                     # drastically under-predicted, confirmed on 2 independent refits); NB
                     # confirmed well-calibrated (pct_rank 0.284) via family-swap counterfactual.
                     # Same root cause as bees: mechanical LOO-only decision, no calibration check.
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = negbinomial())
fit_sem_llart <- checkpoint(ckpt_path("S1", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$llart <- diagnose(fit_sem_llart, "llart")
rm(fit_sem_llart); gc()

## moths -- NB / NB, linear mediator (UNTESTED mediator) -----------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = negbinomial())
fit_sem_moths <- checkpoint(ckpt_path("S1", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$moths <- diagnose(fit_sem_moths, "moths")
rm(fit_sem_moths); gc()

## f_birds -- NB / NB, LOG mediator ---------------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                      family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                        scale(log(abundance + 1)),
                      family = poisson())  # corrected via Step 2b gap-fill: decisive (ratio 5.40) -- root cause of Stage 1 non-convergence
fit_sem_fbirds <- checkpoint(ckpt_path("S1", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$fbirds <- diagnose(fit_sem_fbirds, "fbirds")
rm(fit_sem_fbirds); gc()

## g_birds -- ZI-NB / ZI-Poisson, QUADRATIC log mediator (corrected 2026-08-20,
## matches main pipeline's settled form; was the untested linear placeholder) --
bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                        scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2),
                      family = zero_inflated_poisson())  # corrected 2026-08-20: was the
                      # linear-mediator placeholder (never tested for VVH); matches the main
                      # pipeline's settled quadratic log(abundance+1) mediator (05B, decisive,
                      # ratio 3.72) -- see Output/Rarefied/STATUS_TABLE.md
fit_sem_gbirds <- checkpoint(ckpt_path("S1", "gbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
      data = data_rec$g_birds, cores = 4, chains = 4,
      control = list(adapt_delta = 0.95),
      save_pars = save_pars(all = TRUE))
})
stage1_diag$gbirds <- diagnose(fit_sem_gbirds, "gbirds")
rm(fit_sem_gbirds); gc()

## g_mmls -- NB / Poisson, linear mediator (UNTESTED mediator) -----------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = poisson())
fit_sem_gmmls <- checkpoint(ckpt_path("S1", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$gmmls <- diagnose(fit_sem_gmmls, "gmmls")
rm(fit_sem_gmmls); gc()

## sdlngs -- NB / NB, LOG mediator (n = 24) -------------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                      family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                        scale(log(abundance + 1)),
                      family = poisson())  # corrected via Step 2b gap-fill: non-decisive, keep simpler
fit_sem_sdlngs <- checkpoint(ckpt_path("S1", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$sdlngs <- diagnose(fit_sem_sdlngs, "sdlngs")
rm(fit_sem_sdlngs); gc()

## noc_insc -- NB / NB, linear mediator (UNTESTED mediator) --------------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                       family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                         scale(abundance),
                       family = negbinomial())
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
cat("STAGE 1 COMPLETE (per-taxon, default priors) -- convergence summary:\n")
print(as.data.frame(stage1_summary))
cat("=====================================================\n")
saveRDS(stage1_summary, file.path(out_dir, "Stage1_convergence_summary.rds"))
