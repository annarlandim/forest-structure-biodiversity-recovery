#############################################################
## VVH pipeline -- Step 3, Stage 2: Per-taxon full SEMs, HORSESHOE PRIORS
##
## horseshoe(df = 3) on class = "b", no resp= restriction -- applies to
## every equation's population-level slopes (mean_vvh, delta_vvh,
## abundance, raw_rich), not just abundance/richness as the PCA-based
## pipeline did. This is the task's explicit spec ("all paths, no coef=
## restriction"), not a carry-over.
##
## f_birds is DELIBERATELY EXCLUDED from this run. Stage 1 (default
## priors) showed catastrophic non-convergence for f_birds (Rhat ~ 3-4.7
## on every parameter, ESS ~ 4, ~30% divergent transitions) -- that
## pattern (chains stuck in non-overlapping regions, not just noisy)
## indicates multimodality/an identifiability problem, not weak
## identification that a regularizing prior would fix. Diagnosing that
## separately before deciding whether/how to include f_birds here.
##
## ants remains in this stage as the flagged placeholder (data bug,
## not to be interpreted) -- consistent with Stage 1 and precedent.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Stage 1) -------------------------------------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))

exp_data <- exp_data %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data, names(resp_data))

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

# brms multivariate models require resp= per equation for a prior to bind
# to that equation's population-level effects -- an unqualified class="b"
# prior with no resp= does not broadcast across responses (confirmed via
# a validation error on the first attempt). "All paths" therefore means
# explicitly listing all four responses' stripped names.
prior_horseshoe <- c(
  prior(horseshoe(df = 3), class = "b", resp = "meanvvh"),
  prior(horseshoe(df = 3), class = "b", resp = "deltavvh"),
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)

# =============================================================
# SHARED EQUATIONS
# =============================================================

bf_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

# =============================================================
# STAGE 2 -- Per-taxon full SEMs, HORSESHOE PRIORS (12 taxa, f_birds excluded)
# =============================================================

stage2_diag <- list()

## ants -- PLACEHOLDER ----------------------------------------------------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = poisson())
fit_sem_ants_hs <- checkpoint(ckpt_path("S2", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$ants <- diagnose(fit_sem_ants_hs, "ants")
rm(fit_sem_ants_hs); gc()

## bats --------------------------------------------------------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = poisson())
fit_sem_bats_hs <- checkpoint(ckpt_path("S2", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$bats <- diagnose(fit_sem_bats_hs, "bats")
rm(fit_sem_bats_hs); gc()

## bees ----------------------------------------------------------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = negbinomial())  # corrected 2026-08-20, see 03_full_SEMs.R
fit_sem_bees_hs <- checkpoint(ckpt_path("S2", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$bees <- diagnose(fit_sem_bees_hs, "bees")
rm(fit_sem_bees_hs); gc()

## dbtl ------------------------------------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_sem_dbtl_hs <- checkpoint(ckpt_path("S2", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$dbtl <- diagnose(fit_sem_dbtl_hs, "dbtl")
rm(fit_sem_dbtl_hs); gc()

## sbtl ------------------------------------------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(abundance),
                    family = poisson())
fit_sem_sbtl_hs <- checkpoint(ckpt_path("S2", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$sbtl <- diagnose(fit_sem_sbtl_hs, "sbtl")
rm(fit_sem_sbtl_hs); gc()

## frogs (n = 30) ----------------------------------------------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = poisson())
fit_sem_frogs_hs <- checkpoint(ckpt_path("S2", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$frogs <- diagnose(fit_sem_frogs_hs, "frogs")
rm(fit_sem_frogs_hs); gc()

## ll_art (n = 22) ---------------------------------------------------------
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = negbinomial())
fit_sem_llart_hs <- checkpoint(ckpt_path("S2", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$llart <- diagnose(fit_sem_llart_hs, "llart")
rm(fit_sem_llart_hs); gc()

## moths -------------------------------------------------------------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = negbinomial())
fit_sem_moths_hs <- checkpoint(ckpt_path("S2", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$moths <- diagnose(fit_sem_moths_hs, "moths")
rm(fit_sem_moths_hs); gc()

## g_birds -------------------------------------------------------------------
bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                        scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2),
                      family = zero_inflated_poisson())  # corrected 2026-08-20, see 03_full_SEMs.R
fit_sem_gbirds_hs <- checkpoint(ckpt_path("S2", "gbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
      data = data_rec$g_birds, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.95),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$gbirds <- diagnose(fit_sem_gbirds_hs, "gbirds")
rm(fit_sem_gbirds_hs); gc()

## g_mmls --------------------------------------------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                     family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                       scale(abundance),
                     family = poisson())
fit_sem_gmmls_hs <- checkpoint(ckpt_path("S2", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$gmmls <- diagnose(fit_sem_gmmls_hs, "gmmls")
rm(fit_sem_gmmls_hs); gc()

## sdlngs (n = 24) -------------------------------------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                      family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                        scale(log(abundance + 1)),
                      family = negbinomial())
fit_sem_sdlngs_hs <- checkpoint(ckpt_path("S2", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$sdlngs <- diagnose(fit_sem_sdlngs_hs, "sdlngs")
rm(fit_sem_sdlngs_hs); gc()

## noc_insc ------------------------------------------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                       family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                         scale(abundance),
                       family = negbinomial())
fit_sem_nocinsc_hs <- checkpoint(ckpt_path("S2", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, prior = prior_horseshoe, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage2_diag$nocinsc <- diagnose(fit_sem_nocinsc_hs, "nocinsc")
rm(fit_sem_nocinsc_hs); gc()

# ---- STAGE 2 CONVERGENCE SUMMARY -------------------------------------------

stage2_summary <- bind_rows(stage2_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STAGE 2 COMPLETE (per-taxon, horseshoe priors, f_birds excluded) -- convergence summary:\n")
print(as.data.frame(stage2_summary))
cat("=====================================================\n")
saveRDS(stage2_summary, file.path(out_dir, "Stage2_convergence_summary.rds"))
