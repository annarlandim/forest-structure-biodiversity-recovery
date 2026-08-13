#############################################################
## Rarefied-richness robustness rerun -- Step 4, Stage 1: Per-taxon
## simplified SEMs, DEFAULT PRIORS
##
## "Simplified" structure held fixed at the main pipeline's settled form
## (Scripts/07B_simp_SEMs_rec.R), same principle as Step 2's mediator
## forms: abundance equation reduces to scale(MeanIndex1) ONLY (drops
## R_RegTime, DeltaIndex1); richness equation drops MeanIndex1 (keeps
## R_RegTime + DeltaIndex1 + the taxon's held-fixed mediator). Everything
## else -- richness family, mediator functional form -- is identical to
## Step 2/Scripts/Rarefied/02_full_SEMs.R.
##
## 12 taxa (trmt, g_birds excluded, same as Steps 2-3 -- see
## Output/Rarefied/STATUS_TABLE.md "Review decisions").
##
## Note on the main pipeline's ants convergence warning (07B comment):
## that failure was caused by the (since-fixed) abundance==raw_rich data
## bug, not a structural problem with the simplified form itself -- ants
## already converged cleanly in this pipeline's Steps 2-3 on the
## corrected data, so no special handling is expected here either.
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

# ---- DATA (identical to Steps 1-3) -----------------------------------------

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

out_dir  <- here("Output/Rarefied/Step4_results")
ckpt_dir <- here("Output/Rarefied/Step4_results/checkpoints")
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
# SHARED EQUATIONS (identical across all taxa, carried over from 05B/07B)
# =============================================================

bf_mean  <- bf(MeanIndex1  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime),       family = gaussian())

# =============================================================
# STAGE 1 -- Per-taxon simplified SEMs, DEFAULT PRIORS (12 taxa)
# =============================================================

stage1_diag <- list()

## ants -- NB / skew_normal, linear mediator -----------------------------
bf_abund_ants <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_ants  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = skew_normal())
fit_simp_ants <- checkpoint(ckpt_path("S1", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$ants <- diagnose(fit_simp_ants, "ants")
rm(fit_simp_ants); gc()

## bats -- NB / gaussian, LOG mediator ------------------------------------
bf_abund_bats <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_bats  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = gaussian())
fit_simp_bats <- checkpoint(ckpt_path("S1", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$bats <- diagnose(fit_simp_bats, "bats")
rm(fit_simp_bats); gc()

## bees -- NB / gaussian, linear mediator ---------------------------------
bf_abund_bees <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_bees  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_simp_bees <- checkpoint(ckpt_path("S1", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$bees <- diagnose(fit_simp_bees, "bees")
rm(fit_simp_bees); gc()

## dbtl -- NB / skew_normal, LOG mediator ---------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_dbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = skew_normal())
fit_simp_dbtl <- checkpoint(ckpt_path("S1", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$dbtl <- diagnose(fit_simp_dbtl, "dbtl")
rm(fit_simp_dbtl); gc()

## sbtl -- NB / gaussian, linear mediator ---------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_sbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_simp_sbtl <- checkpoint(ckpt_path("S1", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$sbtl <- diagnose(fit_simp_sbtl, "sbtl")
rm(fit_simp_sbtl); gc()

## frogs -- NB / gaussian, LOG mediator (n = 30) --------------------------
bf_abund_frogs <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_frogs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_simp_frogs <- checkpoint(ckpt_path("S1", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$frogs <- diagnose(fit_simp_frogs, "frogs")
rm(fit_simp_frogs); gc()

## ll_art -- NB / skew_normal, LOG mediator (n = 22, thin) ----------------
bf_abund_llart <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_llart  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_simp_llart <- checkpoint(ckpt_path("S1", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$llart <- diagnose(fit_simp_llart, "llart")
rm(fit_simp_llart); gc()

## moths -- NB / skew_normal, LOG mediator --------------------------------
bf_abund_moths <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_moths  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_simp_moths <- checkpoint(ckpt_path("S1", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$moths <- diagnose(fit_simp_moths, "moths")
rm(fit_simp_moths); gc()

## f_birds -- NB / gaussian, LOG mediator ---------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_fbirds  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_simp_fbirds <- checkpoint(ckpt_path("S1", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$fbirds <- diagnose(fit_simp_fbirds, "fbirds")
rm(fit_simp_fbirds); gc()

## g_mmls -- NB / gaussian, LOG mediator ----------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_gmmls  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_simp_gmmls <- checkpoint(ckpt_path("S1", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$gmmls <- diagnose(fit_simp_gmmls, "gmmls")
rm(fit_simp_gmmls); gc()

## sdlngs -- NB / gaussian, LOG mediator (n = 24) -------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_sdlngs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_simp_sdlngs <- checkpoint(ckpt_path("S1", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$sdlngs <- diagnose(fit_simp_sdlngs, "sdlngs")
rm(fit_simp_sdlngs); gc()

## noc_insc -- NB / gaussian, LOG mediator --------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_nocinsc  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                         scale(log(abundance + 1)),
                       family = gaussian())
fit_simp_nocinsc <- checkpoint(ckpt_path("S1", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$nocinsc <- diagnose(fit_simp_nocinsc, "nocinsc")
rm(fit_simp_nocinsc); gc()

# ---- STAGE 1 CONVERGENCE SUMMARY -------------------------------------------

stage1_summary <- bind_rows(stage1_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STAGE 1 COMPLETE (per-taxon simplified, default priors, 12 taxa) -- convergence summary:\n")
print(as.data.frame(stage1_summary))
cat("=====================================================\n")
saveRDS(stage1_summary, file.path(out_dir, "Stage1_convergence_summary.rds"))
