#############################################################
## Rarefied-richness robustness rerun -- Step 2, Stage 2: Per-taxon full
## SEMs, HORSESHOE PRIORS
##
## horseshoe(df = 3) on class = "b", explicit resp= per equation (no
## resp= restriction, applies to all four equations' population-level
## slopes) -- same convention as the VVH pipeline's Stage 2
## (Scripts/VVH/04_full_SEMs_horseshoe.R).
##
## g_birds is DELIBERATELY EXCLUDED from this run pending resolution of
## its posterior-predictive zero-boundary review (see
## Output/Rarefied/STATUS_TABLE.md) -- holding it back rather than
## running it under a specification that might still get revised.
## trmt is excluded from the whole robustness check (see STATUS_TABLE.md).
##
## Same families/functional forms/mediator forms as Stage 1
## (Scripts/Rarefied/02_full_SEMs.R) -- see that file's header for the
## full confirmed config.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Stage 1) --------------------------------------------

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

# brms multivariate models require resp= per equation for a prior to bind
# to that equation's population-level effects (VVH precedent). brms only
# STRIPS UNDERSCORES for the resp= identifier -- it does not lowercase --
# so MeanIndex1/DeltaIndex1 (no underscores) keep their exact case;
# rr_rich_mn -> rrrichmn. Verified directly against variables(fit) /
# default_prior() on an existing Stage 1 checkpoint before writing this
# (first attempt used all-lowercase "meanindex1"/"deltaindex1" and failed
# validation: "priors do not correspond to any model parameter").
prior_horseshoe <- c(
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rrrichmn")
)

# =============================================================
# SHARED EQUATIONS
# =============================================================

bf_mean  <- bf(MeanIndex1  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime),       family = gaussian())

# =============================================================
# STAGE 2 -- Per-taxon full SEMs, HORSESHOE PRIORS (12 taxa: trmt + g_birds excluded)
# =============================================================

stage2_diag <- list()

## ants -- NB / skew_normal, linear mediator -----------------------------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_ants  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = skew_normal())
fit_sem_ants_hs <- checkpoint(ckpt_path("S2", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$ants <- diagnose(fit_sem_ants_hs, "ants")
rm(fit_sem_ants_hs); gc()

## bats -- NB / gaussian, LOG mediator ------------------------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_bats  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = gaussian())
fit_sem_bats_hs <- checkpoint(ckpt_path("S2", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$bats <- diagnose(fit_sem_bats_hs, "bats")
rm(fit_sem_bats_hs); gc()

## bees -- NB / gaussian, linear mediator ---------------------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_bees  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_sem_bees_hs <- checkpoint(ckpt_path("S2", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$bees <- diagnose(fit_sem_bees_hs, "bees")
rm(fit_sem_bees_hs); gc()

## dbtl -- NB / skew_normal, LOG mediator ---------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_dbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = skew_normal())
fit_sem_dbtl_hs <- checkpoint(ckpt_path("S2", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$dbtl <- diagnose(fit_sem_dbtl_hs, "dbtl")
rm(fit_sem_dbtl_hs); gc()

## sbtl -- NB / gaussian, linear mediator ---------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_sbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_sem_sbtl_hs <- checkpoint(ckpt_path("S2", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$sbtl <- diagnose(fit_sem_sbtl_hs, "sbtl")
rm(fit_sem_sbtl_hs); gc()

## frogs -- NB / gaussian, LOG mediator (n = 30) --------------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_frogs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_sem_frogs_hs <- checkpoint(ckpt_path("S2", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$frogs <- diagnose(fit_sem_frogs_hs, "frogs")
rm(fit_sem_frogs_hs); gc()

## ll_art -- NB / skew_normal, LOG mediator (n = 22, thin) ----------------
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_llart  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_sem_llart_hs <- checkpoint(ckpt_path("S2", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$llart <- diagnose(fit_sem_llart_hs, "llart")
rm(fit_sem_llart_hs); gc()

## moths -- NB / skew_normal, LOG mediator --------------------------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_moths  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_sem_moths_hs <- checkpoint(ckpt_path("S2", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$moths <- diagnose(fit_sem_moths_hs, "moths")
rm(fit_sem_moths_hs); gc()

## f_birds -- NB / gaussian, LOG mediator ---------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
bf_rich_fbirds  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_sem_fbirds_hs <- checkpoint(ckpt_path("S2", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$fbirds <- diagnose(fit_sem_fbirds_hs, "fbirds")
rm(fit_sem_fbirds_hs); gc()

## g_mmls -- NB / gaussian, LOG mediator ----------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_gmmls  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_sem_gmmls_hs <- checkpoint(ckpt_path("S2", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$gmmls <- diagnose(fit_sem_gmmls_hs, "gmmls")
rm(fit_sem_gmmls_hs); gc()

## sdlngs -- NB / gaussian, LOG mediator (n = 24) -------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
bf_rich_sdlngs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_sem_sdlngs_hs <- checkpoint(ckpt_path("S2", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$sdlngs <- diagnose(fit_sem_sdlngs_hs, "sdlngs")
rm(fit_sem_sdlngs_hs); gc()

## noc_insc -- NB / gaussian, LOG mediator --------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                       family = negbinomial())
bf_rich_nocinsc  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                         scale(log(abundance + 1)),
                       family = gaussian())
fit_sem_nocinsc_hs <- checkpoint(ckpt_path("S2", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99),
      save_pars = save_pars(all = TRUE))
})
stage2_diag$nocinsc <- diagnose(fit_sem_nocinsc_hs, "nocinsc")
rm(fit_sem_nocinsc_hs); gc()

# ---- STAGE 2 CONVERGENCE SUMMARY -------------------------------------------

stage2_summary <- bind_rows(stage2_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STAGE 2 COMPLETE (per-taxon, horseshoe priors, 12 taxa -- trmt + g_birds excluded) -- convergence summary:\n")
print(as.data.frame(stage2_summary))
cat("=====================================================\n")
saveRDS(stage2_summary, file.path(out_dir, "Stage2_convergence_summary.rds"))
