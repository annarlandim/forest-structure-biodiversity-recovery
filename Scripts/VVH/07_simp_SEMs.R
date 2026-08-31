#############################################################
## VVH pipeline -- Step 4, Stage 1: Simplified per-taxon SEMs, DEFAULT PRIORS
##
## Same structure as Step 3 (families, mediator forms -- verified against
## the actual Step 3 scripts, not re-derived), but:
##   - abundance equation drops R_RegTime and delta_vvh (mean_vvh only)
##   - richness equation drops mean_vvh (R_RegTime + delta_vvh + mediator)
## All 14 taxa together (ants + trmt included from the start this time,
## no separate ants/trmt script -- per instruction, no parallel split).
##
## trmt richness mediator confirmed retained as log(abundance+1) -- the
## simplification only removes mean_vvh, not the mediator form.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA -----------------------------------------------------------------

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

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data, names(resp_data))

cat("=== Taxa included (expect 14) ===\n", paste(names(data_rec), collapse = ", "), "\n")

# ---- Checkpointing / helpers -----------------------------------------------

out_dir  <- here("Output/VVH/Step4_results")
ckpt_dir <- here("Output/VVH/Step4_results/checkpoints")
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
  if (is.null(fit)) return(tibble(taxon = taxon, rhat_max = NA, divergences = NA, min_neff_ratio = NA, fit_ok = FALSE))
  tibble(taxon = taxon, rhat_max = max(rhat(fit), na.rm = TRUE),
         divergences = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]),
         min_neff_ratio = min(neff_ratio(fit), na.rm = TRUE), fit_ok = TRUE)
}

# =============================================================
# SHARED EQUATIONS (identical to Step 3)
# =============================================================

bf_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

stage1_diag <- list()

## ants -- NB / Poisson, LOG mediator ---------------------------------------
bf_abund_ants <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S1", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$ants <- diagnose(fit, "ants"); rm(fit); gc()

## bats -- NB / Poisson, linear mediator ------------------------------------
bf_abund_bats <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S1", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$bats <- diagnose(fit, "bats"); rm(fit); gc()

## bees -- NB / Poisson, linear mediator ------------------------------------
bf_abund_bees <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())  # corrected 2026-08-20, see 03_full_SEMs.R
fit <- checkpoint(ckpt_path("S1", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$bees <- diagnose(fit, "bees"); rm(fit); gc()

## dbtl -- NB / Poisson, LOG mediator ---------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S1", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$dbtl <- diagnose(fit, "dbtl"); rm(fit); gc()

## sbtl -- NB / Poisson, linear mediator ------------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S1", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$sbtl <- diagnose(fit, "sbtl"); rm(fit); gc()

## frogs -- NB / Poisson, linear mediator (n=30) ----------------------------
bf_abund_frogs <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S1", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$frogs <- diagnose(fit, "frogs"); rm(fit); gc()

## ll_art -- Poisson / NB, linear mediator (n=22) ---------------------------
bf_abund_llart <- bf(abundance ~ scale(mean_vvh), family = negbinomial())  # re-corrected 2026-08-20, see 03_full_SEMs.R (Step 2b's poisson call was itself miscalibrated)
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S1", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$llart <- diagnose(fit, "llart"); rm(fit); gc()

## moths -- NB / NB, linear mediator ----------------------------------------
bf_abund_moths <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S1", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$moths <- diagnose(fit, "moths"); rm(fit); gc()

## f_birds -- NB / Poisson, LOG mediator ------------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S1", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$fbirds <- diagnose(fit, "fbirds"); rm(fit); gc()

## g_birds -- ZI-NB / ZI-Poisson, linear mediator ---------------------------
bf_abund_gbirds <- bf(abundance ~ scale(mean_vvh), family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2), family = zero_inflated_poisson())  # corrected 2026-08-20, see 03_full_SEMs.R
fit <- checkpoint(ckpt_path("S1", "gbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
      data = data_rec$g_birds, cores = 4, chains = 4,
      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE))
})
stage1_diag$gbirds <- diagnose(fit, "gbirds"); rm(fit); gc()

## g_mmls -- NB / Poisson, linear mediator ----------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S1", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$gmmls <- diagnose(fit, "gmmls"); rm(fit); gc()

## sdlngs -- NB / Poisson, LOG mediator (n=24) ------------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S1", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$sdlngs <- diagnose(fit, "sdlngs"); rm(fit); gc()

## noc_insc -- NB / NB, linear mediator -------------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S1", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, cores = 4, chains = 4, save_pars = save_pars(all = TRUE))
})
stage1_diag$nocinsc <- diagnose(fit, "nocinsc"); rm(fit); gc()

## trmt -- ZI-NB / ZI-Poisson, LOG mediator (confirmed retained) ------------
bf_abund_trmt <- bf(abundance ~ scale(mean_vvh), family = zero_inflated_negbinomial())
bf_rich_trmt  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = zero_inflated_poisson())
fit <- checkpoint(ckpt_path("S1", "trmt"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_trmt + bf_rich_trmt + set_rescor(FALSE),
      data = data_rec$trmt, cores = 4, chains = 4,
      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE))
})
stage1_diag$trmt <- diagnose(fit, "trmt"); rm(fit); gc()

# ---- STAGE 1 CONVERGENCE SUMMARY -------------------------------------------

stage1_summary <- bind_rows(stage1_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STEP 4 STAGE 1 COMPLETE (simplified, per-taxon, default priors, 14 taxa):\n")
print(as.data.frame(stage1_summary))
cat("=====================================================\n")
saveRDS(stage1_summary, file.path(out_dir, "Stage1_convergence_summary.rds"))
