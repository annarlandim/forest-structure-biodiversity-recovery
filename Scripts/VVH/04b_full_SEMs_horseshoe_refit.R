#############################################################
## VVH pipeline -- Step 3, Stage 2 REFIT: adapt_delta=0.99
##
## Stage 2 (horseshoe, adapt_delta=0.8 default) showed non-trivial
## divergences across all 12 fitted taxa (16-234), consistent with
## horseshoe's known funnel geometry needing a higher adapt_delta --
## the same fix already planned for the pooled model.
##
## Part 1 (below): 7 taxa whose family was never in question (bees,
## ants, g_mmls, dbtl, sbtl, frogs, g_birds) -- refit first, resolved
## cleanly (0-4 divergences, Rhat <= 1.005).
##
## Part 2 (appended after Step 2b gap-fill landed): bats, moths,
## noc_insc -- same adapt_delta=0.99 fix, family confirmed unchanged.
## ll_art, sdlngs -- adapt_delta=0.99 AND corrected family (Step 2b
## found ll_art abundance and sdlngs richness both non-decisive,
## simpler family = poisson, contra the Step 2 heuristic).
## f_birds handled separately (needs Stage 1 with corrected richness
## family = poisson refit and confirmed first; see 03_full_SEMs.R).
##
## Old checkpoints were archived (not deleted): *_adaptdelta08_superseded
## for adapt_delta-only reruns, *_wrongfamily_superseded where family
## also changed.
##
## ADDENDUM 2026-08-20 -- calibration audit (pp_check pct_rank, not just
## LOO ratio) found THREE of the family/mediator decisions above were
## themselves wrong despite passing this pipeline's mechanical
## "LOO-decisive-or-keep-simpler" rule (which never checked calibration):
##   - bees: poisson (listed as "never in question" above) was severely
##     miscalibrated (pct_rank 0.99, variance under-predicted) -> negbinomial
##   - ll_art abundance: the Step 2b "poisson, non-decisive" call above was
##     ALSO miscalibrated (pct_rank 1.00) -> reverted to negbinomial
##   - g_birds: mediator was still the untested linear placeholder -> now
##     quadratic log(abundance+1), matching the main pipeline's settled form
## sdlngs richness (poisson, same Step 2b batch) was checked and is fine,
## not changed. noc_insc (both equations severely miscalibrated under NB)
## was checked too: neither poisson nor NB fixes it (both fail, in opposite
## directions) -- documented as a genuine data limitation, not a bug, same
## conclusion the main pipeline already reached for this taxon.
## Full diagnostics: Output/Rarefied/STATUS_TABLE.md "Side investigations".
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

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

diagnose <- function(fit, taxon) {
  if (is.null(fit)) return(tibble(taxon = taxon, rhat_max = NA, divergences = NA, min_neff_ratio = NA, fit_ok = FALSE))
  tibble(taxon = taxon, rhat_max = max(rhat(fit), na.rm = TRUE),
         divergences = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]),
         min_neff_ratio = min(neff_ratio(fit), na.rm = TRUE), fit_ok = TRUE)
}

prior_horseshoe <- c(
  prior(horseshoe(df = 3), class = "b", resp = "meanvvh"),
  prior(horseshoe(df = 3), class = "b", resp = "deltavvh"),
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)

bf_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

stage2_refit_diag <- list()

## ants -- PLACEHOLDER ----------------------------------------------------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$ants <- diagnose(fit, "ants"); rm(fit); gc()

## bees --------------------------------------------------------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = negbinomial())  # corrected 2026-08-20, see 03_full_SEMs.R
fit <- checkpoint(ckpt_path("S2", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$bees <- diagnose(fit, "bees"); rm(fit); gc()

## dbtl ------------------------------------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$dbtl <- diagnose(fit, "dbtl"); rm(fit); gc()

## sbtl ------------------------------------------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$sbtl <- diagnose(fit, "sbtl"); rm(fit); gc()

## frogs (n = 30) ----------------------------------------------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$frogs <- diagnose(fit, "frogs"); rm(fit); gc()

## g_birds -------------------------------------------------------------------
bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2), family = zero_inflated_poisson())  # corrected 2026-08-20, see 03_full_SEMs.R
fit <- checkpoint(ckpt_path("S2", "gbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
      data = data_rec$g_birds, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$gbirds <- diagnose(fit, "gbirds"); rm(fit); gc()

## g_mmls --------------------------------------------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$gmmls <- diagnose(fit, "gmmls"); rm(fit); gc()

# =============================================================
# PART 2 -- remaining taxa (post Step 2b gap-fill), adapt_delta=0.99
# =============================================================

## bats -- family confirmed unchanged (poisson richness) ------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$bats <- diagnose(fit, "bats"); rm(fit); gc()

## moths -- family confirmed unchanged (negbinomial richness) -------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S2", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$moths <- diagnose(fit, "moths"); rm(fit); gc()

## noc_insc -- family confirmed unchanged (negbinomial richness) ----------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S2", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$nocinsc <- diagnose(fit, "nocinsc"); rm(fit); gc()

## ll_art (n = 22) -- CORRECTED: abundance family negbinomial -> poisson --
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())  # re-corrected 2026-08-20, see 03_full_SEMs.R (Step 2b's poisson call was itself miscalibrated)
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S2", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$llart <- diagnose(fit, "llart"); rm(fit); gc()

## sdlngs (n = 24) -- CORRECTED: richness family negbinomial -> poisson ---
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$sdlngs <- diagnose(fit, "sdlngs"); rm(fit); gc()

## f_birds -- CORRECTED: richness family negbinomial -> poisson (decisive) -
## Stage 1 with this corrected family confirmed clean (Rhat 1.003, 0 div,
## vs. 10.22/1189 divergences with the wrong NB family) -- root-cause fix.
bf_abund_fbirds <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_refit_diag$fbirds <- diagnose(fit, "fbirds"); rm(fit); gc()

# ---- SUMMARY -------------------------------------------------------------

stage2_refit_summary <- bind_rows(stage2_refit_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STAGE 2 REFIT COMPLETE (adapt_delta=0.99, all 13 taxa) -- convergence summary:\n")
print(as.data.frame(stage2_refit_summary))
cat("=====================================================\n")
saveRDS(stage2_refit_summary, file.path(out_dir, "Stage2_refit_convergence_summary.rds"))
