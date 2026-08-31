#############################################################
## VVH pipeline -- Step 4, Stage 2: Simplified per-taxon SEMs, HORSESHOE PRIORS
##
## Same simplified structure as Stage 1 (07_simp_SEMs.R): abundance
## drops R_RegTime/delta_vvh (mean_vvh only), richness drops mean_vvh.
## horseshoe(df=3) on class="b" for all four equations (resp= required,
## confirmed necessary for multivariate models earlier this session).
## Starting at adapt_delta=0.99 directly given every horseshoe fit in
## Step 3 needed it (default 0.8 produced non-trivial divergences
## across the board).
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Stage 1) -------------------------------------------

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

stage2_diag <- list()

## ants -----------------------------------------------------------------
bf_abund_ants <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$ants <- diagnose(fit, "ants"); rm(fit); gc()

## bats -----------------------------------------------------------------
bf_abund_bats <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "bats"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
      data = data_rec$bats, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$bats <- diagnose(fit, "bats"); rm(fit); gc()

## bees -----------------------------------------------------------------
bf_abund_bees <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())  # corrected 2026-08-20, see 03_full_SEMs.R
fit <- checkpoint(ckpt_path("S2", "bees"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
      data = data_rec$bees, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$bees <- diagnose(fit, "bees"); rm(fit); gc()

## dbtl -----------------------------------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "dbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
      data = data_rec$dbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$dbtl <- diagnose(fit, "dbtl"); rm(fit); gc()

## sbtl -----------------------------------------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "sbtl"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
      data = data_rec$sbtl, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$sbtl <- diagnose(fit, "sbtl"); rm(fit); gc()

## frogs (n=30) -----------------------------------------------------------
bf_abund_frogs <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "frogs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
      data = data_rec$frogs, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$frogs <- diagnose(fit, "frogs"); rm(fit); gc()

## ll_art (n=22) ------------------------------------------------------------
bf_abund_llart <- bf(abundance ~ scale(mean_vvh), family = negbinomial())  # re-corrected 2026-08-20, see 03_full_SEMs.R (Step 2b's poisson call was itself miscalibrated)
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S2", "llart"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
      data = data_rec$ll_art, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$llart <- diagnose(fit, "llart"); rm(fit); gc()

## moths -----------------------------------------------------------------
bf_abund_moths <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S2", "moths"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
      data = data_rec$moths, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$moths <- diagnose(fit, "moths"); rm(fit); gc()

## f_birds -----------------------------------------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "fbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
      data = data_rec$f_birds, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$fbirds <- diagnose(fit, "fbirds"); rm(fit); gc()

## g_birds -----------------------------------------------------------------
bf_abund_gbirds <- bf(abundance ~ scale(mean_vvh), family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2), family = zero_inflated_poisson())  # corrected 2026-08-20, see 03_full_SEMs.R
fit <- checkpoint(ckpt_path("S2", "gbirds"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
      data = data_rec$g_birds, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$gbirds <- diagnose(fit, "gbirds"); rm(fit); gc()

## g_mmls -----------------------------------------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit <- checkpoint(ckpt_path("S2", "gmmls"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
      data = data_rec$g_mmls, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$gmmls <- diagnose(fit, "gmmls"); rm(fit); gc()

## sdlngs (n=24) ------------------------------------------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit <- checkpoint(ckpt_path("S2", "sdlngs"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
      data = data_rec$sdlngs, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$sdlngs <- diagnose(fit, "sdlngs"); rm(fit); gc()

## noc_insc -----------------------------------------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit <- checkpoint(ckpt_path("S2", "nocinsc"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
      data = data_rec$noc_insc, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$nocinsc <- diagnose(fit, "nocinsc"); rm(fit); gc()

## trmt -- LOG mediator retained -----------------------------------------
bf_abund_trmt <- bf(abundance ~ scale(mean_vvh), family = zero_inflated_negbinomial())
bf_rich_trmt  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = zero_inflated_poisson())
fit <- checkpoint(ckpt_path("S2", "trmt"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_trmt + bf_rich_trmt + set_rescor(FALSE),
      data = data_rec$trmt, prior = prior_horseshoe, cores = 4, chains = 4,
      control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE))
})
stage2_diag$trmt <- diagnose(fit, "trmt"); rm(fit); gc()

# ---- SUMMARY -------------------------------------------------------------

stage2_summary <- bind_rows(stage2_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STEP 4 STAGE 2 COMPLETE (simplified, horseshoe priors, 14 taxa):\n")
print(as.data.frame(stage2_summary))
cat("=====================================================\n")
saveRDS(stage2_summary, file.path(out_dir, "Stage2_convergence_summary.rds"))
