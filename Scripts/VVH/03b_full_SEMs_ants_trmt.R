#############################################################
## VVH pipeline -- Step 3, Stage 1 (ants + trmt): default priors
##
## ants: no longer the data-bug placeholder. Recomputed from dead-wood
## emergence subset (abundance != raw_rich). Family SETTLED (precedent,
## not formally retested): negbinomial abundance, poisson richness.
## Mediator CONFIRMED (Step 2c, decisive ratio 2.04): log(abundance+1).
## Structural predictors: linear (untested-but-flat screen, no formal
## test triggered -- matches every other taxon in this pipeline).
##
## trmt: new 14th taxon, same dead-wood emergence structure. Family
## SETTLED: zero_inflated_negbinomial abundance, zero_inflated_poisson
## richness (precedent, confirmed via LOO elsewhere). Mediator SETTLED:
## log(abundance+1) (confirmed via LOO elsewhere). Structural predictors:
## R_RegTime confirmed LINEAR in both equations (Step 2c formal test,
## abundance decisive ratio 2.43, richness non-decisive ratio 0.66 ->
## simpler). mean_vvh/delta_vvh screened flat, no formal test triggered.
##
## Old S1_ants.rds/S2_ants.rds (placeholder data) archived, not reused.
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
}, resp_data[c("ants", "trmt")], c("ants", "trmt"))

str(data_rec$ants)
str(data_rec$trmt)

# ---- Checkpointing / helpers -----------------------------------------------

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
  if (is.null(fit)) return(tibble(taxon = taxon, rhat_max = NA, divergences = NA, min_neff_ratio = NA, fit_ok = FALSE))
  tibble(taxon = taxon, rhat_max = max(rhat(fit), na.rm = TRUE),
         divergences = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]),
         min_neff_ratio = min(neff_ratio(fit), na.rm = TRUE), fit_ok = TRUE)
}

# =============================================================
# SHARED EQUATIONS (identical to the other 12 taxa)
# =============================================================

bf_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

stage1_diag <- list()

## ants -- NB abundance / Poisson richness, LOG mediator -------------------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_sem_ants <- checkpoint(ckpt_path("S1", "ants"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
      data = data_rec$ants, cores = 4, chains = 4,
      save_pars = save_pars(all = TRUE))
})
stage1_diag$ants <- diagnose(fit_sem_ants, "ants")
rm(fit_sem_ants); gc()

## trmt -- ZI-NB abundance / ZI-Poisson richness, LOG mediator -------------
bf_abund_trmt <- bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh),
                    family = zero_inflated_negbinomial())
bf_rich_trmt  <- bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) +
                      scale(log(abundance + 1)),
                    family = zero_inflated_poisson())
fit_sem_trmt <- checkpoint(ckpt_path("S1", "trmt"), {
  gc()
  brm(bf_mean + bf_delta + bf_abund_trmt + bf_rich_trmt + set_rescor(FALSE),
      data = data_rec$trmt, cores = 4, chains = 4,
      control = list(adapt_delta = 0.95),
      save_pars = save_pars(all = TRUE))
})
stage1_diag$trmt <- diagnose(fit_sem_trmt, "trmt")
rm(fit_sem_trmt); gc()

# ---- STAGE 1 CONVERGENCE SUMMARY -------------------------------------------

stage1_summary <- bind_rows(stage1_diag) %>% arrange(desc(rhat_max))
cat("\n\n=====================================================\n")
cat("STAGE 1 COMPLETE (ants + trmt, default priors) -- convergence summary:\n")
print(as.data.frame(stage1_summary))
cat("=====================================================\n")
saveRDS(stage1_summary, file.path(out_dir, "Stage1_ants_trmt_convergence_summary.rds"))
