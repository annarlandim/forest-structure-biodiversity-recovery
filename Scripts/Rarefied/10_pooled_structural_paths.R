#############################################################
## Rarefied pipeline -- Step 6 prep: pooled-model structural paths
## (MeanIndex1, DeltaIndex1), plot-level-only fits
##
## Mirrors VVH's 11_pooled_structural_paths.R exactly (same underlying
## problem: the pooled abundance/richness models -- 04/05/08/09 -- never
## jointly model MeanIndex1/DeltaIndex1 as responses, they enter only as
## given predictors in the per-taxon SEMs. So there is no pooled-model
## estimate of the R_RegTime->MeanIndex1 / R_RegTime->DeltaIndex1 paths to
## report). PROVISIONAL -- same open-question status noted in VVH/main
## pipeline for the pseudo-replication issue; not a new methodological
## decision made here.
##
## Functional forms are NOT new: scale(log(R_RegTime)) for MeanIndex1 and
## scale(R_RegTime) for DeltaIndex1 are the forms already used unchanged
## inside every per-taxon full/simp SEM (bf_mean/bf_delta, held fixed from
## 05B_full_SEMs_rec.R). Refit here plot-level-only (no taxon repetition)
## on default AND horseshoe priors, since neither exists standalone yet
## for this pipeline's Rec-scope index file.
#############################################################

library(here)
library(dplyr)
library(brms)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

out_dir  <- here("Output/Rarefied/Step6_results")
ckpt_dir <- here("Output/Rarefied/Step6_results/checkpoints")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)

checkpoint <- function(path, expr) {
  if (file.exists(path)) {
    message("Checkpoint found, loading: ", path)
    return(readRDS(path))
  }
  result <- expr
  saveRDS(result, path)
  result
}

# ---- Plot-level frame (same join logic as 02_full_SEMs.R's data_rec, minus
# the per-taxon response merge) -------------------------------------------

exp_data    <- read.csv(here("Data/Processed/pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

plot_level_full <- pca_ind_rec %>%
  select(-R_RegTime) %>%
  rename(MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1) %>%
  filter(!Plot_ID %in% c("PR35", "CR15")) %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global), by = "Plot_ID") %>%
  filter(!is.na(MeanIndex1)) %>%
  distinct(Plot_ID, R_RegTime, MeanIndex1, DeltaIndex1)

cat("Plot-level structural-path frame: n =", nrow(plot_level_full), "distinct plots\n")

# ---- Default priors ---------------------------------------------------

fit_mean_plotlevel <- checkpoint(file.path(ckpt_dir, "structural_mean_default.rds"), {
  gc()
  brm(MeanIndex1 ~ scale(log(R_RegTime)), data = plot_level_full, family = gaussian(),
      save_pars = save_pars(all = TRUE),
      cores = 4, chains = 4, iter = 4000, warmup = 2000,
      control = list(adapt_delta = 0.95))
})

fit_delta_plotlevel <- checkpoint(file.path(ckpt_dir, "structural_delta_default.rds"), {
  gc()
  brm(DeltaIndex1 ~ scale(R_RegTime), data = plot_level_full, family = gaussian(),
      save_pars = save_pars(all = TRUE),
      cores = 4, chains = 4, iter = 4000, warmup = 2000,
      control = list(adapt_delta = 0.95))
})

# ---- Horseshoe priors ---------------------------------------------------

fit_mean_plotlevel_hs <- checkpoint(file.path(ckpt_dir, "structural_mean_hs.rds"), {
  gc()
  brm(MeanIndex1 ~ scale(log(R_RegTime)), data = plot_level_full, family = gaussian(),
      prior = prior(horseshoe(df = 3), class = "b"),
      save_pars = save_pars(all = TRUE),
      cores = 4, chains = 4, iter = 4000, warmup = 2000,
      control = list(adapt_delta = 0.99))
})

fit_delta_plotlevel_hs <- checkpoint(file.path(ckpt_dir, "structural_delta_hs.rds"), {
  gc()
  brm(DeltaIndex1 ~ scale(R_RegTime), data = plot_level_full, family = gaussian(),
      prior = prior(horseshoe(df = 3), class = "b"),
      save_pars = save_pars(all = TRUE),
      cores = 4, chains = 4, iter = 4000, warmup = 2000,
      control = list(adapt_delta = 0.99))
})

cat("\n=== Convergence: structural plot-level fits ===\n")
cat("mean (default): Rhat max =", max(rhat(fit_mean_plotlevel), na.rm = TRUE),
    "| divergences =", sum(nuts_params(fit_mean_plotlevel)$Value[nuts_params(fit_mean_plotlevel)$Parameter == "divergent__"]), "\n")
cat("mean (horseshoe): Rhat max =", max(rhat(fit_mean_plotlevel_hs), na.rm = TRUE),
    "| divergences =", sum(nuts_params(fit_mean_plotlevel_hs)$Value[nuts_params(fit_mean_plotlevel_hs)$Parameter == "divergent__"]), "\n")
cat("delta (default): Rhat max =", max(rhat(fit_delta_plotlevel), na.rm = TRUE),
    "| divergences =", sum(nuts_params(fit_delta_plotlevel)$Value[nuts_params(fit_delta_plotlevel)$Parameter == "divergent__"]), "\n")
cat("delta (horseshoe): Rhat max =", max(rhat(fit_delta_plotlevel_hs), na.rm = TRUE),
    "| divergences =", sum(nuts_params(fit_delta_plotlevel_hs)$Value[nuts_params(fit_delta_plotlevel_hs)$Parameter == "divergent__"]), "\n")

cat("\n=== Fixed effects (these are what get reported for the pooled models' structural paths) ===\n")
cat("MeanIndex1 (default):\n");   print(fixef(fit_mean_plotlevel))
cat("MeanIndex1 (horseshoe):\n"); print(fixef(fit_mean_plotlevel_hs))
cat("DeltaIndex1 (default):\n");   print(fixef(fit_delta_plotlevel))
cat("DeltaIndex1 (horseshoe):\n"); print(fixef(fit_delta_plotlevel_hs))

saveRDS(list(mean_default = fit_mean_plotlevel, mean_hs = fit_mean_plotlevel_hs,
             delta_default = fit_delta_plotlevel, delta_hs = fit_delta_plotlevel_hs),
        file.path(out_dir, "structural_path_fits_PROVISIONAL.rds"))

cat("\nSTRUCTURAL PATH FITS COMPLETE. PROVISIONAL -- flag alongside the pooled-model\n")
cat("architecture open question already noted in STATUS_TABLE.md; not a settled decision.\n")
