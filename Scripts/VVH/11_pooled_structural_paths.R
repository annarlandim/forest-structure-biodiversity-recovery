#############################################################
## VVH pipeline -- Step 5 prep: pooled-model structural paths
## (VVH-mean, VVH-delta), plot-level-only fits
##
## PROVISIONAL -- same status as the pseudo-replication question
## already on the list for Carsten, not a settled methodological
## decision. The pooled model (Step 3/4 Stage 3-4) never jointly
## models mean_vvh/delta_vvh as responses (they enter only as given
## predictors), so there is no pooled-model estimate of the
## R_RegTime->mean_vvh / R_RegTime->delta_vvh paths to report. This
## script fits those two paths on the 45 distinct Recovery-only
## plots (no taxon repetition), matching the PCA-based pipeline's
## workaround (11B_pooled_full_outputs_rec.R, "PART 0") for the
## SAME underlying problem (pseudo-replication if fit on the
## taxon-stacked long-format data). That workaround was NOT
## attributed to Carsten's sign-off in the PCA scripts -- it reads
## as the analyst's own technical fix. Flagging identically here.
##
## Functional forms are NOT new: log(R_RegTime) for mean_vvh and
## linear R_RegTime for delta_vvh were formally confirmed via LOO in
## Step 2 (Scripts/VVH/02_data_transformation.R, sections C/D), on
## this exact 45-plot dataset. The default-prior fits already exist
## as checkpoints (C_mean_log.rds, D_delta_lin.rds) and are reused
## here unchanged -- only the horseshoe-prior versions are new,
## since Step 2 only tested default priors (its purpose was
## functional-form selection, not the prior-comparison this pipeline
## needs downstream).
#############################################################

library(here)
library(dplyr)
library(brms)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

out_dir  <- here("Output/VVH/Step5_results")
ckpt_dir <- here("Output/VVH/Step5_results/checkpoints")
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

# ---- Reuse Step 2's already-confirmed default-prior fits (not refit) ------

fit_mean_plotlevel  <- readRDS(here("Output/VVH/Step2_results/checkpoints/C_mean_log.rds"))
fit_delta_plotlevel <- readRDS(here("Output/VVH/Step2_results/checkpoints/D_delta_lin.rds"))

stopifnot(nrow(fit_mean_plotlevel$data) == 45, nrow(fit_delta_plotlevel$data) == 45)

# NOTE: fit$data only retains the columns used in THAT fit's own formula
# (e.g. fit_mean_plotlevel$data has mean_vvh + R_RegTime but not delta_vvh)
# -- rebuild the full 45-plot frame from raw data instead, matching Step 2's
# exact construction, so both mean_vvh and delta_vvh are present for the
# horseshoe refits below.
exp_data <- read.csv(here("Data/Processed/exp_data.csv"))
global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))
exp_data <- exp_data %>% left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")
stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>% mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

plot_level_full <- exp_data %>%
  filter(Treatment2 != "old-growth forest", !is.na(mean_vvh)) %>%
  distinct(Plot_ID, R_RegTime, mean_vvh, delta_vvh)
stopifnot(nrow(plot_level_full) == 45)

cat("Reused Step 2 default-prior fits: mean_vvh ~ scale(log(R_RegTime)), delta_vvh ~ scale(R_RegTime), n=45\n")

# ---- NEW: horseshoe-prior versions on the SAME 45 plots --------------------

fit_mean_plotlevel_hs <- checkpoint(file.path(ckpt_dir, "structural_mean_hs.rds"), {
  gc()
  brm(mean_vvh ~ scale(log(R_RegTime)), data = plot_level_full, family = gaussian(),
      prior = prior(horseshoe(df = 3), class = "b"),
      save_pars = save_pars(all = TRUE),
      cores = 4, chains = 4, iter = 4000, warmup = 2000,
      control = list(adapt_delta = 0.99))
})

fit_delta_plotlevel_hs <- checkpoint(file.path(ckpt_dir, "structural_delta_hs.rds"), {
  gc()
  brm(delta_vvh ~ scale(R_RegTime), data = plot_level_full, family = gaussian(),
      prior = prior(horseshoe(df = 3), class = "b"),
      save_pars = save_pars(all = TRUE),
      cores = 4, chains = 4, iter = 4000, warmup = 2000,
      control = list(adapt_delta = 0.99))
})

cat("\n=== Convergence: structural plot-level fits ===\n")
cat("mean (default): Rhat max =", max(rhat(fit_mean_plotlevel), na.rm = TRUE), "\n")
cat("mean (horseshoe): Rhat max =", max(rhat(fit_mean_plotlevel_hs), na.rm = TRUE),
    "| divergences =", sum(nuts_params(fit_mean_plotlevel_hs)$Value[nuts_params(fit_mean_plotlevel_hs)$Parameter == "divergent__"]), "\n")
cat("delta (default): Rhat max =", max(rhat(fit_delta_plotlevel), na.rm = TRUE), "\n")
cat("delta (horseshoe): Rhat max =", max(rhat(fit_delta_plotlevel_hs), na.rm = TRUE),
    "| divergences =", sum(nuts_params(fit_delta_plotlevel_hs)$Value[nuts_params(fit_delta_plotlevel_hs)$Parameter == "divergent__"]), "\n")

cat("\n=== Fixed effects (these are what get reported for the pooled model's structural paths) ===\n")
cat("mean_vvh (default):\n");   print(fixef(fit_mean_plotlevel))
cat("mean_vvh (horseshoe):\n"); print(fixef(fit_mean_plotlevel_hs))
cat("delta_vvh (default):\n");   print(fixef(fit_delta_plotlevel))
cat("delta_vvh (horseshoe):\n"); print(fixef(fit_delta_plotlevel_hs))

saveRDS(list(mean_default = fit_mean_plotlevel, mean_hs = fit_mean_plotlevel_hs,
             delta_default = fit_delta_plotlevel, delta_hs = fit_delta_plotlevel_hs),
        file.path(out_dir, "structural_path_fits_PROVISIONAL.rds"))

cat("\nSTRUCTURAL PATH FITS COMPLETE. PROVISIONAL -- flag alongside the pseudo-replication\n")
cat("open question for Carsten; not a settled methodological decision.\n")
