#############################################################
## VVH pipeline -- Step 4, Stage 3: Pooled SIMPLIFIED model, DEFAULT PRIORS
##
## Same structure/conventions as Step 3's pooled model (05_pooled_SEMs_
## default.R): two separate single-equation pooled models, mean_vvh_s/
## delta_vvh_s/log_abund_s as given predictors (not jointly modeled),
## shape ~ (1|group) with exponential(2), uncorrelated (||) random
## slopes, adapt_delta=0.99/max_treedepth=12 as a starting point.
##
## Simplified spec: abundance ~ mean_vvh_s only (R_RegTime_s, delta_vvh_s
## dropped). richness ~ RegTime_s + delta_vvh_s + log_abund_s (mean_vvh_s
## dropped).
##
## REFIT (13-taxon set, 2026-08-26): noc_insc excluded from the pooled
## stack only (per-taxon fits untouched, all other taxa unaffected) --
## see 05_pooled_SEMs_default.R's header for the full rationale, including
## the zero-inflation formal test (run once there, not repeated per
## simplified/full spec since it's a family-level decision). The
## correlated-vs-uncorrelated random-slopes check IS re-run below for this
## simplified formula's own random-effect structure, since it has fewer
## terms than the full model's and was never assumed to transfer.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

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
exp_data <- exp_data %>% left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

resp_data[["noc_insc"]] <- NULL

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data, names(resp_data))

cat("=== Taxa included in pooled simplified model ===\n", paste(names(data_rec), collapse = ", "), "\n")
cat("N taxa:", length(data_rec), "(expect 13, noc_insc excluded)\n")
stopifnot(!"noc_insc" %in% names(data_rec))

data_rec_long <- bind_rows(data_rec)

data_pooled <- data_rec_long %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s   = as.numeric(scale(R_RegTime)),
    mean_vvh_s  = as.numeric(scale(mean_vvh)),
    delta_vvh_s = as.numeric(scale(delta_vvh))
  )

cat("=== data_pooled: n_distinct(group) =", dplyr::n_distinct(data_pooled$group),
    "| nrow =", nrow(data_pooled), "(expect 13 groups, noc_insc excluded) ===\n")
stopifnot(dplyr::n_distinct(data_pooled$group) == 13, !"noc_insc" %in% unique(data_pooled$group))

# ---- Checkpointing ---------------------------------------------------------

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

#############################################################
## SANITY CHECK -- correlated vs uncorrelated random slopes
## (richness equation, simplified structure: fewer random-slope terms
## now that mean_vvh_s is dropped -- re-check rather than assume)
#############################################################

fit_cor_test <- checkpoint(ckpt_path("S3", "cortest"), {
  gc()
  brm(
    bf(raw_rich ~ RegTime_s + delta_vvh_s + log_abund_s +
         (1 + RegTime_s + delta_vvh_s + log_abund_s | group),
       family = negbinomial()),
    data = data_pooled,
    cores = 4, chains = 4, iter = 1000, warmup = 500,
    control = list(adapt_delta = 0.9)
  )
})

cat("\n=== Correlated-slopes sanity check (simplified richness) ===\n")
cat("Rhat max:", max(rhat(fit_cor_test), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_cor_test)$Value[nuts_params(fit_cor_test)$Parameter == "divergent__"]), "\n")
cor_summary <- summary(fit_cor_test)$random$group
print(cor_summary)
saveRDS(cor_summary, file.path(out_dir, "Stage3_cortest_summary.rds"))
rm(fit_cor_test); gc()

#############################################################
## POOLED ABUNDANCE MODEL (simplified: mean_vvh_s only), default priors
#############################################################

fit_pooled_abund <- checkpoint(ckpt_path("S3", "abund"), {
  gc()
  brm(
    bf(abundance ~ mean_vvh_s + (1 + mean_vvh_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled ABUNDANCE model (simplified, default priors) ===\n")
cat("Rhat max:", max(rhat(fit_pooled_abund), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund), na.rm = TRUE), "\n")
n_treedepth <- sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth, "\n")

#############################################################
## POOLED RICHNESS MODEL (simplified: mean_vvh_s dropped), default priors
#############################################################

fit_pooled_rich <- checkpoint(ckpt_path("S3", "rich"), {
  gc()
  brm(
    bf(raw_rich ~ RegTime_s + delta_vvh_s + log_abund_s +
         (1 + RegTime_s + delta_vvh_s + log_abund_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled RICHNESS model (simplified, default priors) ===\n")
cat("Rhat max:", max(rhat(fit_pooled_rich), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SUMMARY ----------------------------------------------------------

stage3_summary <- tibble(
  model = c("abundance", "richness"),
  rhat_max = c(max(rhat(fit_pooled_abund), na.rm = TRUE), max(rhat(fit_pooled_rich), na.rm = TRUE)),
  divergences = c(sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]),
                   sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"])),
  min_neff_ratio = c(min(neff_ratio(fit_pooled_abund), na.rm = TRUE), min(neff_ratio(fit_pooled_rich), na.rm = TRUE)),
  n_max_treedepth = c(n_treedepth, n_treedepth_r)
)
cat("\n\n=====================================================\n")
cat("STEP 4 STAGE 3 COMPLETE (pooled simplified, default priors, 13 taxa, noc_insc excluded):\n")
print(as.data.frame(stage3_summary))
cat("=====================================================\n")
saveRDS(stage3_summary, file.path(out_dir, "Stage3_convergence_summary.rds"))
