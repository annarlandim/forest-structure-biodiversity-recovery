#############################################################
## VVH pipeline -- Step 3, Stage 4: Pooled model, HORSESHOE PRIORS
##
## REFIT (13-taxon set, 2026-08-26): noc_insc excluded from the pooled
## stack only (per-taxon fits untouched) -- see 05_pooled_SEMs_default.R's
## header for the full rationale. Old 14-taxon fits archived as
## *_14taxa_nocinsc_superseded.rds.
##
## Prior history: ants + trmt were added earlier, matching Stage 3. The
## still-earlier 12-taxon (ants-excluded) fits are archived as
## *_12taxa_noants_superseded.rds.
##
## Same structure as Stage 3 (05_pooled_SEMs_default.R), confirmed via
## direct fit-object inspection: two separate single-equation pooled
## models (abundance, richness) -- mean_vvh_s/delta_vvh_s enter only as
## given predictors, not jointly-modeled responses (avoids
## pseudo-replication on the plot-level equations). shape ~ (1|group),
## uncorrelated (||) random slopes, adapt_delta=0.99/max_treedepth=12
## as a starting point (Stage 3 needed no escalation from these values;
## checking again here for 13 taxa + horseshoe).
##
## horseshoe(df=3) on class="b" for the pooled fixed-effect slopes
## (RegTime_s, mean_vvh_s, delta_vvh_s[, log_abund_s]).
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Stage 3) -----------------------------------------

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

# 13-taxon set -- noc_insc EXCLUDED from the pooled stack (2026-08-26 user
# decision, applies identically to VVH and Rarefied; per-taxon noc_insc
# fits are untouched). Dropped from resp_data before Map(), not just
# excluded from interpretation downstream. See 05_pooled_SEMs_default.R's
# header for the full rationale and the cor_test/zero-inflation rechecks
# (not repeated per prior type -- run once, in the default-prior script).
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

cat("=== Taxa included in pooled model ===\n", paste(names(data_rec), collapse=", "), "\n")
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

# ---- Checkpointing --------------------------------------------------------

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

#############################################################
## POOLED ABUNDANCE MODEL, horseshoe priors
#############################################################

fit_pooled_abund_hs <- checkpoint(ckpt_path("S4", "abund"), {
  gc()
  brm(
    bf(abundance ~ RegTime_s + mean_vvh_s + delta_vvh_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = c(
      prior(horseshoe(df = 3), class = "b"),
      prior(exponential(2), class = "sd", dpar = "shape")
    ),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled ABUNDANCE model (horseshoe) convergence ===\n")
cat("Rhat max:", max(rhat(fit_pooled_abund_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund_hs), na.rm = TRUE), "\n")
n_treedepth_a <- sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_a, "\n")

#############################################################
## POOLED RICHNESS MODEL, horseshoe priors
#############################################################

fit_pooled_rich_hs <- checkpoint(ckpt_path("S4", "rich"), {
  gc()
  brm(
    bf(raw_rich ~ RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s +
         (1 + RegTime_s + mean_vvh_s + delta_vvh_s + log_abund_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = c(
      prior(horseshoe(df = 3), class = "b"),
      prior(exponential(2), class = "sd", dpar = "shape")
    ),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled RICHNESS model (horseshoe) convergence ===\n")
cat("Rhat max:", max(rhat(fit_pooled_rich_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich_hs), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SUMMARY -------------------------------------------------------------

stage4_summary <- tibble(
  model = c("abundance", "richness"),
  rhat_max = c(max(rhat(fit_pooled_abund_hs), na.rm = TRUE), max(rhat(fit_pooled_rich_hs), na.rm = TRUE)),
  divergences = c(sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "divergent__"]),
                   sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "divergent__"])),
  min_neff_ratio = c(min(neff_ratio(fit_pooled_abund_hs), na.rm = TRUE), min(neff_ratio(fit_pooled_rich_hs), na.rm = TRUE)),
  n_max_treedepth = c(n_treedepth_a, n_treedepth_r)
)
cat("\n\n=====================================================\n")
cat("STAGE 4 COMPLETE (pooled, horseshoe priors) -- convergence summary:\n")
print(as.data.frame(stage4_summary))
cat("=====================================================\n")
saveRDS(stage4_summary, file.path(out_dir, "Stage4_convergence_summary.rds"))
