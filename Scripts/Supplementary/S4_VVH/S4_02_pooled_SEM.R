#############################################################
## S4_02_pooled_SEM.R
## SI single structural variable (VVH): pooled hypothesis-specified models and plot-level structural equations, horseshoe priors
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv}
## Output: Output/VVH/Models/{fit_pooled_simp_hs_vvh_abund, fit_pooled_simp_hs_vvh_rich, fit_mean_plotlevel_hs_vvh, fit_delta_plotlevel_hs_vvh}.rds
##
## Two single-equation pooled models (negbinomial + shape ~ (1|group)), uncorrelated (||)
## random slopes. The structural paths (time -> mean_vvh, time -> delta_vvh) are fitted
## separately on the 45 plots (pseudo-replication, as in 07_pooled_SEM.R).
## Paths are relative to the project root via here().
#############################################################
set.seed(1212)

# ---- DATA --------------------------------------------------------------------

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
    "| nrow =", nrow(data_pooled), "(expect 13 groups) ===\n")
stopifnot(dplyr::n_distinct(data_pooled$group) == 13)

#############################################################
## PLOT-LEVEL STRUCTURAL EQUATIONS (n = 45), horseshoe priors
#############################################################

plot_level_full <- exp_data %>%
  filter(Treatment2 != "old-growth forest", !is.na(mean_vvh)) %>%
  distinct(Plot_ID, R_RegTime, mean_vvh, delta_vvh)
stopifnot(nrow(plot_level_full) == 45)

fit_mean_plotlevel_hs <- brm(mean_vvh ~ scale(log(R_RegTime)), data = plot_level_full, family = gaussian(),
    prior = prior(horseshoe(df = 3), class = "b"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99))

fit_delta_plotlevel_hs <- brm(delta_vvh ~ scale(R_RegTime), data = plot_level_full, family = gaussian(),
    prior = prior(horseshoe(df = 3), class = "b"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99))

max(brms::rhat(fit_mean_plotlevel_hs), na.rm = TRUE)
max(brms::rhat(fit_delta_plotlevel_hs), na.rm = TRUE)
sum(nuts_params(fit_mean_plotlevel_hs)$Value[nuts_params(fit_mean_plotlevel_hs)$Parameter == "divergent__"])
sum(nuts_params(fit_delta_plotlevel_hs)$Value[nuts_params(fit_delta_plotlevel_hs)$Parameter == "divergent__"])
fixef(fit_mean_plotlevel_hs)
fixef(fit_delta_plotlevel_hs)

#############################################################
## POOLED ABUNDANCE MODEL (mean_vvh_s only), horseshoe priors
#############################################################

fit_pooled_abund_hs <- brm(
  bf(abundance ~ mean_vvh_s + (1 + mean_vvh_s || group),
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

cat("\n=== Pooled ABUNDANCE model (simplified, horseshoe) ===\n")
cat("Rhat max:", max(rhat(fit_pooled_abund_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund_hs), na.rm = TRUE), "\n")
n_treedepth_a <- sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_a, "\n")

#############################################################
## POOLED RICHNESS MODEL (mean_vvh_s dropped), horseshoe priors
#############################################################

fit_pooled_rich_hs <- brm(
  bf(raw_rich ~ RegTime_s + delta_vvh_s + log_abund_s +
       (1 + RegTime_s + delta_vvh_s + log_abund_s || group),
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

cat("\n=== Pooled RICHNESS model (simplified, horseshoe) ===\n")
cat("Rhat max:", max(rhat(fit_pooled_rich_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich_hs), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SAVE --------------------------------------------------------------------

dir.create(here("Output/VVH/Models"), showWarnings = FALSE, recursive = TRUE)
saveRDS(fit_pooled_abund_hs,    here("Output/VVH/Models/fit_pooled_simp_hs_vvh_abund.rds"))
saveRDS(fit_pooled_rich_hs,     here("Output/VVH/Models/fit_pooled_simp_hs_vvh_rich.rds"))
saveRDS(fit_mean_plotlevel_hs,  here("Output/VVH/Models/fit_mean_plotlevel_hs_vvh.rds"))
saveRDS(fit_delta_plotlevel_hs, here("Output/VVH/Models/fit_delta_plotlevel_hs_vvh.rds"))
