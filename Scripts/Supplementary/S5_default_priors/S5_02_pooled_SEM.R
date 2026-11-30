#############################################################
## S5_02_pooled_SEM.R
## SI default priors: pooled main SEM and plot-level structural equations with default brms priors
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv, pca_indexes_rec.csv}
## Output: Output/Models/Simp models raw rich - REC/Pooled/{fit_pooled_sem_default_rec_simp, fit_mean_plotlevel_rec, fit_delta_plotlevel_rec}.rds
##
## Identical to 07_pooled_SEM.R except for the priors on the population-level
## coefficients (brms defaults instead of horseshoe). The exponential(2) prior on
## the shape random-effect SD is kept.
## Paths are relative to the project root via here().
#############################################################
set.seed(1212)

# ---- DATA -----------------------------------------------------------------
# Plot-level predictors are identical across taxa -> scale globally.
# Abundance spans orders of magnitude between taxa -> scale WITHIN taxon,
# so the pooled mediator coefficient is comparable across groups.

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/exp_data.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

# not including noc_insc anymore because they have no true abundance:

resp_data[["noc_insc"]] <- NULL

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


data_pooled <- bind_rows(data_rec) %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s     = as.numeric(scale(R_RegTime)),
    MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(DeltaIndex1)),
    logRegTime_s  = as.numeric(scale(log(R_RegTime)))
  )

# ---- FORMULAS -------------------------------------------------------------

bf_simp_abund <- bf(
  abundance ~ MeanIndex1_s +
    (1 + MeanIndex1_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_simp_rich <- bf(
  raw_rich ~ RegTime_s + DeltaIndex1_s + log_abund_s +
    (1 + RegTime_s + DeltaIndex1_s + log_abund_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

# structural equations: MeanIndex1 LOG in R_RegTime, DeltaIndex1 LINEAR
# (functional forms settled on the 45 plots)
bf_pooled_mean  <- bf(MeanIndex1  ~ logRegTime_s, family = gaussian())
bf_pooled_delta <- bf(DeltaIndex1 ~ RegTime_s,    family = gaussian())

#############################################################
## PLOT-LEVEL STRUCTURAL EQUATIONS (n = 45), default priors
#############################################################

plot_level <- bind_rows(data_rec) %>%
  distinct(Plot_ID, R_RegTime, MeanIndex1, DeltaIndex1) %>%
  mutate(
    RegTime_s    = as.numeric(scale(R_RegTime)),
    logRegTime_s = as.numeric(scale(log(R_RegTime)))
  )
nrow(plot_level)   # 45
fit_mean_plotlevel <- brm(
  MeanIndex1 ~ logRegTime_s,
  data = plot_level, family = gaussian(),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000
)

fit_delta_plotlevel <- brm(
  DeltaIndex1 ~ RegTime_s,
  data = plot_level, family = gaussian(),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000
)

max(brms::rhat(fit_mean_plotlevel), na.rm = TRUE)
max(brms::rhat(fit_delta_plotlevel), na.rm = TRUE)
fixef(fit_mean_plotlevel)
fixef(fit_delta_plotlevel)
#############################################################
## POOLED SEM — DEFAULT PRIORS
#############################################################

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

fit_simp_default <- brm(
  bf_pooled_mean + bf_pooled_delta + bf_simp_abund + bf_simp_rich +
    set_rescor(FALSE),
  data = data_pooled,
  prior = shape_sd_prior,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(brms::rhat(fit_simp_default), na.rm = TRUE)
sum(nuts_params(fit_simp_default)$Value[
  nuts_params(fit_simp_default)$Parameter == "divergent__"])
summary(fit_simp_default)
min(neff_ratio(fit_simp_default), na.rm = TRUE)

#############################################################
## POSTERIOR PREDICTIVE CHECKS
#############################################################

compute_pct_rank <- function(fit, resp_name, y_actual) {
  yrep    <- posterior_predict(fit, resp = resp_name)
  rep_sds <- apply(yrep, 1, stats::sd)
  mean(rep_sds < stats::sd(y_actual))
}

tibble(
  equation = c("abundance", "richness", "MeanIndex1", "DeltaIndex1"),
  pct_rank = c(
    compute_pct_rank(fit_simp_default, "abundance",   data_pooled$abundance),
    compute_pct_rank(fit_simp_default, "rawrich",     data_pooled$raw_rich),
    compute_pct_rank(fit_simp_default, "MeanIndex1",  data_pooled$MeanIndex1),
    compute_pct_rank(fit_simp_default, "DeltaIndex1", data_pooled$DeltaIndex1))
)
# Full-model reference: abundance 0.096-0.103 (borderline notable, driven
# largely by g_birds), richness 0.31-0.32, structural equations 0.47-0.50.
# Check whether dropping predictors makes abundance calibration worse.

# per group — g_birds is expected at the edge (no ZI in the pooled model)
pp_check(fit_simp_default, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_simp_default, resp = "abundance", type = "stat_grouped", group = "group", stat = "sd")
pp_check(fit_simp_default, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_simp_default, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "sd")

#############################################################
## SAVE
#############################################################

saveRDS(fit_simp_default,
        here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_pooled_sem_default_rec_simp.rds"))
saveRDS(fixef(fit_simp_default),
        here("Output", "Model selection", "Pooled", "fixef_pooled_sem_default_rec_simp.rds"))

saveRDS(fit_mean_plotlevel,
        here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_mean_plotlevel_rec.rds"))
saveRDS(fit_delta_plotlevel,
        here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_delta_plotlevel_rec.rds"))
