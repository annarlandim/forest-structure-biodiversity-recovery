#############################################################
## S4_01_assemblage_SEMs.R
## SI single structural variable: assemblage-specific SEMs (hypothesis-specified, horseshoe priors) with vertical vegetation heterogeneity (VVH) replacing the PCA indices
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv}
## Output: Output/VVH/Models/fit_simp_sem_hs_vvh_*.rds
##
## mean_vvh replaces the amount of structure (MeanIndex1) and delta_vvh replaces
## structural heterogeneity (DeltaIndex1). Families and mediator forms re-selected
## for this predictor set. 13 assemblages, 45 recovery plots.
## Paths are relative to the project root via here().
#############################################################
set.seed(1212)

# ---- DATA --------------------------------------------------------------------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))

resp_data[["noc_insc"]] <- NULL

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))
exp_data <- exp_data %>% left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

# PA54 and PA58 have no vegetation (mean_vvh = 0), so their dispersion is set to 0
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

prior_horseshoe <- c(
  prior(horseshoe(df = 3), class = "b", resp = "meanvvh"),
  prior(horseshoe(df = 3), class = "b", resp = "deltavvh"),
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)

bf_mean  <- bf(mean_vvh  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(delta_vvh ~ scale(R_RegTime),       family = gaussian())

# ---- ants ---------------------------------------------------------------
bf_abund_ants <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit_hs_ants <- brm(
  bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
  data = data_rec$ants, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_ants), na.rm = TRUE)
sum(nuts_params(fit_hs_ants)$Value[nuts_params(fit_hs_ants)$Parameter == "divergent__"])

# ---- bats ---------------------------------------------------------------
bf_abund_bats <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit_hs_bats <- brm(
  bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
  data = data_rec$bats, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_bats), na.rm = TRUE)
sum(nuts_params(fit_hs_bats)$Value[nuts_params(fit_hs_bats)$Parameter == "divergent__"])

# ---- bees ---------------------------------------------------------------
bf_abund_bees <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())  # corrected 2026-08-20 (VVH family re-check)
fit_hs_bees <- brm(
  bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
  data = data_rec$bees, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_bees), na.rm = TRUE)
sum(nuts_params(fit_hs_bees)$Value[nuts_params(fit_hs_bees)$Parameter == "divergent__"])

# ---- dbtl ---------------------------------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit_hs_dbtl <- brm(
  bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
  data = data_rec$dbtl, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_dbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_dbtl)$Value[nuts_params(fit_hs_dbtl)$Parameter == "divergent__"])

# ---- sbtl ---------------------------------------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit_hs_sbtl <- brm(
  bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
  data = data_rec$sbtl, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_sbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_sbtl)$Value[nuts_params(fit_hs_sbtl)$Parameter == "divergent__"])

# ---- frogs (n=30) -------------------------------------------------------
bf_abund_frogs <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit_hs_frogs <- brm(
  bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
  data = data_rec$frogs, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_frogs), na.rm = TRUE)
sum(nuts_params(fit_hs_frogs)$Value[nuts_params(fit_hs_frogs)$Parameter == "divergent__"])

# ---- ll_art (n=22) ------------------------------------------------------
bf_abund_llart <- bf(abundance ~ scale(mean_vvh), family = negbinomial())  # re-corrected 2026-08-20 (VVH family re-check) (an earlier poisson call was miscalibrated)
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit_hs_llart <- brm(
  bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
  data = data_rec$ll_art, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_llart), na.rm = TRUE)
sum(nuts_params(fit_hs_llart)$Value[nuts_params(fit_hs_llart)$Parameter == "divergent__"])

# ---- moths --------------------------------------------------------------
bf_abund_moths <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = negbinomial())
fit_hs_moths <- brm(
  bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
  data = data_rec$moths, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_moths), na.rm = TRUE)
sum(nuts_params(fit_hs_moths)$Value[nuts_params(fit_hs_moths)$Parameter == "divergent__"])

# ---- f_birds ------------------------------------------------------------
bf_abund_fbirds <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit_hs_fbirds <- brm(
  bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
  data = data_rec$f_birds, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_fbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_fbirds)$Value[nuts_params(fit_hs_fbirds)$Parameter == "divergent__"])

# ---- g_birds ------------------------------------------------------------
bf_abund_gbirds <- bf(abundance ~ scale(mean_vvh), family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)) + I(scale(log(abundance + 1))^2), family = zero_inflated_poisson())  # corrected 2026-08-20 (VVH family re-check)
fit_hs_gbirds <- brm(
  bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
  data = data_rec$g_birds, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_gbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_gbirds)$Value[nuts_params(fit_hs_gbirds)$Parameter == "divergent__"])

# ---- g_mmls -------------------------------------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(abundance), family = poisson())
fit_hs_gmmls <- brm(
  bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
  data = data_rec$g_mmls, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_gmmls), na.rm = TRUE)
sum(nuts_params(fit_hs_gmmls)$Value[nuts_params(fit_hs_gmmls)$Parameter == "divergent__"])

# ---- sdlngs (n=24) ------------------------------------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(mean_vvh), family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = poisson())
fit_hs_sdlngs <- brm(
  bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
  data = data_rec$sdlngs, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_hs_sdlngs)$Value[nuts_params(fit_hs_sdlngs)$Parameter == "divergent__"])

# ---- trmt LOG mediator retained -----------------------------------------
bf_abund_trmt <- bf(abundance ~ scale(mean_vvh), family = zero_inflated_negbinomial())
bf_rich_trmt  <- bf(raw_rich ~ scale(R_RegTime) + scale(delta_vvh) + scale(log(abundance + 1)), family = zero_inflated_poisson())
fit_hs_trmt <- brm(
  bf_mean + bf_delta + bf_abund_trmt + bf_rich_trmt + set_rescor(FALSE),
  data = data_rec$trmt, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99), save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_trmt), na.rm = TRUE)
sum(nuts_params(fit_hs_trmt)$Value[nuts_params(fit_hs_trmt)$Parameter == "divergent__"])

# ---- CONVERGENCE SUMMARY ---------------------------------------------------

hs_fits <- list(
  ants = fit_hs_ants,
  bats = fit_hs_bats,
  bees = fit_hs_bees,
  dbtl = fit_hs_dbtl,
  sbtl = fit_hs_sbtl,
  frogs = fit_hs_frogs,
  llart = fit_hs_llart,
  moths = fit_hs_moths,
  fbirds = fit_hs_fbirds,
  gbirds = fit_hs_gbirds,
  gmmls = fit_hs_gmmls,
  sdlngs = fit_hs_sdlngs,
  trmt = fit_hs_trmt
)

tibble(
  taxon       = names(hs_fits),
  rhat_max    = map_dbl(hs_fits, ~ max(brms::rhat(.x), na.rm = TRUE)),
  divergences = map_dbl(hs_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"])),
  min_neff    = map_dbl(hs_fits, ~ min(neff_ratio(.x), na.rm = TRUE))
) %>% arrange(desc(rhat_max))

# ---- SAVE --------------------------------------------------------------------

dir.create(here("Output/VVH/Models"), showWarnings = FALSE, recursive = TRUE)

for (taxon in names(hs_fits)) {
  saveRDS(hs_fits[[taxon]],
          here("Output/VVH/Models", paste0("fit_simp_sem_hs_vvh_", taxon, ".rds")))
}
