#############################################################
## S2_01_assemblage_SEMs.R
## SI land-use legacy: plot-level structural equations and assemblage-specific SEMs with legacy (cacao vs pasture) added to every equation
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv, pca_indexes_rec.csv}
## Output: Output/Legacy/{fit_struct_legacy.rds, fits/fit_struct_nolegacy_hs.rds, fits/fit_simp_sem_hs_rec_*_legacy.rds}
##
## Same models as 06_assemblage_SEMs.R (hypothesis-specified, horseshoe priors)
## with + scale(Legacy01) in all four equations. Legacy01: 0 = cacao, 1 = pasture,
## from Treatment2. Seeds are fixed per model so the legacy fits are reproducible.
## Paths are relative to the project root via here().
#############################################################
#############################################################
## LEGACY SENSITIVITY ANALYSIS
## Abundance spec MATCHES THE MAIN FITS (06_assemblage_SEMs.R):
##   scale(log(abundance + 1)) for most taxa, scale(abundance) for
##   bees/sbtl, linear + quadratic scale(abundance) for g_birds (ZI).
## Legacy is entered as scale(Legacy01) like all other predictors
## (horseshoe is scale-sensitive).
#############################################################

set.seed(1212)

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/exp_data.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))
resp_data[["noc_insc"]] <- NULL

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

add_legacy <- function(d) {
  d %>% mutate(Legacy01 = case_when(
    grepl("cacao",   Treatment2, ignore.case = TRUE) ~ 0,
    grepl("pasture", Treatment2, ignore.case = TRUE) ~ 1))
}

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
    filter(!is.na(MeanIndex1)) %>%
    add_legacy()
}, resp_data, names(resp_data))
stopifnot(!anyNA(bind_rows(data_rec)$Legacy01))

# plot-level data (45 recovery plots), global-rank R_RegTime as in the SEMs
plot_data <- pca_ind_rec %>%
  select(-R_RegTime) %>%
  filter(!Plot_ID %in% c("PR35", "CR15")) %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
            by = "Plot_ID") %>%
  add_legacy()

hs_prior_biv <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich"),
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1")
)

dir.create(here("Output", "Legacy", "fits"), showWarnings = FALSE, recursive = TRUE)

#############################################################
## PLOT-LEVEL STRUCTURAL EQUATIONS (45 plots): time (+ legacy)
## Horseshoe, same time forms as the main model. The no-legacy
## version is the comparison baseline in Table S4.
#############################################################

sd45 <- plot_data %>% rename(MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1)
stopifnot(nrow(sd45) == 45)

hs_struct <- c(prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
               prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1"))

fit_struct_nolegacy <- brm(
  bf(MeanIndex1 ~ scale(log(R_RegTime)), family = gaussian()) +
    bf(DeltaIndex1 ~ scale(R_RegTime), family = gaussian()) + set_rescor(FALSE),
  data = sd45, prior = hs_struct, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1313
)

fit_struct_legacy <- brm(
  bf(MeanIndex1 ~ scale(log(R_RegTime)) + scale(Legacy01), family = gaussian()) +
    bf(DeltaIndex1 ~ scale(R_RegTime) + scale(Legacy01), family = gaussian()) + set_rescor(FALSE),
  data = sd45, prior = hs_struct, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1312
)
max(brms::rhat(fit_struct_legacy), na.rm = TRUE)
sum(nuts_params(fit_struct_legacy)$Value[nuts_params(fit_struct_legacy)$Parameter == "divergent__"])
fixef(fit_struct_legacy)

saveRDS(fit_struct_nolegacy, here("Output/Legacy/fits/fit_struct_nolegacy_hs.rds"))
saveRDS(fit_struct_legacy,   here("Output/Legacy/fit_struct_legacy.rds"))

#############################################################
## ASSEMBLAGE-SPECIFIC SEMs + LEGACY
#############################################################

bf_mean_leg  <- bf(MeanIndex1  ~ scale(log(R_RegTime)) + scale(Legacy01), family = gaussian())
bf_delta_leg <- bf(DeltaIndex1 ~ scale(R_RegTime) + scale(Legacy01),       family = gaussian())

hs_prior_moths <- c(
  hs_prior_biv,
  prior(normal(2.5, 2), class = "shape", resp = "rawrich", lb = 0)
)

# ---- ants ---------------------------------------------------------------
bf_abund_ants_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                    family = negbinomial())
bf_rich_ants_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance+1)) + scale(Legacy01),
                    family = poisson())
fit_leg_ants <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_ants_leg + bf_rich_ants_leg + set_rescor(FALSE),
  data = data_rec$ants, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1213
)
max(brms::rhat(fit_leg_ants), na.rm = TRUE)
sum(nuts_params(fit_leg_ants)$Value[nuts_params(fit_leg_ants)$Parameter == "divergent__"])
saveRDS(fit_leg_ants, here("Output/Legacy/fits/fit_simp_sem_hs_rec_ants_legacy.rds"))
rm(fit_leg_ants); gc()

# ---- bats ---------------------------------------------------------------
bf_abund_bats_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                    family = negbinomial())
bf_rich_bats_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)) + scale(Legacy01),
                    family = poisson())
fit_leg_bats <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_bats_leg + bf_rich_bats_leg + set_rescor(FALSE),
  data = data_rec$bats, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1214
)
max(brms::rhat(fit_leg_bats), na.rm = TRUE)
sum(nuts_params(fit_leg_bats)$Value[nuts_params(fit_leg_bats)$Parameter == "divergent__"])
saveRDS(fit_leg_bats, here("Output/Legacy/fits/fit_simp_sem_hs_rec_bats_legacy.rds"))
rm(fit_leg_bats); gc()

# ---- bees ---------------------------------------------------------------
bf_abund_bees_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                    family = negbinomial())
bf_rich_bees_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance) + scale(Legacy01),
                    family = negbinomial())
fit_leg_bees <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_bees_leg + bf_rich_bees_leg + set_rescor(FALSE),
  data = data_rec$bees, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1215
)
max(brms::rhat(fit_leg_bees), na.rm = TRUE)
sum(nuts_params(fit_leg_bees)$Value[nuts_params(fit_leg_bees)$Parameter == "divergent__"])
saveRDS(fit_leg_bees, here("Output/Legacy/fits/fit_simp_sem_hs_rec_bees_legacy.rds"))
rm(fit_leg_bees); gc()

# ---- dbtl ---------------------------------------------------------------
bf_abund_dbtl_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                    family = negbinomial())
bf_rich_dbtl_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)) + scale(Legacy01),
                    family = poisson())
fit_leg_dbtl <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_dbtl_leg + bf_rich_dbtl_leg + set_rescor(FALSE),
  data = data_rec$dbtl, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1216
)
max(brms::rhat(fit_leg_dbtl), na.rm = TRUE)
sum(nuts_params(fit_leg_dbtl)$Value[nuts_params(fit_leg_dbtl)$Parameter == "divergent__"])
saveRDS(fit_leg_dbtl, here("Output/Legacy/fits/fit_simp_sem_hs_rec_dbtl_legacy.rds"))
rm(fit_leg_dbtl); gc()

# ---- sbtl ---------------------------------------------------------------
bf_abund_sbtl_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                    family = negbinomial())
bf_rich_sbtl_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance) + scale(Legacy01),
                    family = poisson())
fit_leg_sbtl <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_sbtl_leg + bf_rich_sbtl_leg + set_rescor(FALSE),
  data = data_rec$sbtl, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1217
)
max(brms::rhat(fit_leg_sbtl), na.rm = TRUE)
sum(nuts_params(fit_leg_sbtl)$Value[nuts_params(fit_leg_sbtl)$Parameter == "divergent__"])
saveRDS(fit_leg_sbtl, here("Output/Legacy/fits/fit_simp_sem_hs_rec_sbtl_legacy.rds"))
rm(fit_leg_sbtl); gc()

# ---- frogs --------------------------------------------------------------
bf_abund_frogs_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                     family = negbinomial())
bf_rich_frogs_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)) + scale(Legacy01),
                     family = poisson())
fit_leg_frogs <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_frogs_leg + bf_rich_frogs_leg + set_rescor(FALSE),
  data = data_rec$frogs, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1218
)
max(brms::rhat(fit_leg_frogs), na.rm = TRUE)
sum(nuts_params(fit_leg_frogs)$Value[nuts_params(fit_leg_frogs)$Parameter == "divergent__"])
saveRDS(fit_leg_frogs, here("Output/Legacy/fits/fit_simp_sem_hs_rec_frogs_legacy.rds"))
rm(fit_leg_frogs); gc()

# ---- ll_art -------------------------------------------------------------
bf_abund_llart_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                     family = negbinomial())
bf_rich_llart_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)) + scale(Legacy01),
                     family = poisson())
fit_leg_llart <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_llart_leg + bf_rich_llart_leg + set_rescor(FALSE),
  data = data_rec$ll_art, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1219
)
max(brms::rhat(fit_leg_llart), na.rm = TRUE)
sum(nuts_params(fit_leg_llart)$Value[nuts_params(fit_leg_llart)$Parameter == "divergent__"])
saveRDS(fit_leg_llart, here("Output/Legacy/fits/fit_simp_sem_hs_rec_llart_legacy.rds"))
rm(fit_leg_llart); gc()

# ---- moths --------------------------------------------------------------
bf_abund_moths_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                     family = negbinomial())
bf_rich_moths_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)) + scale(Legacy01),
                     family = negbinomial())
fit_leg_moths <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_moths_leg + bf_rich_moths_leg + set_rescor(FALSE),
  data = data_rec$moths, prior = hs_prior_moths,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1220
)
max(brms::rhat(fit_leg_moths), na.rm = TRUE)
sum(nuts_params(fit_leg_moths)$Value[nuts_params(fit_leg_moths)$Parameter == "divergent__"])
saveRDS(fit_leg_moths, here("Output/Legacy/fits/fit_simp_sem_hs_rec_moths_legacy.rds"))
rm(fit_leg_moths); gc()

# ---- f_birds ------------------------------------------------------------
bf_abund_fbirds_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                      family = negbinomial())
bf_rich_fbirds_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)) + scale(Legacy01),
                      family = poisson())
fit_leg_fbirds <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_fbirds_leg + bf_rich_fbirds_leg + set_rescor(FALSE),
  data = data_rec$f_birds, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1221
)
max(brms::rhat(fit_leg_fbirds), na.rm = TRUE)
sum(nuts_params(fit_leg_fbirds)$Value[nuts_params(fit_leg_fbirds)$Parameter == "divergent__"])
saveRDS(fit_leg_fbirds, here("Output/Legacy/fits/fit_simp_sem_hs_rec_fbirds_legacy.rds"))
rm(fit_leg_fbirds); gc()

# ---- g_birds ------------------------------------------------------------
bf_abund_gbirds_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(abundance) + I(scale(abundance)^2) + scale(Legacy01),
                      family = zero_inflated_poisson())
fit_leg_gbirds <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_gbirds_leg + bf_rich_gbirds_leg + set_rescor(FALSE),
  data = data_rec$g_birds, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.999, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1222
)
max(brms::rhat(fit_leg_gbirds), na.rm = TRUE)
sum(nuts_params(fit_leg_gbirds)$Value[nuts_params(fit_leg_gbirds)$Parameter == "divergent__"])
saveRDS(fit_leg_gbirds, here("Output/Legacy/fits/fit_simp_sem_hs_rec_gbirds_legacy.rds"))
rm(fit_leg_gbirds); gc()

# ---- g_mmls -------------------------------------------------------------
bf_abund_gmmls_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                     family = negbinomial())
bf_rich_gmmls_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)) + scale(Legacy01),
                     family = poisson())
fit_leg_gmmls <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_gmmls_leg + bf_rich_gmmls_leg + set_rescor(FALSE),
  data = data_rec$g_mmls, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1223
)
max(brms::rhat(fit_leg_gmmls), na.rm = TRUE)
sum(nuts_params(fit_leg_gmmls)$Value[nuts_params(fit_leg_gmmls)$Parameter == "divergent__"])
saveRDS(fit_leg_gmmls, here("Output/Legacy/fits/fit_simp_sem_hs_rec_gmmls_legacy.rds"))
rm(fit_leg_gmmls); gc()

# ---- sdlngs -------------------------------------------------------------
bf_abund_sdlngs_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                      family = negbinomial())
bf_rich_sdlngs_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)) + scale(Legacy01),
                      family = poisson())
fit_leg_sdlngs <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_sdlngs_leg + bf_rich_sdlngs_leg + set_rescor(FALSE),
  data = data_rec$sdlngs, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1224
)
max(brms::rhat(fit_leg_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_leg_sdlngs)$Value[nuts_params(fit_leg_sdlngs)$Parameter == "divergent__"])
saveRDS(fit_leg_sdlngs, here("Output/Legacy/fits/fit_simp_sem_hs_rec_sdlngs_legacy.rds"))
rm(fit_leg_sdlngs); gc()

# ---- trmt ---------------------------------------------------------------
bf_abund_trmt_leg <- bf(abundance ~ scale(MeanIndex1) + scale(Legacy01),
                    family = zero_inflated_negbinomial())
bf_rich_trmt_leg  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance+1)) + scale(Legacy01),
                    family = zero_inflated_poisson())
fit_leg_trmt <- brm(
  bf_mean_leg + bf_delta_leg + bf_abund_trmt_leg + bf_rich_trmt_leg + set_rescor(FALSE),
  data = data_rec$trmt, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE), seed = 1225
)
max(brms::rhat(fit_leg_trmt), na.rm = TRUE)
sum(nuts_params(fit_leg_trmt)$Value[nuts_params(fit_leg_trmt)$Parameter == "divergent__"])
saveRDS(fit_leg_trmt, here("Output/Legacy/fits/fit_simp_sem_hs_rec_trmt_legacy.rds"))
rm(fit_leg_trmt); gc()
