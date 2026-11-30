#############################################################
## S3_01_assemblage_SEMs.R
## SI rarefied richness: assemblage-specific SEMs (hypothesis-specified, horseshoe priors) with rarefied richness (rr_rich_mn) as the response
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv, pca_indexes_rec.csv}
## Output: Output/Rarefied/Models/fit_simp_sem_hs_rare_*.rds
##
## Same structure as 06_assemblage_SEMs.R: abundance ~ scale(MeanIndex1);
## richness ~ scale(R_RegTime) + scale(DeltaIndex1) + the taxon's mediator.
## Richness families re-selected for the continuous rarefied response
## (gaussian / skew_normal). 11 assemblages: termites and ground-dwelling
## birds excluded (rarefaction collapse under zero inflation).
## Paths are relative to the project root via here().
#############################################################
set.seed(1212)

# ---- DATA --------------------------------------------------------------------

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/exp_data.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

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

bf_mean  <- bf(MeanIndex1  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime),       family = gaussian())

prior_horseshoe <- c(
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rrrichmn")
)

# ---- ants -- NB / skew_normal, linear mediator --------------------------
bf_abund_ants <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_ants  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = skew_normal())
fit_hs_ants <- brm(
  bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
  data = data_rec$ants, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_ants), na.rm = TRUE)
sum(nuts_params(fit_hs_ants)$Value[nuts_params(fit_hs_ants)$Parameter == "divergent__"])

# ---- bats -- NB / gaussian, LOG mediator --------------------------------
bf_abund_bats <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_bats  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = gaussian())
fit_hs_bats <- brm(
  bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
  data = data_rec$bats, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_bats), na.rm = TRUE)
sum(nuts_params(fit_hs_bats)$Value[nuts_params(fit_hs_bats)$Parameter == "divergent__"])

# ---- bees -- NB / gaussian, linear mediator -----------------------------
bf_abund_bees <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_bees  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_hs_bees <- brm(
  bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
  data = data_rec$bees, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_bees), na.rm = TRUE)
sum(nuts_params(fit_hs_bees)$Value[nuts_params(fit_hs_bees)$Parameter == "divergent__"])

# ---- dbtl -- NB / skew_normal, LOG mediator -----------------------------
bf_abund_dbtl <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_dbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = skew_normal())
fit_hs_dbtl <- brm(
  bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
  data = data_rec$dbtl, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_dbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_dbtl)$Value[nuts_params(fit_hs_dbtl)$Parameter == "divergent__"])

# ---- sbtl -- NB / gaussian, linear mediator -----------------------------
bf_abund_sbtl <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_sbtl  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = gaussian())
fit_hs_sbtl <- brm(
  bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
  data = data_rec$sbtl, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_sbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_sbtl)$Value[nuts_params(fit_hs_sbtl)$Parameter == "divergent__"])

# ---- frogs -- NB / gaussian, LOG mediator (n = 30) ----------------------
bf_abund_frogs <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_frogs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_hs_frogs <- brm(
  bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
  data = data_rec$frogs, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_frogs), na.rm = TRUE)
sum(nuts_params(fit_hs_frogs)$Value[nuts_params(fit_hs_frogs)$Parameter == "divergent__"])

# ---- ll_art -- NB / skew_normal, LOG mediator (n = 22, thin) ------------
bf_abund_llart <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_llart  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_hs_llart <- brm(
  bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
  data = data_rec$ll_art, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_llart), na.rm = TRUE)
sum(nuts_params(fit_hs_llart)$Value[nuts_params(fit_hs_llart)$Parameter == "divergent__"])

# ---- moths -- NB / skew_normal, LOG mediator ----------------------------
bf_abund_moths <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_moths  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = skew_normal())
fit_hs_moths <- brm(
  bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
  data = data_rec$moths, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_moths), na.rm = TRUE)
sum(nuts_params(fit_hs_moths)$Value[nuts_params(fit_hs_moths)$Parameter == "divergent__"])

# ---- f_birds -- NB / gaussian, LOG mediator -----------------------------
bf_abund_fbirds <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_fbirds  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_hs_fbirds <- brm(
  bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
  data = data_rec$f_birds, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_fbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_fbirds)$Value[nuts_params(fit_hs_fbirds)$Parameter == "divergent__"])

# ---- g_mmls -- NB / gaussian, LOG mediator ------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_gmmls  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = gaussian())
fit_hs_gmmls <- brm(
  bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
  data = data_rec$g_mmls, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_gmmls), na.rm = TRUE)
sum(nuts_params(fit_hs_gmmls)$Value[nuts_params(fit_hs_gmmls)$Parameter == "divergent__"])

# ---- sdlngs -- NB / gaussian, LOG mediator (n = 24) ---------------------
bf_abund_sdlngs <- bf(abundance ~ scale(MeanIndex1), family = negbinomial())
bf_rich_sdlngs  <- bf(rr_rich_mn ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = gaussian())
fit_hs_sdlngs <- brm(
  bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
  data = data_rec$sdlngs, prior = prior_horseshoe, cores = 4, chains = 4,
  control = list(adapt_delta = 0.99),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_hs_sdlngs)$Value[nuts_params(fit_hs_sdlngs)$Parameter == "divergent__"])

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
  gmmls = fit_hs_gmmls,
  sdlngs = fit_hs_sdlngs
)

tibble(
  taxon       = names(hs_fits),
  rhat_max    = map_dbl(hs_fits, ~ max(brms::rhat(.x), na.rm = TRUE)),
  divergences = map_dbl(hs_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"])),
  min_neff    = map_dbl(hs_fits, ~ min(neff_ratio(.x), na.rm = TRUE))
) %>% arrange(desc(rhat_max))

# ---- SAVE --------------------------------------------------------------------

dir.create(here("Output/Rarefied/Models"), showWarnings = FALSE, recursive = TRUE)

for (taxon in names(hs_fits)) {
  saveRDS(hs_fits[[taxon]],
          here("Output/Rarefied/Models", paste0("fit_simp_sem_hs_rare_", taxon, ".rds")))
}
