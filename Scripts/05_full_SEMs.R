#############################################################
## Full SEMs (joint abundance + richness, set_rescor(FALSE))
## per taxon, plus one pooled SEM across all 13 taxa
## Config locked 2026-07-12 (see 04_data_transformaiton.R + chat)
## bact excluded from study
#############################################################

resp_data <- readRDS("Data/Processed/resp_data.RDS")
str(resp_data)
exp_data <- read.csv("Data/Processed/pca_indexes.csv")
str(exp_data)

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

data_all <-Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, 
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global), 
              by = "Plot_ID")
}, resp_data, names(resp_data))

str(data_all)

# =============================================================
# PART 1 — Individual per-taxon SEMs
# =============================================================

## ants (Poisson / Poisson) --------------------------------------------
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = poisson())
data_all$ants$log_abund <- log(data_all$ants$abundance + 1)
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())
fit_sem_ants <- brm(bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
                    data = data_all$ants, cores = 4, chains = 4)
fit_sem_ants <- add_criterion(fit_sem_ants, "loo")

pp_check(fit_sem_ants, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_ants, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_ants, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_ants, resp = "rawrich", type = "stat", stat = "var")

pp_check(fit_sem_ants, resp = "rawrich", type = "dens_overlay", ndraws = 100)

saveRDS(fit_sem_ants, here("Output", "Models", "Full models raw rich", "fit_sem_ants.rds"))
saveRDS(fixef(fit_sem_ants), here("Output", "Model selection", "fixef_full_default_ants.rds"))

## bats (NB / Poisson) ---------------------------------------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
data_all$bats$log_abund <- log(data_all$bats$abundance + 1)
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())
fit_sem_bats <- brm(bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
                    data = data_all$bats, cores = 4, chains = 4)
fit_sem_bats <- add_criterion(fit_sem_bats, "loo", moment_match = TRUE)

pp_check(fit_sem_bats, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_bats, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_bats, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_bats, resp = "rawrich", type = "stat", stat = "var")

pp_check(fit_sem_bats, resp = "rawrich", type = "dens_overlay", ndraws = 100)

saveRDS(fit_sem_bats, here("Output", "Models", "Full models raw rich", "fit_sem_bats.rds"))
saveRDS(fixef(fit_sem_bats), here("Output", "Model selection", "fixef_full_default_bats.rds"))

## bees (NB / Poisson) -- raw abundance (exception) -----------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = poisson())
fit_sem_bees <- brm(bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
                    data = data_all$bees, cores = 4, chains = 4)
fit_sem_bees <- add_criterion(fit_sem_bees, "loo")

pp_check(fit_sem_bees, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_bees, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_bees, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_bees, resp = "rawrich", type = "stat", stat = "var")

saveRDS(fit_sem_bees, here("Output", "Models", "Full models raw rich", "fit_sem_bees.rds"))
saveRDS(fixef(fit_sem_bees), here("Output", "Model selection", "fixef_full_default_bees.rds"))

## dbtl (NB / Poisson) ----------------------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
data_all$dbtl$log_abund <- log(data_all$dbtl$abundance + 1)
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())
fit_sem_dbtl <- brm(bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
                    data = data_all$dbtl, cores = 4, chains = 4)
fit_sem_dbtl <- add_criterion(fit_sem_dbtl, "loo")

pp_check(fit_sem_dbtl, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_dbtl, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_dbtl, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_dbtl, resp = "rawrich", type = "stat", stat = "var")

pp_check(fit_sem_dbtl, resp = "rawrich", type = "dens_overlay", ndraws = 100)

pp_check(fit_sem_dbtl, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_dbtl, resp = "abundance", type = "stat", stat = "max")

table(data_all$dbtl$raw_rich)

saveRDS(fit_sem_dbtl, here("Output", "Models", "Full models raw rich", "fit_sem_dbtl.rds"))
saveRDS(fixef(fit_sem_dbtl), here("Output", "Model selection", "fixef_full_default_dbtl.rds"))

## sbtl (NB / Poisson) ----------------------------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
data_all$sbtl$log_abund <- log(data_all$sbtl$abundance + 1)
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())
fit_sem_sbtl <- brm(bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
                    data = data_all$sbtl, cores = 4, chains = 4)
fit_sem_sbtl <- add_criterion(fit_sem_sbtl, "loo", moment_match = TRUE)

pp_check(fit_sem_sbtl, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_sbtl, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_sbtl, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_sbtl, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_sbtl)  # look at shape_abundance (or whatever brms names it for the abundance resp)
pp_check(fit_sem_sbtl, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_sbtl, resp = "abundance", type = "stat", stat = "max")

saveRDS(fit_sem_sbtl, here("Output", "Models", "Full models raw rich", "fit_sem_sbtl.rds"))
saveRDS(fixef(fit_sem_sbtl), here("Output", "Model selection", "fixef_full_default_sbtl.rds"))

## frogs (NB / Poisson) -- raw abundance (exception) -----------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(abundance),
                     family = poisson())
fit_sem_frogs <- brm(bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
                     data = data_all$frogs, cores = 4, chains = 4)
fit_sem_frogs <- add_criterion(fit_sem_frogs, "loo", moment_match = TRUE)

pp_check(fit_sem_frogs, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_frogs, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_frogs, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_frogs, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_frogs)

pp_check(fit_sem_frogs, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_frogs, resp = "abundance", type = "stat", stat = "max")

# data_all$frogs %>% arrange(desc(abundance)) %>% 
#   select(Plot_ID, R_RegTime, abundance, raw_rich) %>% head(10)

# data_frogs_excl <- data_all$frogs[data_all$frogs$Plot_ID != "PR31", ]
# fit_rich_frogs_excl <- brm(bf_rich_frogs, data = data_frogs_excl, cores = 4, chains = 4)
# summary(fit_rich_frogs_excl)

saveRDS(fit_sem_frogs, here("Output", "Models", "Full models raw rich", "fit_sem_frogs.rds"))
saveRDS(fixef(fit_sem_frogs), here("Output", "Model selection", "fixef_full_default_frogs.rds"))

## ll_art (NB / NB) --------------------------------------------------------
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
data_all$ll_art$log_abund <- log(data_all$ll_art$abundance + 1)
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     family = negbinomial())
fit_sem_llart <- brm(bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
                     data = data_all$ll_art, cores = 4, chains = 4)
fit_sem_llart <- add_criterion(fit_sem_llart, "loo", moment_match = TRUE)

pp_check(fit_sem_llart, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_llart, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_llart, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_llart, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_llart)

pp_check(fit_sem_llart, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_llart, resp = "abundance", type = "stat", stat = "max")
# data_all$ll_art %>% arrange(desc(abundance)) %>% select(Plot_ID, R_RegTime, MeanIndex1, DeltaIndex1, abundance) %>% head(6)
# k_llart <- loo(fit_sem_llart, resp = "abundance")$diagnostics$pareto_k
# data_all$ll_art$Plot_ID[which(k_llart > 0.5)]
# k_llart[which(k_llart > 0.5)]  # see the actual k values alongside the plot IDs from before
# 
# data_llart_excl <- data_all$ll_art[data_all$ll_art$Plot_ID != "PA55", ]
# fit_sem_llart_excl <- update(fit_sem_llart, newdata = data_llart_excl)
# summary(fit_sem_llart_excl)

saveRDS(fit_sem_llart, here("Output", "Models", "Full models raw rich", "fit_sem_llart.rds"))
saveRDS(fixef(fit_sem_llart), here("Output", "Model selection", "fixef_full_default_llart.rds"))


## moths (NB / NB) -- richness eq needs adapt_delta = 0.95 -----------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
data_all$moths$log_abund <- log(data_all$moths$abundance + 1)
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     family = poisson())
fit_sem_moths <- brm(bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
                     data = data_all$moths, cores = 4, chains = 4,
                     control = list(adapt_delta = 0.95))
fit_sem_moths <- add_criterion(fit_sem_moths, "loo")

pp_check(fit_sem_moths, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_moths, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_moths, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_moths, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_moths)

pp_check(fit_sem_moths, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_moths, resp = "abundance", type = "stat", stat = "max")

saveRDS(fit_sem_moths, here("Output", "Models", "Full models raw rich", "fit_sem_moths.rds"))
saveRDS(fixef(fit_sem_moths), here("Output", "Model selection", "fixef_full_default_moths.rds"))

## f_birds (NB / Poisson) -- quadratic RegTime + MeanIndex1 (abundance eq);
## quadratic MeanIndex1 (richness eq, primary — see fbirds_lin variant below)
bf_abund_fbirds <- bf(abundance ~ scale(R_RegTime) + I(scale(R_RegTime)^2) +
                        scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
data_all$f_birds$log_abund <- log(data_all$f_birds$abundance + 1)
# bf_rich_fbirds_quad <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) +
#                             I(scale(MeanIndex1)^2) + scale(DeltaIndex1) +
#                             scale(log_abund),
#                           family = poisson())
# fit_sem_fbirds <- brm(bf_abund_fbirds + bf_rich_fbirds_quad + set_rescor(FALSE),
#                       data = data_all$f_birds, cores = 4, chains = 4)
# fit_sem_fbirds <- add_criterion(fit_sem_fbirds, "loo")

## f_birds -- linear-MeanIndex1 richness variant, for comparison only
## (kept as a standalone univariate fit since it only differs in the
##  richness equation; not re-run as a full SEM)
bf_rich_fbirds_lin <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) +
                           scale(DeltaIndex1) + scale(log_abund),
                         family = poisson())
# fit_rich_fbirds_lin <- brm(bf_rich_fbirds_lin, data = data_all$f_birds, cores = 4)
# fit_rich_fbirds_lin <- add_criterion(fit_rich_fbirds_lin, "loo")
# 
# fit_rich_fbirds_quad <- brm(bf_rich_fbirds_quad, data = data_all$f_birds, cores = 4)
# fit_rich_fbirds_quad <- add_criterion(fit_rich_fbirds_quad, "loo")
# 
# loo_compare(fit_rich_fbirds_lin, fit_rich_fbirds_quad) # no diff, so keeping linear

fit_sem_fbirds <- brm(bf_abund_fbirds + bf_rich_fbirds_lin + set_rescor(FALSE),
                      data = data_all$f_birds, cores = 4, chains = 4)
fit_sem_fbirds <- add_criterion(fit_sem_fbirds, "loo")

pp_check(fit_sem_fbirds, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_fbirds, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_fbirds, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_fbirds, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_fbirds)

pp_check(fit_sem_fbirds, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_fbirds, resp = "abundance", type = "stat", stat = "max")

saveRDS(fit_sem_fbirds, here("Output", "Models", "Full models raw rich", "fit_sem_fbirds.rds"))
saveRDS(fixef(fit_sem_fbirds), here("Output", "Model selection", "fixef_full_default_fbirds.rds"))

## g_birds (NB / Poisson) --------------------------------------------------
bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
data_all$g_birds$log_abund <- log(data_all$g_birds$abundance + 1)
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log_abund),
                      family = poisson())
fit_sem_gbirds <- brm(bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
                      data = data_all$g_birds, cores = 4, chains = 4)
fit_sem_gbirds <- add_criterion(fit_sem_gbirds, "loo", moment_match = TRUE)

pp_check(fit_sem_gbirds, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_gbirds, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_gbirds, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_gbirds, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_gbirds)

pp_check(fit_sem_gbirds, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_gbirds, resp = "abundance", type = "stat", stat = "max")

saveRDS(fit_sem_gbirds, here("Output", "Models", "Full models raw rich", "fit_sem_gbirds.rds"))
saveRDS(fixef(fit_sem_gbirds), here("Output", "Model selection", "fixef_full_default_gbirds.rds"))

## g_mmls (NB / Poisson) ---------------------------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
data_all$g_mmls$log_abund <- log(data_all$g_mmls$abundance + 1)
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     family = poisson())
fit_sem_gmmls <- brm(bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
                     data = data_all$g_mmls, cores = 4, chains = 4)
fit_sem_gmmls <- add_criterion(fit_sem_gmmls, "loo", moment_match = TRUE)

pp_check(fit_sem_gmmls, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_gmmls, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_gmmls, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_gmmls, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_gmmls)

pp_check(fit_sem_gmmls, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_gmmls, resp = "abundance", type = "stat", stat = "max")

saveRDS(fit_sem_gmmls, here("Output", "Models", "Full models raw rich", "fit_sem_gmmls.rds"))
saveRDS(fixef(fit_sem_gmmls), here("Output", "Model selection", "fixef_full_default_gmmls.rds"))

## sdlngs (NB / Poisson) -- linear (re-checked; quadratic MeanIndex1 loses) -
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
data_all$sdlngs$log_abund <- log(data_all$sdlngs$abundance + 1)
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log_abund),
                      family = poisson())
fit_sem_sdlngs <- brm(bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
                      data = data_all$sdlngs, cores = 4, chains = 4)
fit_sem_sdlngs <- add_criterion(fit_sem_sdlngs, "loo")

pp_check(fit_sem_sdlngs, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_sdlngs, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_sdlngs, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_sdlngs, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_sdlngs)

pp_check(fit_sem_sdlngs, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_sdlngs, resp = "abundance", type = "stat", stat = "max")

saveRDS(fit_sem_sdlngs, here("Output", "Models", "Full models raw rich", "fit_sem_sdlngs.rds"))
saveRDS(fixef(fit_sem_sdlngs), here("Output", "Model selection", "fixef_full_default_sdlngs.rds"))

## noc_insc (NB / NB) -------------------------------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                       family = negbinomial())
data_all$noc_insc$log_abund <- log(data_all$noc_insc$abundance + 1)
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                         scale(log_abund),
                       family = negbinomial())
fit_sem_nocinsc <- brm(bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
                       data = data_all$noc_insc, cores = 4, chains = 4)
fit_sem_nocinsc <- add_criterion(fit_sem_nocinsc, "loo", moment_match = TRUE)

pp_check(fit_sem_nocinsc, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_nocinsc, resp = "abundance", type = "stat", stat = "var")  # dispersion check — you care about this given the whole Poisson/NB decision was about dispersion
pp_check(fit_sem_nocinsc, resp = "rawrich", type = "stat", stat = "mean")
pp_check(fit_sem_nocinsc, resp = "rawrich", type = "stat", stat = "var")

summary(fit_sem_nocinsc)

pp_check(fit_sem_nocinsc, resp = "abundance", type = "dens_overlay", ndraws = 100)
pp_check(fit_sem_nocinsc, resp = "abundance", type = "stat", stat = "max")

data_all$noc_insc %>% arrange(desc(abundance)) %>% select(Plot_ID, R_RegTime, MeanIndex1, DeltaIndex1, abundance) %>% head(10)
hist(data_all$noc_insc$abundance, breaks = 20)

# the abundance model captures central tendency well but does not reproduce an 
# apparent bimodal structure in the raw data, which the available predictors do not explain

saveRDS(fit_sem_nocinsc, here("Output", "Models", "Full models raw rich", "fit_sem_nocinsc.rds"))
saveRDS(fixef(fit_sem_nocinsc), here("Output", "Model selection", "fixef_full_default_nocinsc.rds"))

# ---- Convergence check across all 13 SEMs ---------------------------------

sem_fits <- list(ants = fit_sem_ants, bats = fit_sem_bats, bees = fit_sem_bees,
                 dbtl = fit_sem_dbtl, sbtl = fit_sem_sbtl, frogs = fit_sem_frogs,
                 ll_art = fit_sem_llart, moths = fit_sem_moths, f_birds = fit_sem_fbirds,
                 g_birds = fit_sem_gbirds, g_mmls = fit_sem_gmmls, sdlngs = fit_sem_sdlngs,
                 noc_insc = fit_sem_nocinsc)

map_dbl(sem_fits, ~ max(rhat(.x), na.rm = TRUE))
map_dbl(sem_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"]))
map(sem_fits, ~ neff_ratio(.x)) %>% map(~ min(.x, na.rm = TRUE))
map_dbl(sem_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "treedepth__"] == 10))
map(sem_fits, ~ loo(.x, resp = "rawrich")$diagnostics$pareto_k) %>%
  map_dbl(~ sum(.x > 0.7, na.rm = TRUE))

loo_frogs <- loo(fit_sem_frogs, resp = "rawrich")
which(loo_frogs$diagnostics$pareto_k > 0.7)

data_all$frogs[which(loo_frogs$diagnostics$pareto_k > 0.7), 
               c("Plot_ID", "R_RegTime", "MeanIndex1", "DeltaIndex1", "raw_rich", "abundance")]

# =============================================================
# PART 2 — Pooled SEM across all 13 taxa (taxa as random effects)
# =============================================================
# NOTE — three simplifications forced by pooling into one formula,
# flagged for confirmation (see chat):
#  1. log(abundance+1) used for ALL taxa here, incl. bees/frogs
#     (their individual SEMs use raw abundance instead)
#  2. f_birds' quadratic terms dropped; pooled model is linear
#     on all terms for all taxa
#  3. negbinomial() used for BOTH equations for all taxa (nests
#     Poisson as a limiting case for the Poisson-family taxa)

data_pooled <- bind_rows(data_all) %>%
  mutate(log_abund = log(abundance + 1)) %>%
  group_by(group) %>%
  mutate(
    RegTime_s     = as.numeric(scale(R_RegTime)),
    MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(DeltaIndex1)),
    log_abund_s   = as.numeric(scale(log_abund))
  ) %>%
  ungroup()

# bf_abund_pooled <- bf(
#   abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s | group),
#   shape ~ (1 | group),
#   family = negbinomial()
# )
# 
# bf_rich_pooled <- bf(
#   raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s | group),
#   shape ~ (1 | group),
#   family = negbinomial()
# )

bf_abund_pooled <- bf(
  abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_rich_pooled <- bf(
  raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

# exploratory run first — few iterations, check convergence before committing
# fit_sem_pooled_explore <- brm(
#   bf_abund_pooled + bf_rich_pooled + set_rescor(FALSE),
#   data = data_pooled,
#   cores = 4, chains = 4, iter = 1000, warmup = 500,
#   control = list(adapt_delta = 0.95, max_treedepth = 12)
# )
# 
# rhat(fit_sem_pooled_explore) %>% max(na.rm = TRUE)
# rhats <- rhat(fit_sem_pooled_explore)
# rhats[rhats > 1.01]
# 
# fit_sem_pooled_explore2 <- brm(
#   bf_abund_pooled + bf_rich_pooled + set_rescor(FALSE),
#   data = data_pooled,
#   cores = 4, chains = 4, iter = 2000, warmup = 1000,
#   control = list(adapt_delta = 0.95, max_treedepth = 12)
# )
# rhat(fit_sem_pooled_explore2) %>% max(na.rm = TRUE)
# 
# bf_abund_pooled_noshape <- bf(
#   abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
#   family = negbinomial()
# )
# 
# bf_rich_pooled_noshape <- bf(
#   raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
#   family = negbinomial()
# )
# 
# fit_sem_pooled_noshape <- brm(
#   bf_abund_pooled_noshape + bf_rich_pooled_noshape + set_rescor(FALSE),
#   data = data_pooled,
#   cores = 4, chains = 4, iter = 2000, warmup = 1000,
#   control = list(adapt_delta = 0.95, max_treedepth = 12)
# )
# max(rhat(fit_sem_pooled_noshape), na.rm = TRUE)
# 
# pp_check(fit_sem_pooled_noshape, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
# pp_check(fit_sem_pooled_noshape, resp = "abundance", type = "stat_grouped", group = "group", stat = "var")
# pp_check(fit_sem_pooled_noshape, resp = "rawrich", type = "stat_grouped", group = "group", stat = "mean")
# pp_check(fit_sem_pooled_noshape, resp = "rawrich", type = "stat_grouped", group = "group", stat = "var")
# 
# bf_abund_pooled3 <- bf(
#   abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
#   shape ~ (1 | group),
#   family = negbinomial()
# )
# 
# bf_rich_pooled3 <- bf(
#   raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
#   shape ~ (1 | group),
#   family = negbinomial()
# )
# 
prior_shape_sd <- c(
  prior(exponential(2), class = "sd", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", dpar = "shape", resp = "rawrich")
)
# 
# fit_sem_pooled_shapetight <- brm(
#   bf_abund_pooled3 + bf_rich_pooled3 + set_rescor(FALSE),
#   data = data_pooled, prior = prior_shape_sd,
#   cores = 4, chains = 4, iter = 2000, warmup = 1000,
#   control = list(adapt_delta = 0.99, max_treedepth = 12)
# )
# max(rhat(fit_sem_pooled_shapetight), na.rm = TRUE)
# sum(nuts_params(fit_sem_pooled_shapetight)$Value[nuts_params(fit_sem_pooled_shapetight)$Parameter == "divergent__"])
# summary(fit_sem_pooled_shapetight)
# 
# pp_check(fit_sem_pooled_shapetight, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
# pp_check(fit_sem_pooled_shapetight, resp = "abundance", type = "stat_grouped", group = "group", stat = "var")
# pp_check(fit_sem_pooled_shapetight, resp = "rawrich", type = "stat_grouped", group = "group", stat = "mean")
# pp_check(fit_sem_pooled_shapetight, resp = "rawrich", type = "stat_grouped", group = "group", stat = "var")
# 
# bf_abund_pooled_corr <- bf(
#   abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s | group),
#   shape ~ (1 | group),
#   family = negbinomial()
# )
# 
# bf_rich_pooled_corr <- bf(
#   raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
#     (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s | group),
#   shape ~ (1 | group),
#   family = negbinomial()
# )
# 
# fit_sem_pooled_corr_tight <- brm(
#   bf_abund_pooled_corr + bf_rich_pooled_corr + set_rescor(FALSE),
#   data = data_pooled, prior = prior_shape_sd,
#   cores = 4, chains = 4, iter = 2000, warmup = 1000,
#   control = list(adapt_delta = 0.99, max_treedepth = 12)
# )
# max(rhat(fit_sem_pooled_corr_tight), na.rm = TRUE)
# sum(nuts_params(fit_sem_pooled_corr_tight)$Value[nuts_params(fit_sem_pooled_corr_tight)$Parameter == "divergent__"])
# sum(nuts_params(fit_sem_pooled_corr_tight)$Value[nuts_params(fit_sem_pooled_corr_tight)$Parameter == "treedepth__"] == 12)
# summary(fit_sem_pooled_corr_tight) # model runs but it is not informative about the correlations
# # of the random factors.

# full run
bf_abund_pooled_final <- bf(
  abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_rich_pooled_final <- bf(
  raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

fit_sem_pooled_final <- brm(
  bf_abund_pooled_final + bf_rich_pooled_final + set_rescor(FALSE),
  data = data_pooled, prior = prior_shape_sd,
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

rhat(fit_sem_pooled_final) %>% max(na.rm = TRUE)

np <- nuts_params(fit_sem_pooled_final)
sum(np$Value[np$Parameter == "divergent__"])

pp_check(fit_sem_pooled_final, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_sem_pooled_final, resp = "abundance", type = "stat", stat = "var")
pp_check(fit_sem_pooled_final, resp = "rawrich",   type = "stat", stat = "mean")
pp_check(fit_sem_pooled_final, resp = "rawrich",   type = "stat", stat = "var")

pp_check(fit_sem_pooled_final, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_sem_pooled_final, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_sem_pooled_final, resp = "abundance", type = "stat_grouped", group = "group", stat = "var")
pp_check(fit_sem_pooled_final, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "var")

pp_check(fit_sem_pooled_final, resp = "abundance", type = "dens_overlay_grouped", 
         group = "group", ndraws = 50) +
  ggplot2::facet_wrap(~group, scales = "free")
pp_check(fit_sem_pooled_final, resp = "rawrich", type = "dens_overlay_grouped", 
         group = "group", ndraws = 50) +
  ggplot2::facet_wrap(~group, scales = "free")

fit_sem_pooled_final <- add_criterion(fit_sem_pooled_final, "loo", moment_match = TRUE)
loo(fit_sem_pooled_final, resp = "abundance")
loo(fit_sem_pooled_final, resp = "rawrich")

loo_result <- loo(fit_sem_pooled_final, resp = "rawrich")
pareto_k <- loo_result$diagnostics$pareto_k
problematic_idx <- which(pareto_k > 0.7)
data_pooled[problematic_idx, c("Plot_ID", "group", "raw_rich")]

loo_abund <- loo(fit_sem_pooled_final, resp = "abundance")
sum(loo_abund$diagnostics$pareto_k > 0.7)

summary(fit_sem_pooled_final)
