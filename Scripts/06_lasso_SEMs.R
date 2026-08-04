#############################################################
## HORSESHOE ROBUSTNESS CHECK — all 13 taxa
## (LASSO no longer available in brms >= 2.19.2; using horseshoe
## instead, as brms itself recommends -- see chat)
##
## Pilot on ants/sbtl/g_birds (see 06_lasso_robustness_pilot.R)
## confirmed: horseshoe converges cleanly across a simple, a
## moderate-overdispersion, and a high-overdispersion/stress-test
## taxon, PROVIDED adapt_delta is pushed to 0.999 (0.99 was not
## enough for ants specifically). Using 0.999 uniformly here
## rather than tuning per-taxon, since ants was the "simplest"
## taxon and still needed it -- better to start conservative.
##
## Same formulas/families as the default-prior SEMs in
## 05_full_SEMs.R; only the prior changes here.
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

# ---- ants (Poisson/Poisson) -- already fit in pilot, reproduced here for completeness
bf_abund_ants <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = poisson())
data_all$ants$log_abund <- log(data_all$ants$abundance + 1)
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())

hs_prior_ants <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_ants <- brm(
  bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
  data = data_all$ants, prior = hs_prior_ants,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_ants), na.rm = TRUE)
sum(nuts_params(fit_hs_ants)$Value[nuts_params(fit_hs_ants)$Parameter == "divergent__"])

# ---- bats (NB/Poisson) -----------------------------------------------------
bf_abund_bats <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
data_all$bats$log_abund <- log(data_all$bats$abundance + 1)
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())

hs_prior_bats <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_bats <- brm(
  bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
  data = data_all$bats, prior = hs_prior_bats,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_bats), na.rm = TRUE)
sum(nuts_params(fit_hs_bats)$Value[nuts_params(fit_hs_bats)$Parameter == "divergent__"])

# ---- bees (NB/NB, raw abundance in richness eq) -----------------------
bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = negbinomial())

hs_prior_bees <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_bees <- brm(
  bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
  data = data_all$bees, prior = hs_prior_bees,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_bees), na.rm = TRUE)
sum(nuts_params(fit_hs_bees)$Value[nuts_params(fit_hs_bees)$Parameter == "divergent__"])

# ---- dbtl (NB/Poisson) ------------------------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
data_all$dbtl$log_abund <- log(data_all$dbtl$abundance + 1)
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())

hs_prior_dbtl <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_dbtl <- brm(
  bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
  data = data_all$dbtl, prior = hs_prior_dbtl,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_dbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_dbtl)$Value[nuts_params(fit_hs_dbtl)$Parameter == "divergent__"])

# ---- sbtl (NB/Poisson) -- already fit in pilot, reproduced here -----------
bf_abund_sbtl <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())
data_all$sbtl$log_abund <- log(data_all$sbtl$abundance + 1)
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                      scale(log_abund),
                    family = poisson())

hs_prior_sbtl <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_sbtl <- brm(
  bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
  data = data_all$sbtl, prior = hs_prior_sbtl,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_sbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_sbtl)$Value[nuts_params(fit_hs_sbtl)$Parameter == "divergent__"])

# ---- frogs (NB/Poisson, raw abundance in richness eq) ----------------------
bf_abund_frogs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(abundance),
                     family = poisson())
hs_prior_frogs <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_frogs <- brm(
  bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
  data = data_all$frogs, prior = hs_prior_frogs,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_frogs), na.rm = TRUE)
sum(nuts_params(fit_hs_frogs)$Value[nuts_params(fit_hs_frogs)$Parameter == "divergent__"])

# ---- ll_art (NB/NB) ---------------------------------------------------------
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
data_all$ll_art$log_abund <- log(data_all$ll_art$abundance + 1)
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     family = negbinomial())
hs_prior_llart <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_llart <- brm(
  bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
  data = data_all$ll_art, prior = hs_prior_llart,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_llart), na.rm = TRUE)
sum(nuts_params(fit_hs_llart)$Value[nuts_params(fit_hs_llart)$Parameter == "divergent__"])

# ---- moths (NB/Poisson -- corrected family, see chat) -----------------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
data_all$moths$log_abund <- log(data_all$moths$abundance + 1)
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     family = poisson())
hs_prior_moths <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_moths <- brm(
  bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
  data = data_all$moths, prior = hs_prior_moths,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_moths), na.rm = TRUE)
sum(nuts_params(fit_hs_moths)$Value[nuts_params(fit_hs_moths)$Parameter == "divergent__"])

# ---- f_birds (NB/Poisson -- quadratic RegTime only in abundance eq;
## linear MeanIndex1 in richness eq, per corrected final spec) --------------
bf_abund_fbirds <- bf(abundance ~ scale(R_RegTime) + I(scale(R_RegTime)^2) +
                        scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
data_all$f_birds$log_abund <- log(data_all$f_birds$abundance + 1)
bf_rich_fbirds_lin <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) +
                           scale(DeltaIndex1) + scale(log_abund),
                         family = poisson())
fit_rich_fbirds_lin <- brm(bf_rich_fbirds_lin, data = data_all$f_birds, cores = 4)
hs_prior_fbirds <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_fbirds <- brm(
  bf_abund_fbirds + bf_rich_fbirds_lin + set_rescor(FALSE),
  data = data_all$f_birds, prior = hs_prior_fbirds,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_fbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_fbirds)$Value[nuts_params(fit_hs_fbirds)$Parameter == "divergent__"])

# ---- g_birds (NB/Poisson) -- already fit in pilot, reproduced here --------
bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
data_all$g_birds$log_abund <- log(data_all$g_birds$abundance + 1)
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log_abund),
                      family = poisson())
hs_prior_gbirds <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_gbirds <- brm(
  bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
  data = data_all$g_birds, prior = hs_prior_gbirds,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_gbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_gbirds)$Value[nuts_params(fit_hs_gbirds)$Parameter == "divergent__"])

# ---- g_mmls (NB/Poisson) ----------------------------------------------------
bf_abund_gmmls <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
data_all$g_mmls$log_abund <- log(data_all$g_mmls$abundance + 1)
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     family = poisson())
hs_prior_gmmls <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_gmmls <- brm(
  bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
  data = data_all$g_mmls, prior = hs_prior_gmmls,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_gmmls), na.rm = TRUE)
sum(nuts_params(fit_hs_gmmls)$Value[nuts_params(fit_hs_gmmls)$Parameter == "divergent__"])

# ---- sdlngs (NB/Poisson) -----------------------------------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = negbinomial())
data_all$sdlngs$log_abund <- log(data_all$sdlngs$abundance + 1)
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(log_abund),
                      family = poisson())
hs_prior_sdlngs <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_sdlngs <- brm(
  bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
  data = data_all$sdlngs, prior = hs_prior_sdlngs,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_hs_sdlngs)$Value[nuts_params(fit_hs_sdlngs)$Parameter == "divergent__"])

# ---- noc_insc (NB/NB) -------------------------------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                       family = negbinomial())
data_all$noc_insc$log_abund <- log(data_all$noc_insc$abundance + 1)
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                         scale(log_abund),
                       family = negbinomial())
hs_prior_nocinsc <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_nocinsc <- brm(
  bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
  data = data_all$noc_insc, prior = hs_prior_nocinsc,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_nocinsc), na.rm = TRUE)
sum(nuts_params(fit_hs_nocinsc)$Value[nuts_params(fit_hs_nocinsc)$Parameter == "divergent__"])

# ---- CONVERGENCE SUMMARY ACROSS ALL 13 -------------------------------------

hs_fits <- list(ants = fit_hs_ants, bats = fit_hs_bats, bees = fit_hs_bees,
                dbtl = fit_hs_dbtl, sbtl = fit_hs_sbtl, frogs = fit_hs_frogs,
                ll_art = fit_hs_llart, moths = fit_hs_moths, f_birds = fit_hs_fbirds,
                g_birds = fit_hs_gbirds, g_mmls = fit_hs_gmmls, sdlngs = fit_hs_sdlngs,
                noc_insc = fit_hs_nocinsc)

map_dbl(hs_fits, ~ max(rhat(.x), na.rm = TRUE))
map_dbl(hs_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"]))

# If any taxon shows divergences even at adapt_delta=0.999, that taxon
# specifically needs individual attention (higher adapt_delta still, or
# flagged as "horseshoe unstable for this taxon") before trusting its
# comparison below -- don't average over a taxon with unresolved divergences.


# ---- COEFFICIENT COMPARISON: default-prior vs. horseshoe, per taxon -------
# For each taxon, compare summary(fit_sem_X) vs summary(fit_hs_X) and note
# any coefficient whose CI changes which side of zero it's on. This is the
# actual "does this path survive shrinkage" answer for the Carsten email --
# convergence diagnostics alone don't answer that question.
#
#############################################################
## HORSESHOE ROBUSTNESS CHECK — all 13 taxa
## (LASSO no longer available in brms >= 2.19.2; using horseshoe
## instead, as brms itself recommends -- see chat)
##
## Pilot on ants/sbtl/g_birds (see 06_lasso_robustness_pilot.R)
## confirmed: horseshoe converges cleanly across a simple, a
## moderate-overdispersion, and a high-overdispersion/stress-test
## taxon, PROVIDED adapt_delta is pushed to 0.999 (0.99 was not
## enough for ants specifically). Using 0.999 uniformly here
## rather than tuning per-taxon, since ants was the "simplest"
## taxon and still needed it -- better to start conservative.
##
## Same formulas/families as the default-prior SEMs in
## 05_full_SEMs.R; only the prior changes here.
#############################################################

# ---- ants (Poisson/Poisson) -- already fit in pilot, reproduced here for completeness
hs_prior_ants <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_ants <- brm(
  bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
  data = data_all$ants, prior = hs_prior_ants,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_ants), na.rm = TRUE)
sum(nuts_params(fit_hs_ants)$Value[nuts_params(fit_hs_ants)$Parameter == "divergent__"])

# ---- bats (NB/Poisson) -----------------------------------------------------
hs_prior_bats <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_bats <- brm(
  bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
  data = data_all$bats, prior = hs_prior_bats,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_bats), na.rm = TRUE)
sum(nuts_params(fit_hs_bats)$Value[nuts_params(fit_hs_bats)$Parameter == "divergent__"])

# ---- bees (NB/Poisson, raw abundance in richness eq) -----------------------
hs_prior_bees <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_bees <- brm(
  bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
  data = data_all$bees, prior = hs_prior_bees,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_bees), na.rm = TRUE)
sum(nuts_params(fit_hs_bees)$Value[nuts_params(fit_hs_bees)$Parameter == "divergent__"])

# ---- dbtl (NB/Poisson) ------------------------------------------------------
hs_prior_dbtl <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_dbtl <- brm(
  bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
  data = data_all$dbtl, prior = hs_prior_dbtl,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_dbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_dbtl)$Value[nuts_params(fit_hs_dbtl)$Parameter == "divergent__"])

# ---- sbtl (NB/Poisson) -- already fit in pilot, reproduced here -----------
hs_prior_sbtl <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_sbtl <- brm(
  bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
  data = data_all$sbtl, prior = hs_prior_sbtl,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_sbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_sbtl)$Value[nuts_params(fit_hs_sbtl)$Parameter == "divergent__"])

# ---- frogs (NB/Poisson, raw abundance in richness eq) ----------------------
hs_prior_frogs <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_frogs <- brm(
  bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
  data = data_all$frogs, prior = hs_prior_frogs,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_frogs), na.rm = TRUE)
sum(nuts_params(fit_hs_frogs)$Value[nuts_params(fit_hs_frogs)$Parameter == "divergent__"])

# ---- ll_art (NB/NB) ---------------------------------------------------------
hs_prior_llart <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_llart <- brm(
  bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
  data = data_all$ll_art, prior = hs_prior_llart,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_llart), na.rm = TRUE)
sum(nuts_params(fit_hs_llart)$Value[nuts_params(fit_hs_llart)$Parameter == "divergent__"])

# ---- moths (NB/Poisson -- corrected family, see chat) -----------------------
hs_prior_moths <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_moths <- brm(
  bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
  data = data_all$moths, prior = hs_prior_moths,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_moths), na.rm = TRUE)
sum(nuts_params(fit_hs_moths)$Value[nuts_params(fit_hs_moths)$Parameter == "divergent__"])

# ---- f_birds (NB/Poisson -- quadratic RegTime only in abundance eq;
## linear MeanIndex1 in richness eq, per corrected final spec) --------------
hs_prior_fbirds <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_fbirds <- brm(
  bf_abund_fbirds + bf_rich_fbirds_lin + set_rescor(FALSE),
  data = data_all$f_birds, prior = hs_prior_fbirds,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_fbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_fbirds)$Value[nuts_params(fit_hs_fbirds)$Parameter == "divergent__"])

# ---- g_birds (NB/Poisson) -- already fit in pilot, reproduced here --------
hs_prior_gbirds <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_gbirds <- brm(
  bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
  data = data_all$g_birds, prior = hs_prior_gbirds,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_gbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_gbirds)$Value[nuts_params(fit_hs_gbirds)$Parameter == "divergent__"])

# ---- g_mmls (NB/Poisson) ----------------------------------------------------
hs_prior_gmmls <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_gmmls <- brm(
  bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
  data = data_all$g_mmls, prior = hs_prior_gmmls,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_gmmls), na.rm = TRUE)
sum(nuts_params(fit_hs_gmmls)$Value[nuts_params(fit_hs_gmmls)$Parameter == "divergent__"])

# ---- sdlngs (NB/Poisson) -----------------------------------------------------
hs_prior_sdlngs <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_sdlngs <- brm(
  bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
  data = data_all$sdlngs, prior = hs_prior_sdlngs,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_hs_sdlngs)$Value[nuts_params(fit_hs_sdlngs)$Parameter == "divergent__"])

# ---- noc_insc (NB/NB) -------------------------------------------------------
hs_prior_nocinsc <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)
fit_hs_nocinsc <- brm(
  bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
  data = data_all$noc_insc, prior = hs_prior_nocinsc,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)
max(rhat(fit_hs_nocinsc), na.rm = TRUE)
sum(nuts_params(fit_hs_nocinsc)$Value[nuts_params(fit_hs_nocinsc)$Parameter == "divergent__"])


# ---- CONVERGENCE SUMMARY ACROSS ALL 13 -------------------------------------

hs_fits <- list(ants = fit_hs_ants, bats = fit_hs_bats, bees = fit_hs_bees,
                dbtl = fit_hs_dbtl, sbtl = fit_hs_sbtl, frogs = fit_hs_frogs,
                ll_art = fit_hs_llart, moths = fit_hs_moths, f_birds = fit_hs_fbirds,
                g_birds = fit_hs_gbirds, g_mmls = fit_hs_gmmls, sdlngs = fit_hs_sdlngs,
                noc_insc = fit_hs_nocinsc)

map_dbl(hs_fits, ~ max(rhat(.x), na.rm = TRUE))
map_dbl(hs_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"]))

# If any taxon shows divergences even at adapt_delta=0.999, that taxon
# specifically needs individual attention (higher adapt_delta still, or
# flagged as "horseshoe unstable for this taxon") before trusting its
# comparison below -- don't average over a taxon with unresolved divergences.

hs_fits <- list(ants = fit_hs_ants, bats = fit_hs_bats, bees = fit_hs_bees,
                dbtl = fit_hs_dbtl, sbtl = fit_hs_sbtl, frogs = fit_hs_frogs,
                llart = fit_hs_llart, moths = fit_hs_moths, fbirds = fit_hs_fbirds,
                gbirds = fit_hs_gbirds, gmmls = fit_hs_gmmls, sdlngs = fit_hs_sdlngs,
                nocinsc = fit_hs_nocinsc)

for (taxon in names(hs_fits)) {
  saveRDS(hs_fits[[taxon]],
          here("Output", "Models", "Full models raw rich", paste0("fit_sem_hs_", taxon, ".rds")))
}
for (taxon in names(hs_fits)) {
  saveRDS(fixef(hs_fits[[taxon]]),
          here("Output", "Model selection", paste0("fixef_full_hs_", taxon, ".rds")))
}


# ---- COEFFICIENT COMPARISON: default-prior vs. horseshoe, per taxon -------
# Automates the check: for each taxon, does any coefficient's CI change
# which side of zero it's on between the default-prior fit and the
# horseshoe fit? Convergence diagnostics alone don't answer this -- this
# is the actual "does the path survive shrinkage" question for Carsten.

# default-prior fits, matching names to the hs_fits list above
default_fits <- list(ants = fit_sem_ants, bats = fit_sem_bats, bees = fit_sem_bees,
                     dbtl = fit_sem_dbtl, sbtl = fit_sem_sbtl, frogs = fit_sem_frogs,
                     ll_art = fit_sem_llart, moths = fit_sem_moths, f_birds = fit_sem_fbirds,
                     g_birds = fit_sem_gbirds, g_mmls = fit_sem_gmmls, sdlngs = fit_sem_sdlngs,
                     noc_insc = fit_sem_nocinsc)

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc")

default_fixef <- purrr::map(taxa_names, ~ readRDS(here("Output", "Model selection",
                                                       paste0("fixef_full_default_", .x, ".rds")))) %>%
  purrr::set_names(taxa_names)

hs_fixef <- purrr::map(taxa_names, ~ readRDS(here("Output", "Model selection",
                                                       paste0("fixef_full_hs_", .x, ".rds")))) %>%
  purrr::set_names(taxa_names)

compare_shrinkage <- function(taxon_name, default_fixef_table, hs_fixef_table) {
  def <- as.data.frame(default_fixef_table)
  hs  <- as.data.frame(hs_fixef_table)
  
  common_rows <- intersect(rownames(def), rownames(hs))
  def <- def[common_rows, ]
  hs  <- hs[common_rows, ]
  
  excl_zero_default <- (def$Q2.5 > 0 & def$Q97.5 > 0) | (def$Q2.5 < 0 & def$Q97.5 < 0)
  excl_zero_hs       <- (hs$Q2.5  > 0 & hs$Q97.5  > 0) | (hs$Q2.5  < 0 & hs$Q97.5  < 0)
  
  tibble(
    taxon = taxon_name,
    coefficient = common_rows,
    default_estimate = def$Estimate,
    default_lower = def$Q2.5,
    default_upper = def$Q97.5,
    default_excludes_zero = excl_zero_default,
    hs_estimate = hs$Estimate,
    hs_lower = hs$Q2.5,
    hs_upper = hs$Q97.5,
    hs_excludes_zero = excl_zero_hs,
    conclusion_changed = excl_zero_default != excl_zero_hs
  )
}

shrinkage_comparison <- purrr::map2_dfr(
  taxa_names, taxa_names,
  ~ compare_shrinkage(.x, default_fixef[[.x]], hs_fixef[[.x]])
)

shrinkage_comparison %>% filter(conclusion_changed)

# full table, for the record / supplementary material
print(shrinkage_comparison, n = 118)

# quick per-taxon summary: how many paths (out of the non-intercept
# coefficients) flipped
shrinkage_comparison %>%
  filter(!grepl("Intercept", coefficient)) %>%
  group_by(taxon) %>%
  summarise(n_paths = n(), n_flipped = sum(conclusion_changed))

shrinkage_comparison %>% filter(conclusion_changed) %>% print(n = Inf)

#############################################################
## HORSESHOE ROBUSTNESS CHECK — pooled model
## Same population-level shrinkage question as the per-taxon
## horseshoe fits, but applied to the fixed effects of the
## pooled SEM (uncorrelated slopes, shape ~ (1|group), the
## final working pooled spec from earlier in this session).
##
## Two priors are combined here:
##  1. horseshoe(df=3) on the population-level "b" coefficients
##     (RegTime_s, MeanIndex1_s, DeltaIndex1_s, log_abund_s) --
##     this is the new addition, answering "do the pooled
##     population-level effects survive shrinkage."
##  2. exponential(2) on the shape random-effect SDs -- this was
##     already necessary just to get the pooled model to converge
##     at all (see chat: without it, shape~(1|group) produces a
##     funnel and the sampler fails regardless of the b-coefficient
##     prior). Keeping it here since removing it would likely
##     reintroduce that same convergence failure.
##
## Given horseshoe's own funnel-prone geometry (seen in the
## per-taxon pilots, where even the "simplest" taxon needed
## adapt_delta=0.999) is now stacked on top of the shape funnel
## that already needed a tight prior to resolve, treat this as a
## harder fit than either individual case. Start at adapt_delta
## = 0.999 directly rather than working up to it.
#############################################################

# formulas: same uncorrelated-slopes, group-varying-shape spec as
# fit_sem_pooled_final (bf_abund_pooled_final / bf_rich_pooled_final)

bf_abund_pooled_hs <- bf(
  abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_rich_pooled_hs <- bf(
  raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

prior_pooled_hs <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich"),
  prior(exponential(2), class = "sd", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", dpar = "shape", resp = "rawrich")
)

# sanity-check the prior targets actual model parameters before the full run
get_prior(bf_abund_pooled_hs + bf_rich_pooled_hs + set_rescor(FALSE), data = data_pooled)

# exploratory pass first -- same discipline as the default-prior pooled model;
# this combination hasn't been tested at all yet, don't jump straight to the
# full run
fit_pooled_hs_explore <- brm(
  bf_abund_pooled_hs + bf_rich_pooled_hs + set_rescor(FALSE),
  data = data_pooled, prior = prior_pooled_hs,
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.999, max_treedepth = 12)
)

max(rhat(fit_pooled_hs_explore), na.rm = TRUE)
sum(nuts_params(fit_pooled_hs_explore)$Value[nuts_params(fit_pooled_hs_explore)$Parameter == "divergent__"])
sum(nuts_params(fit_pooled_hs_explore)$Value[nuts_params(fit_pooled_hs_explore)$Parameter == "treedepth__"] == 12)

# if exploratory pass is clean (R-hat ~1.00-1.01, few/no divergences, no
# treedepth saturation), scale up to the full run:

fit_pooled_hs_final <- brm(
  bf_abund_pooled_hs + bf_rich_pooled_hs + set_rescor(FALSE),
  data = data_pooled, prior = prior_pooled_hs,
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.999, max_treedepth = 12)
)

max(rhat(fit_pooled_hs_final), na.rm = TRUE)
sum(nuts_params(fit_pooled_hs_final)$Value[nuts_params(fit_pooled_hs_final)$Parameter == "divergent__"])
summary(fit_pooled_hs_final)

# Compare directly against summary(fit_sem_pooled_final) (the default-prior
# pooled model): same question as the per-taxon comparisons -- did any
# population-level coefficient's CI change which side of zero it's on
# under horseshoe shrinkage?

# =============================================================
# Posterior predictive checks
# =============================================================

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc")

hs_fits <- map(taxa_names, ~ readRDS(
  here("Output", "Models", "Full models raw rich", paste0("fit_sem_hs_", .x, ".rds"))
)) %>% set_names(taxa_names)
names(hs_fits)

pp_check_results <- list()

for (taxon in names(hs_fits)) {
  fit <- hs_fits[[taxon]]
  
  p_abund_dens <- pp_check(fit, resp = "abundance", ndraws = 100) +
    ggtitle(paste(taxon, "- abundance - dens_overlay"))
  p_abund_sd   <- pp_check(fit, resp = "abundance", type = "stat", stat = "sd") +
    ggtitle(paste(taxon, "- abundance - SD"))
  
  p_rich_dens <- pp_check(fit, resp = "rawrich", ndraws = 100) +
    ggtitle(paste(taxon, "- richness - dens_overlay"))
  p_rich_sd   <- pp_check(fit, resp = "rawrich", type = "stat", stat = "sd") +
    ggtitle(paste(taxon, "- richness - SD"))
  
  pp_check_results[[taxon]] <- list(
    abund_dens = p_abund_dens, abund_sd = p_abund_sd,
    rich_dens  = p_rich_dens,  rich_sd  = p_rich_sd
  )
}
pp_check_results$ants
pp_check_results$bats
pp_check_results$bees
pp_check_results$dbtl
pp_check_results$sbtl
pp_check_results$frogs
pp_check_results$llart
pp_check_results$moths
pp_check_results$fbirds
pp_check_results$gbirds
pp_check_results$gmmls
pp_check_results$sdlngs
pp_check_results$nocinsc

compute_pct_rank <- function(fit, resp_name, y_actual) {
  yrep <- posterior_predict(fit, resp = resp_name)
  rep_sds <- apply(yrep, 1, sd)
  obs_sd <- sd(y_actual)
  mean(rep_sds < obs_sd)  # near 0 = over-prediction, near 1 = under-prediction
}

pct_rank_table <- map_dfr(names(hs_fits), function(taxon) {
  fit <- hs_fits[[taxon]]
  tibble(
    taxon = taxon,
    abund_pct_rank = compute_pct_rank(fit, "abundance", fit$data$abundance),
    rich_pct_rank  = compute_pct_rank(fit, "rawrich", fit$data$raw_rich)
  )
})
pct_rank_table

## Improving models:

bf_abund_bees <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                    family = negbinomial())

bf_rich_bees_nb <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        scale(abundance),
                      family = negbinomial())

hs_prior_bees_nb <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)

fit_hs_bees_nb <- brm(
  bf_abund_bees + bf_rich_bees_nb + set_rescor(FALSE),
  data = data_all$bees, prior = hs_prior_bees_nb,
  cores = 4, chains = 4, control = list(adapt_delta = 0.999)
)

max(rhat(fit_hs_bees_nb), na.rm = TRUE)
sum(nuts_params(fit_hs_bees_nb)$Value[nuts_params(fit_hs_bees_nb)$Parameter == "divergent__"])
compute_pct_rank(fit_hs_bees_nb, "rawrich", fit_hs_bees_nb$data$raw_rich)

# saveRDS(fit_hs_bees_nb, here("Output", "Models", "Full models raw rich", "fit_sem_bees.rds"))
# saveRDS(fixef(fit_hs_bees_nb), here("Output", "Model selection", "fixef_full_default_bees.rds"))

# Quick diagnostic first -- confirm these are actually underdispersed
# (variance < mean), not just "Poisson happens to fit poorly for
# some other reason"
map_dfr(c("ants", "bats", "dbtl"), function(t) {
  tibble(taxon = t,
         mean_rich = mean(data_all[[t]]$raw_rich),
         var_rich = var(data_all[[t]]$raw_rich),
         ratio = var(data_all[[t]]$raw_rich) / mean(data_all[[t]]$raw_rich))
})
check_dispersion <- function(taxon_name) {
  df <- data_all[[taxon_name]]
  df$log_abund <- log(df$abundance + 1)
  
  m <- glm(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) + scale(log_abund),
           family = poisson(), data = df)
  pearson_resid <- residuals(m, type = "pearson")
  dispersion <- sum(pearson_resid^2) / df.residual(m)
  dispersion
}

map_dfr(c("ants", "bats", "dbtl"), ~ tibble(taxon = .x, dispersion = check_dispersion(.x)))

df_ants <- data_all$ants
df_ants$log_abund <- log(df_ants$abundance + 1)

m_ants <- glm(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) + scale(log_abund),
              family = poisson(), data = df_ants)

summary(m_ants)
df.residual(m_ants)   # how many residual df are left?
nrow(df_ants)         # sample size for this taxon specifically
any(is.na(coef(m_ants)))  # rank deficiency check

cor(df_ants$abundance, df_ants$raw_rich)
plot(df_ants$abundance, df_ants$raw_rich)

summary(df_ants$abundance / df_ants$raw_rich)

table(df_ants$IsOldGrowth)
cor(df_ants$R_RegTime, df_ants$MeanIndex1)
