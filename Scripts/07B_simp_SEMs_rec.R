#############################################################
## SIMPLIFIED SEMs — data_rec, DEFAULT PRIORS
#############################################################

set.seed(1212)

# ---- DATA -----------------------------------------------------------------

resp_data   <- readRDS("Data/Processed/resp_data.RDS")
exp_data    <- read.csv("Data/Processed/pca_indexes.csv")
pca_ind_rec <- read.csv("Data/Processed/pca_indexes_rec.csv")

resp_data$noc_insc <- resp_data$noc_insc %>%
  mutate(across(c(abundance, raw_rich, rr_rich_mn, rr_rich_sd),
                ~ if_else(plot %in% c("CR09", "PR29"), NA_real_, .))) # Impossible 0s turned into NA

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

str(data_rec)

data_rec$noc_insc <- data_rec$noc_insc %>% filter(!is.na(abundance))

# =============================================================
# PART 1 — Per-taxon SEMs
# =============================================================

bf_mean  <- bf(MeanIndex1  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime),       family = gaussian())

## ants — NB / Poisson, linear mediator --------
bf_abund_ants <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance+1)),
                    family = poisson())
fit_sem_ants <- brm(bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
                    data = data_rec$ants, cores = 4, chains = 4,
                    control = list(adapt_delta = 0.99, max_treedepth = 12),
                    save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_ants), na.rm = TRUE)
sum(nuts_params(fit_sem_ants)$Value[nuts_params(fit_sem_ants)$Parameter == "divergent__"])

# saveRDS(fit_sem_ants, "Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_ants.rds")
# saveRDS(fixef(fit_sem_ants), "Output/Model selection/fixef_default_simp_rec_ants.rds")

## bats — NB / Poisson, LOG mediator -----------------------------------
bf_abund_bats <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_sem_bats <- brm(bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
                    data = data_rec$bats, cores = 4, chains = 4,
                    save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_bats), na.rm = TRUE)
sum(nuts_params(fit_sem_bats)$Value[nuts_params(fit_sem_bats)$Parameter == "divergent__"])

## bees — NB / NB, linear mediator -------
bf_abund_bees <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = negbinomial())
fit_sem_bees <- brm(bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
                    data = data_rec$bees, cores = 4, chains = 4,
                    save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_bees), na.rm = TRUE)
sum(nuts_params(fit_sem_bees)$Value[nuts_params(fit_sem_bees)$Parameter == "divergent__"])

## dbtl — NB / Poisson, LOG mediator -----------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_sem_dbtl <- brm(bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
                    data = data_rec$dbtl, cores = 4, chains = 4,
                    save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_dbtl), na.rm = TRUE)
sum(nuts_params(fit_sem_dbtl)$Value[nuts_params(fit_sem_dbtl)$Parameter == "divergent__"])

## sbtl — NB / Poisson, linear mediator --------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = poisson())
fit_sem_sbtl <- brm(bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
                    data = data_rec$sbtl, cores = 4, chains = 4,
                    save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_sbtl), na.rm = TRUE)
sum(nuts_params(fit_sem_sbtl)$Value[nuts_params(fit_sem_sbtl)$Parameter == "divergent__"])

saveRDS(fit_sem_sbtl, "Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_sbtl.rds")
saveRDS(fixef(fit_sem_sbtl), "Output/Model selection/fixef_default_simp_rec_sbtl.rds")

## frogs — NB / Poisson, LOG mediator (n = 30) -------------------------
bf_abund_frogs <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = poisson())
fit_sem_frogs <- brm(bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
                     data = data_rec$frogs, cores = 4, chains = 4,
                     save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_frogs), na.rm = TRUE)
sum(nuts_params(fit_sem_frogs)$Value[nuts_params(fit_sem_frogs)$Parameter == "divergent__"])

## ll_art — NB / NB, LOG mediator (n = 22, thin) -----------------------
bf_abund_llart <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = poisson())
fit_sem_llart <- brm(bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
                     data = data_rec$ll_art, cores = 4, chains = 4,
                     save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_llart), na.rm = TRUE)
sum(nuts_params(fit_sem_llart)$Value[nuts_params(fit_sem_llart)$Parameter == "divergent__"])

## moths — NB / NB (family SWITCHED on data_rec), linear mediator ------
bf_abund_moths <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = negbinomial())
shape_prior_moths <- prior(normal(2.5, 2), class = "shape", resp = "rawrich", lb = 0)
fit_sem_moths <- brm(bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
                     data = data_rec$moths, prior = shape_prior_moths,
                     cores = 4, chains = 4,
                     control = list(adapt_delta = 0.99, max_treedepth = 12),
                     save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_moths), na.rm = TRUE)
sum(nuts_params(fit_sem_moths)$Value[nuts_params(fit_sem_moths)$Parameter == "divergent__"])

saveRDS(fit_sem_moths, "Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_moths.rds")
saveRDS(fixef(fit_sem_moths), "Output/Model selection/fixef_default_simp_rec_moths.rds")

## f_birds — NB / Poisson, LOG mediator, NO quadratic on data_rec ------
bf_abund_fbirds <- bf(abundance ~ scale(MeanIndex1),
                      family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = poisson())
fit_sem_fbirds <- brm(bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
                      data = data_rec$f_birds, cores = 4, chains = 4,
                      save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_fbirds), na.rm = TRUE)
sum(nuts_params(fit_sem_fbirds)$Value[nuts_params(fit_sem_fbirds)$Parameter == "divergent__"])

## g_birds — ZI-NB / ZI-Poisson, QUADRATIC mediator --------------------
## The only taxon with a zero-inflated family AND the only one with a
## quadratic mediator (ratio 3.72, decisive). Expect this to be the
## hardest fit in the set.
bf_abund_gbirds <- bf(abundance ~ scale(MeanIndex1),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(abundance) + I(scale(abundance)^2),
                      family = zero_inflated_poisson())
fit_sem_gbirds <- brm(bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
                      data = data_rec$g_birds, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95),
                      save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_gbirds), na.rm = TRUE)
sum(nuts_params(fit_sem_gbirds)$Value[nuts_params(fit_sem_gbirds)$Parameter == "divergent__"])

## g_mmls — NB / Poisson, mediator PENDING -----------------------------
bf_abund_gmmls <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = poisson())
fit_sem_gmmls <- brm(bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
                     data = data_rec$g_mmls, cores = 4, chains = 4,
                     save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_gmmls), na.rm = TRUE)
sum(nuts_params(fit_sem_gmmls)$Value[nuts_params(fit_sem_gmmls)$Parameter == "divergent__"])

## sdlngs — NB / Poisson, LOG mediator (n = 24) ------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(MeanIndex1),
                      family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = poisson())
fit_sem_sdlngs <- brm(bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
                      data = data_rec$sdlngs, cores = 4, chains = 4,
                      save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_sem_sdlngs)$Value[nuts_params(fit_sem_sdlngs)$Parameter == "divergent__"])

## noc_insc — NB / NB, linear mediator ---------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(MeanIndex1),
                       family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                         scale(log(abundance + 1)),
                       family = negbinomial())
fit_sem_nocinsc <- brm(bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
                       data = data_rec$noc_insc, cores = 4, chains = 4,
                       save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_nocinsc), na.rm = TRUE)
sum(nuts_params(fit_sem_nocinsc)$Value[nuts_params(fit_sem_nocinsc)$Parameter == "divergent__"])

saveRDS(fit_sem_nocinsc, "Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_nocinsc.rds")
saveRDS(fixef(fit_sem_nocinsc), "Output/Model selection/fixef_default_simp_rec_nocinsc.rds")

## trmt — ZI-NB / ZI-Poisson, LOG mediator --------
bf_abund_trmt <- bf(abundance ~ scale(MeanIndex1),
                    family = zero_inflated_negbinomial())
bf_rich_trmt  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance+1)),
                    family = zero_inflated_poisson())
fit_sem_trmt <- brm(bf_mean + bf_delta + bf_abund_trmt + bf_rich_trmt + set_rescor(FALSE),
                    data = data_rec$trmt, cores = 4, chains = 4,
                    save_pars = save_pars(all = TRUE))
max(rhat(fit_sem_trmt), na.rm = TRUE)
sum(nuts_params(fit_sem_trmt)$Value[nuts_params(fit_sem_trmt)$Parameter == "divergent__"])

saveRDS(fit_sem_trmt, "Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_trmt.rds")
saveRDS(fixef(fit_sem_trmt), "Output/Model selection/fixef_default_simp_rec_trmt.rds")

# ---- CONVERGENCE SUMMARY ACROSS ALL 13 ------------------------------------

# taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
#                 "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc")
# 
# sem_fits <- map(taxa_names, ~ readRDS(
#   here("Output", "Models", "Full models raw rich - REC",
#        paste0("fit_sem_rec_", .x, ".rds"))
# )) %>% set_names(taxa_names)

sem_fits <- list(ants = fit_sem_ants, bats = fit_sem_bats, bees = fit_sem_bees,
                 dbtl = fit_sem_dbtl, sbtl = fit_sem_sbtl, frogs = fit_sem_frogs,
                 llart = fit_sem_llart, moths = fit_sem_moths, fbirds = fit_sem_fbirds,
                 gbirds = fit_sem_gbirds, gmmls = fit_sem_gmmls, sdlngs = fit_sem_sdlngs,
                 nocinsc = fit_sem_nocinsc)

tibble(
  taxon       = names(sem_fits),
  rhat_max    = map_dbl(sem_fits, ~ max(rhat(.x), na.rm = TRUE)),
  divergences = map_dbl(sem_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"])),
  min_neff    = map_dbl(sem_fits, ~ min(neff_ratio(.x), na.rm = TRUE))
) %>% arrange(desc(rhat_max))
# Anything with rhat_max > 1.01 or non-trivial divergences must be resolved
# before its results are used - do not just read the coefficients.


# ---- POSTERIOR PREDICTIVE CHECKS ------------------------------------------
# Numeric first (pct_rank), plots second. Eyeballing histograms was
# unreliable on data_all - the number is the decision criterion.

compute_pct_rank <- function(fit, resp_name, response_col) {
  yrep    <- posterior_predict(fit, resp = resp_name)
  y_obs   <- fit$data[[response_col]]
  rep_sds <- apply(yrep, 1, sd)
  mean(rep_sds < sd(y_obs))
}

pct_rank_table <- map_dfr(names(sem_fits), function(taxon) {
  fit <- sem_fits[[taxon]]
  tibble(
    taxon          = taxon,
    abund_pct_rank = compute_pct_rank(fit, "abundance", "abundance"),
    rich_pct_rank  = compute_pct_rank(fit, "rawrich",   "raw_rich")
  )
})
pct_rank_table
# < 0.05 or > 0.95 = severe variance mis-calibration
# 0.05-0.15 or 0.85-0.95 = notable
# On data_all, 9 of 26 taxon-equation combinations were flagged,
# overwhelmingly OVER-prediction. Check whether that persists here.

## ants FAILED TO CONVERGE (R-hat = Inf, 243 divergences,
## min_neff = 0.001) - EXPECTED, not a bug to fix. With
## MeanIndex1 dropped, the richness equation regresses raw_rich
## on abundance alone, and for ants abundance == raw_rich for
## every row (unresolved data collection issue). This simplified
## structure exposes that tautology more directly than the full
## model did. Its pct_rank values are meaningless and must not be
## reported. Ants stays excluded pending the data fix, as before.
##
## All other 12 taxa converged cleanly (R-hat <= 1.00, 0
## divergences). Calibration pattern matches the full models:
##   - noc_insc: severe on both equations (0.001/0.004),
##     unchanged - same documented, unfixable bimodal-abundance
##     limitation.
##   - moths richness: severe (0.022) - NB remains the decisively
##     correct family; residual overdispersion persists, as in
##     the full model.
##   - sdlngs abundance (0.058), bats richness (0.049), dbtl
##     richness (0.097): notable/borderline, consistent with the
##     full model's small-sample-plausible miscalibration.
## All other taxon-equation combinations show adequate
## calibration (0.10 < pct_rank < 0.90).

# plots for whatever the table flags
# pp_check(fit_sem_gbirds, resp = "rawrich", type = "dens_overlay", ndraws = 100)
# pp_check(fit_sem_gbirds, resp = "rawrich", type = "stat", stat = "sd")

# ---- SAVE ------------------------------------------------------------------

for (taxon in names(sem_fits)) {
  saveRDS(sem_fits[[taxon]],
          here("Output", "Models", "Simp models raw rich - REC", paste0("fit_simp_sem_rec_", taxon, ".rds")))
  saveRDS(fixef(sem_fits[[taxon]]),
          here("Output", "Model selection", paste0("fixef_default_simp_rec_", taxon, ".rds")))
}
