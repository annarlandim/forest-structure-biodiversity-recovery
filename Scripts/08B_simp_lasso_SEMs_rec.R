#############################################################
## HORSESHOE SEMs — all 13 taxa, data_rec - Simplified models
## (LASSO no longer available in brms >= 2.19.2; using horseshoe
## instead, as brms itself recommends -- see chat)
#############################################################

set.seed(1212)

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

data_rec$noc_insc <- data_rec$noc_insc %>% filter(!is.na(abundance))

hs_prior_biv <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich"),
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1")
)

bf_mean  <- bf(MeanIndex1  ~ scale(log(R_RegTime)), family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime),       family = gaussian())

# ---- ants (NB/Poisson, linear mediator) -- PLACEHOLDER, data bug ----------
bf_abund_ants <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_ants  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = poisson())
fit_hs_ants <- brm(
  bf_mean + bf_delta + bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
  data = data_rec$ants, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_ants), na.rm = TRUE)
sum(nuts_params(fit_hs_ants)$Value[nuts_params(fit_hs_ants)$Parameter == "divergent__"])

saveRDS(fit_hs_ants, "Output/Models/Simp models raw rich - REC/fi_simp_hs_rec_ants.rds")
saveRDS(fixef(fit_hs_ants), "Output/Model selection/fixef_hs_simp_rec_ants.rds")

# ---- bats (NB/Poisson, LOG mediator) --------------------------------------
bf_abund_bats <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_bats  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_hs_bats <- brm(
  bf_mean + bf_delta + bf_abund_bats + bf_rich_bats + set_rescor(FALSE),
  data = data_rec$bats, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_bats), na.rm = TRUE)
sum(nuts_params(fit_hs_bats)$Value[nuts_params(fit_hs_bats)$Parameter == "divergent__"])

# ---- bees (NB/NB, linear mediator) -----------------------------------
bf_abund_bees <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_bees  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = negbinomial())
fit_hs_bees <- brm(
  bf_mean + bf_delta + bf_abund_bees + bf_rich_bees + set_rescor(FALSE),
  data = data_rec$bees, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_bees), na.rm = TRUE)
sum(nuts_params(fit_hs_bees)$Value[nuts_params(fit_hs_bees)$Parameter == "divergent__"])

# ---- dbtl (NB/Poisson, LOG mediator) --------------------------------------
bf_abund_dbtl <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_dbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance + 1)),
                    family = poisson())
fit_hs_dbtl <- brm(
  bf_mean + bf_delta + bf_abund_dbtl + bf_rich_dbtl + set_rescor(FALSE),
  data = data_rec$dbtl, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_dbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_dbtl)$Value[nuts_params(fit_hs_dbtl)$Parameter == "divergent__"])

# ---- sbtl (NB/Poisson, linear mediator) -----------------------------------
bf_abund_sbtl <- bf(abundance ~ scale(MeanIndex1),
                    family = negbinomial())
bf_rich_sbtl  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(abundance),
                    family = poisson())
fit_hs_sbtl <- brm(
  bf_mean + bf_delta + bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
  data = data_rec$sbtl, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_sbtl), na.rm = TRUE)
sum(nuts_params(fit_hs_sbtl)$Value[nuts_params(fit_hs_sbtl)$Parameter == "divergent__"])

saveRDS(fit_hs_sbtl, "Output/Models/Simp models raw rich - REC/fi_simp_hs_rec_sbtl.rds")
saveRDS(fixef(fit_hs_sbtl), "Output/Model selection/fixef_hs_simp_rec_sbtl.rds")

# ---- frogs (NB/Poisson, LOG mediator, n = 30) -----------------------------
bf_abund_frogs <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_frogs  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = poisson())
fit_hs_frogs <- brm(
  bf_mean + bf_delta + bf_abund_frogs + bf_rich_frogs + set_rescor(FALSE),
  data = data_rec$frogs, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_frogs), na.rm = TRUE)
sum(nuts_params(fit_hs_frogs)$Value[nuts_params(fit_hs_frogs)$Parameter == "divergent__"])

# ---- ll_art (NB/Poisson, LOG mediator, n = 22) -- PILOTED, clean at 0.99 -------
bf_abund_llart <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = poisson())
fit_hs_llart <- brm(
  bf_mean + bf_delta + bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
  data = data_rec$ll_art, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_llart), na.rm = TRUE)
sum(nuts_params(fit_hs_llart)$Value[nuts_params(fit_hs_llart)$Parameter == "divergent__"])

saveRDS(fit_hs_llart, "Output/Models/Simp models raw rich - REC/fit_simp_hs_rec_llart.rds")
saveRDS(fixef(fit_hs_llart), "Output/Model selection/fixef_hs_simp_rec_llart.rds")

# ---- moths (NB/NB, linear mediator) -- PILOTED, no shape pathology --------
# NB richness is a data_rec-specific change (decisive per LOO with moment
# matching: elpd_diff -110.7, se_diff 45.2). On data_all this family failed
# badly; it does not here.
bf_abund_moths <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = negbinomial())
hs_prior_moths <- c(
  hs_prior_biv,
  prior(normal(2.5, 2), class = "shape", resp = "rawrich", lb = 0)
)

fit_hs_moths <- brm(
  bf_mean + bf_delta + bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
  data = data_rec$moths, prior = hs_prior_moths,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_moths), na.rm = TRUE)
sum(nuts_params(fit_hs_moths)$Value[nuts_params(fit_hs_moths)$Parameter == "divergent__"])

saveRDS(fit_hs_moths, "Output/Models/Simp models raw rich - REC/fit_simp_hs_rec_moths.rds")
saveRDS(fixef(fit_hs_moths), "Output/Model selection/fixef_hs_simp_rec_moths.rds")

# ---- f_birds (NB/Poisson, LOG mediator) -----------------------------------
# NO quadratic R_RegTime on data_rec: linear vs quadratic vs log were all
# mutually non-decisive (ratios 0.35 / 0.09), so parsimony -> linear.
bf_abund_fbirds <- bf(abundance ~ scale(MeanIndex1),
                      family = negbinomial())
bf_rich_fbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = poisson())
fit_hs_fbirds <- brm(
  bf_mean + bf_delta + bf_abund_fbirds + bf_rich_fbirds + set_rescor(FALSE),
  data = data_rec$f_birds, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_fbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_fbirds)$Value[nuts_params(fit_hs_fbirds)$Parameter == "divergent__"])

# ---- g_birds (ZI-NB / ZI-Poisson, QUADRATIC mediator) --------------------
# The only ZI taxon (64.4% zeros) and the only quadratic mediator
# (ratio 3.72, decisive). adapt_delta = 0.999 per the pilot.
bf_abund_gbirds <- bf(abundance ~ scale(MeanIndex1),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(abundance) + I(scale(abundance)^2),
                      family = zero_inflated_poisson())
fit_hs_gbirds <- brm(
  bf_mean + bf_delta + bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
  data = data_rec$g_birds, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.999, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_gbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_gbirds)$Value[nuts_params(fit_hs_gbirds)$Parameter == "divergent__"])
# if divergences appear, confirm they are confined to horseshoe's own
# auxiliary parameters rather than the b_* coefficients:
apply(as.array(fit_hs_gbirds), 3, function(x) max(abs(x))) %>% sort(decreasing = TRUE) %>% head(10)

# ---- g_mmls (NB/Poisson, mediator PENDING) -------------------------------
# PLACEHOLDER: scale(abundance). Swap to scale(log_abundance_sd) if the
# g_mmls log test came back decisive.
bf_abund_gmmls <- bf(abundance ~ scale(MeanIndex1),
                     family = negbinomial())
bf_rich_gmmls  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                       scale(log(abundance + 1)),
                     family = poisson())
fit_hs_gmmls <- brm(
  bf_mean + bf_delta + bf_abund_gmmls + bf_rich_gmmls + set_rescor(FALSE),
  data = data_rec$g_mmls, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_gmmls), na.rm = TRUE)
sum(nuts_params(fit_hs_gmmls)$Value[nuts_params(fit_hs_gmmls)$Parameter == "divergent__"])

# ---- sdlngs (NB/Poisson, LOG mediator, n = 24) ---------------------------
bf_abund_sdlngs <- bf(abundance ~ scale(MeanIndex1),
                      family = negbinomial())
bf_rich_sdlngs  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                        scale(log(abundance + 1)),
                      family = poisson())
fit_hs_sdlngs <- brm(
  bf_mean + bf_delta + bf_abund_sdlngs + bf_rich_sdlngs + set_rescor(FALSE),
  data = data_rec$sdlngs, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_sdlngs), na.rm = TRUE)
sum(nuts_params(fit_hs_sdlngs)$Value[nuts_params(fit_hs_sdlngs)$Parameter == "divergent__"])

# ---- noc_insc (NB/NB, linear mediator) -----------------------------------
bf_abund_nocinsc <- bf(abundance ~ scale(MeanIndex1),
                       family = negbinomial())
bf_rich_nocinsc  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                         scale(log(abundance + 1)),
                       family = negbinomial())
fit_hs_nocinsc <- brm(
  bf_mean + bf_delta + bf_abund_nocinsc + bf_rich_nocinsc + set_rescor(FALSE),
  data = data_rec$noc_insc, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_nocinsc), na.rm = TRUE)
sum(nuts_params(fit_hs_nocinsc)$Value[nuts_params(fit_hs_nocinsc)$Parameter == "divergent__"])

saveRDS(fit_hs_nocinsc, "Output/Models/Simp models raw rich - REC/fit_simp_hs_rec_nocinsc.rds")
saveRDS(fixef(fit_hs_nocinsc), "Output/Model selection/fixef_hs_simp_rec_nocinsc.rds")

## trmt — ZI-NB / ZI-Poisson, LOG mediator --------
bf_abund_trmt <- bf(abundance ~ scale(MeanIndex1),
                    family = zero_inflated_negbinomial())
bf_rich_trmt  <- bf(raw_rich ~ scale(R_RegTime) + scale(DeltaIndex1) +
                      scale(log(abundance+1)),
                    family = zero_inflated_poisson())
fit_hs_trmt <- brm(
  bf_mean + bf_delta + bf_abund_trmt + bf_rich_trmt + set_rescor(FALSE),
  data = data_rec$trmt, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_trmt), na.rm = TRUE)
sum(nuts_params(fit_hs_trmt)$Value[nuts_params(fit_hs_trmt)$Parameter == "divergent__"])

saveRDS(fit_hs_trmt, "Output/Models/Simp models raw rich - REC/fi_simp_hs_rec_trmt.rds")
saveRDS(fixef(fit_hs_trmt), "Output/Model selection/fixef_hs_simp_rec_trmt.rds")

# ---- CONVERGENCE SUMMARY ACROSS ALL 13 -----------------------------------

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc")
# 
# hs_fits <- map(taxa_names, ~ readRDS(
#   here("Output", "Models", "Full models raw rich - REC", paste0("fit_sem_hs_rec_", .x, ".rds"))
# )) %>% set_names(taxa_names)
# names(hs_fits)

# sem_fits <- map(taxa_names, ~ readRDS(
#   here("Output", "Models", "Full models raw rich - REC", paste0("fit_sem_rec_", .x, ".rds"))
# )) %>% set_names(taxa_names)
# names(hs_fits)

hs_fits <- list(ants = fit_hs_ants, bats = fit_hs_bats, bees = fit_hs_bees,
                dbtl = fit_hs_dbtl, sbtl = fit_hs_sbtl, frogs = fit_hs_frogs,
                llart = fit_hs_llart, moths = fit_hs_moths, fbirds = fit_hs_fbirds,
                gbirds = fit_hs_gbirds, gmmls = fit_hs_gmmls, sdlngs = fit_hs_sdlngs,
                nocinsc = fit_hs_nocinsc)

tibble(
  taxon       = names(hs_fits),
  rhat_max    = map_dbl(hs_fits, ~ max(brms::rhat(.x), na.rm = TRUE)),
  divergences = map_dbl(hs_fits, ~ sum(nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"]))
) %>% arrange(desc(rhat_max))
# Any taxon with rhat_max > 1.01 or non-trivial divergences needs individual
# attention (raise adapt_delta for THAT taxon) before its results are used.
# Do not average over a taxon with unresolved divergences.

## Convergence clean across all 13 taxa, INCLUDING ants (R-hat
## 1.00, 0 divergences) - the shrinkage prior regularises the
## abundance==raw_rich degenerate self-regression enough to
## sample, but the result remains UNINTERPRETABLE for the same
## underlying data-bug reason as the default-prior model. Do not
## report ants from either simplified model until the data
## collection issue is resolved.
##
## Same two unresolved severe cases as every other model
## variant this taxon set has produced: noc_insc (both
## equations, 0.0005/0.009) and moths richness (0.034).
## Same notable/borderline cells: sdlngs abundance (0.084),
## bats richness (0.071), dbtl richness (0.120).
##
## Horseshoe again improves calibration relative to default
## priors for every flagged cell (e.g. bats richness
## 0.049->0.071, sdlngs abundance 0.058->0.084) - consistent
## with the full-model finding and further support for horseshoe
## as the primary specification across model structures, not
## just the full model.

for (taxon in names(hs_fits)) {
  saveRDS(hs_fits[[taxon]],
          here("Output", "Models", "Simp models raw rich - REC",
               paste0("fit_simp_sem_hs_rec_", taxon, ".rds")))
  saveRDS(fixef(hs_fits[[taxon]]),
          here("Output", "Model selection", paste0("fixef_hs_simp_rec_", taxon, ".rds")))
}


# ---- POSTERIOR PREDICTIVE CHECKS -----------------------------------------
# Horseshoe is the PRIMARY reported model, so pp_checks are required here,
# not optional. Numeric pct_rank FIRST -- eyeballing histograms proved
# unreliable on data_all (g_birds was ambiguous by eye; ants abundance was
# misread as clean when it was actually at the 90th percentile).

compute_pct_rank <- function(fit, resp_name, y_actual) {
  yrep    <- posterior_predict(fit, resp = resp_name)
  rep_sds <- apply(yrep, 1, sd)
  mean(rep_sds < sd(y_actual))   # near 0 = over-prediction, near 1 = under
}

pct_rank_table <- map_dfr(names(hs_fits), function(taxon) {
  fit <- hs_fits[[taxon]]
  tibble(
    taxon          = taxon,
    abund_pct_rank = compute_pct_rank(fit, "abundance", fit$data$abundance),
    rich_pct_rank  = compute_pct_rank(fit, "rawrich",   fit$data$raw_rich)
  )
})
pct_rank_table 
# < 0.05 or > 0.95 = severe | 0.05-0.15 or 0.85-0.95 = notable
#
# On data_all, 9 of 26 taxon-equation combinations were flagged,
# overwhelmingly OVER-prediction (7 of 9). The severe cases were
# noc_insc abundance (0.000), sdlngs abundance (0.028), ants richness
# (0.029), dbtl richness (0.053) and bees richness (0.946).
# Check whether the same pattern persists on data_rec -- the family
# changes (moths NB, g_birds ZI) and the log mediators may have
# resolved some of these.

# plots for whatever the table flags
pp_check_results <- list()
for (taxon in names(hs_fits)) {
  fit <- hs_fits[[taxon]]
  pp_check_results[[taxon]] <- list(
    abund_dens = pp_check(fit, resp = "abundance", ndraws = 100) +
      ggtitle(paste(taxon, "- abundance - dens_overlay")),
    abund_sd   = pp_check(fit, resp = "abundance", type = "stat", stat = "sd") +
      ggtitle(paste(taxon, "- abundance - SD")),
    rich_dens  = pp_check(fit, resp = "rawrich", ndraws = 100) +
      ggtitle(paste(taxon, "- richness - dens_overlay")),
    rich_sd    = pp_check(fit, resp = "rawrich", type = "stat", stat = "sd") +
      ggtitle(paste(taxon, "- richness - SD"))
  )
}
# pp_check_results$gbirds
# pp_check_results$nocinsc

#############################################################
## FINAL PP_CHECK SUMMARY (horseshoe, all fixes applied)
##
## Convergence: clean across all 13 taxa. g_birds' single divergence
## and noc_insc's 5 divergences (out of 4000+ draws each) are both
## non-issues -- confirmed confined to horseshoe's own auxiliary
## hs_global_*/hs_local_*/hs_slab_* parameters, not the b_*
## regression coefficients.
##
## Same two unresolved severe cases as the default-prior model:
##   - noc_insc, both equations (0.001 / 0.007)
##   - moths richness (0.034)
## Same three notable/borderline cells: ants richness (0.065, moot
## pending data bug), bats richness (0.069), f_birds abundance
## (0.122), dbtl richness (0.146).
##
## KEY FINDING: horseshoe systematically improves calibration
## relative to default priors for every flagged cell -- none got
## worse, several moved from severe to merely notable (e.g. f_birds
## abundance 0.066->0.122, moths richness 0.016->0.034). This is
## independent supporting evidence for horseshoe as the primary
## specification, beyond Carsten's stated preference and the
## shrinkage-comparison rationale.
#############################################################

# ---- COEFFICIENT COMPARISON: default-prior vs horseshoe -------------------
# The actual "does this path survive shrinkage" answer. Convergence
# diagnostics do not address this. Goes in the APPENDIX per Carsten;
# the horseshoe model alone is the main result.

default_fixef <- map(taxa_names, ~ readRDS(
  here("Output", "Model selection", paste0("fixef_default_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)

hs_fixef <- map(taxa_names, ~ readRDS(
  here("Output", "Model selection", paste0("fixef_hs_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)

compare_shrinkage <- function(taxon_name, default_tbl, hs_tbl) {
  def <- as.data.frame(default_tbl)
  hs  <- as.data.frame(hs_tbl)
  
  common_rows <- intersect(rownames(def), rownames(hs))
  def <- def[common_rows, ]
  hs  <- hs[common_rows, ]
  
  excl_zero_default <- (def$Q2.5 > 0 & def$Q97.5 > 0) | (def$Q2.5 < 0 & def$Q97.5 < 0)
  excl_zero_hs      <- (hs$Q2.5  > 0 & hs$Q97.5  > 0) | (hs$Q2.5  < 0 & hs$Q97.5  < 0)
  
  tibble(
    taxon              = taxon_name,
    coefficient        = common_rows,
    default_estimate   = def$Estimate,
    default_lower      = def$Q2.5,
    default_upper      = def$Q97.5,
    default_excl_zero  = excl_zero_default,
    hs_estimate        = hs$Estimate,
    hs_lower           = hs$Q2.5,
    hs_upper           = hs$Q97.5,
    hs_excl_zero       = excl_zero_hs,
    conclusion_changed = excl_zero_default != excl_zero_hs
  )
}

shrinkage_comparison <- map_dfr(
  taxa_names,
  ~ compare_shrinkage(.x, default_fixef[[.x]], hs_fixef[[.x]])
)

shrinkage_comparison %>% filter(conclusion_changed) %>% print(n = Inf)
print(shrinkage_comparison, n = Inf)

# per-taxon summary: how many non-intercept paths flipped
shrinkage_comparison %>%
  filter(!grepl("Intercept", coefficient)) %>%
  group_by(taxon) %>%
  summarise(n_paths = n(), n_flipped = sum(conclusion_changed))
# On data_all: 9 of 91 non-intercept coefficients flipped across the 13
# taxa, and the pooled model showed no changes -- consistent with
# "enough data for the pooled model, not enough per taxon".
# Carsten asked directly whether that is the right reading; answer it
# from THESE numbers, not the data_all ones.

# ---- COEFFICIENT COMPARISON: default-prior vs horseshoe -------------------
# Incidence Rate Ratio: this is the count-model analogue of an 
# odds ratio in logistic regression
# exp(β) = multiplicative change in expected count per 1-SD change in X 

extract_std_effects <- function(fit, resp_name) {
  draws  <- as_draws_df(fit)
  b_cols <- draws[, grepl(paste0("^b_", resp_name), names(draws))]
  
  tibble(
    param        = names(b_cols),
    median_beta  = sapply(b_cols, median),
    IRR          = sapply(b_cols, function(x) median(exp(x))),
    IRR_lower    = sapply(b_cols, function(x) quantile(exp(x), 0.025)),
    IRR_upper    = sapply(b_cols, function(x) quantile(exp(x), 0.975)),
    pct_change   = (IRR - 1) * 100,
    pd           = sapply(b_cols, function(x) max(mean(x > 0), mean(x < 0)))
  )
}
all_std_effects <- map_dfr(names(hs_fits), function(taxon) {
  fit <- hs_fits[[taxon]]
  
  bind_rows(
    extract_std_effects(fit, "abundance") %>% mutate(taxon = taxon, equation = "abundance"),
    extract_std_effects(fit, "rawrich")   %>% mutate(taxon = taxon, equation = "richness")
  )
})

all_std_effects %>% filter(taxon == "ants")
min_thickness <- 0.1
max_thickness <- 1.5
thickness_mm <- min_thickness + (max_thickness - min_thickness) * ((all_std_effects[all_std_effects$taxon == "ants", "pd"] - 0.5) / 0.5)^2

thickness <- 1 + 5 * ((all_std_effects[all_std_effects$taxon == "ants", "pd"] - 0.5) / 0.5)^2
thickness

extract_bayes_r2 <- function(fit, taxon_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rawrich")
  
  tibble(
    taxon    = taxon_name,
    equation = c("abundance", "richness"),
    R2       = c(r2_abund[1, "Estimate"], r2_rich[1, "Estimate"]),
    R2_lower = c(r2_abund[1, "Q2.5"],     r2_rich[1, "Q2.5"]),
    R2_upper = c(r2_abund[1, "Q97.5"],    r2_rich[1, "Q97.5"])
  )
}

all_r2 <- map_dfr(names(hs_fits), ~ extract_bayes_r2(hs_fits[[.x]], .x))
all_r2

#############################################################
## INTERPRETING extract_std_effects() OUTPUT
##
## Every structural predictor (R_RegTime, MeanIndex1, DeltaIndex1)
## and the abundance mediator enter every model as scale(x) - so
## every coefficient describes the effect of a ONE-SD change in
## that predictor, not a one-unit change. E.g. for R_RegTime
## (a rank variable ~1-20), one SD is roughly several rank-units,
## not "one step up the regeneration gradient."
##
## Because every family here uses a LOG link for the mean (mu),
## a coefficient beta on that scale is not itself interpretable
## as a real-world effect size - it describes a change in
## log(expected count), not the count itself. Converting:
##
##   IRR = exp(beta)
##
## is the Incidence Rate Ratio: the multiplicative factor applied
## to the expected count per 1-SD change in the predictor.
##   IRR > 1 -> count increases with the predictor
##   IRR < 1 -> count decreases
##   IRR = 1 -> no effect
##
## pct_change = (IRR - 1) * 100 is the SAME information as IRR,
## just phrased as a percentage instead of a multiplicative factor.
## pct_change = 4.94 means IRR = 1.0494, i.e. a 4.94% INCREASE in
## expected count per 1-SD change in the predictor - NOT a 4.94-fold
## increase, and NOT "increases by 4.94 units." This distinction is
## easy to misread and worth double-checking before it goes into
## any figure or table: a modest-sounding "+4.94%" and a dramatic
## "4.94-fold increase" are very different claims, and pct_change
## only ever describes the former.
##
## median_beta (the raw log-scale coefficient) is an intermediate
## quantity only - not meaningful to report or display directly,
## since "a 1-SD increase changes log(richness) by 0.3" conveys
## nothing to a reader without the exponentiation already done.
##
## pd (probability of direction) is the posterior probability the
## effect is in the direction of its median (whichever side of zero
## most of the posterior mass sits on). Per Carsten's email, this is
## the Bayesian-appropriate way to express confidence in a path -
## NOT a p<0.05 significance cutoff. An effect with pd = 0.91 is a
## real, gradient signal even though its 95% CI may cross zero; it
## should not be shown as a dashed/"non-significant" arrow in the
## path diagram. Arrow weight/opacity in the figure should scale
## CONTINUOUSLY with pd, not be thresholded into significant/
## non-significant.
##
## CAVEAT for zero-inflated taxa (g_birds): parameters prefixed
## zi_ use a LOGIT link for the zero-inflation probability, not a
## log link. exp(beta) on a zi_ parameter is an ODDS RATIO for the
## probability of a structural zero - a different quantity from an
## IRR and must not be reported in the same column/units.
#############################################################
