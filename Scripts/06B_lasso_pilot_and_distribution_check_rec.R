#############################################################
## HORSESHOE — PRIOR CHECK + CONVERGENCE PILOT (data_rec)
##
## Run 05_full_SEMs_data_rec.R first (needs data_rec).
##
## WHY THIS IS SHORTER THAN THE data_all VERSION:
## The old distribution check tested three formula shapes
## (3-predictor, 4-predictor, 5-term quadratic) and all three
## gave the same implied effect range - median ~1.0, 90% CI
## roughly 0.13x-8x per SD. That established horseshoe(df=3)
## with the DEFAULT scale_global as appropriately weakly
## informative, and no par_ratio tightening was needed.
##
## Two of those three shapes no longer exist on data_rec (all
## structural predictors are linear now). But two genuinely NEW
## things do, and neither was ever prior-checked:
##   1. zero-inflated families (g_birds)
##   2. the log-transformed abundance mediator
## So: drop the three old checks, run these two.
##
## The old PILOT was for brms::lasso(), which is not being used.
## It is replaced here with a convergence pilot on the three
## structurally novel/hardest fits.
#############################################################


library(bayesplot)
library(posterior)

resp_data <- readRDS("Data/Processed/resp_data.RDS")
str(resp_data)
exp_data <- read.csv("Data/Processed/pca_indexes.csv")
str(exp_data)

pca_ind_rec <- read.csv("Data/Processed/pca_indexes_rec.csv")

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))
range(global_rank$R_RegTime_global)
global_rank %>% filter(RegTime == 120) %>% distinct(R_RegTime_global)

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

for (taxon in names(data_rec)) {
  data_rec[[taxon]]$abundance_sd <- data_rec[[taxon]]$abundance / sd(data_rec[[taxon]]$abundance)
}

# =============================================================
# PART A — PRIOR PREDICTIVE CHECKS (2 new shapes only)
# =============================================================

hs_check <- prior(horseshoe(df = 3), class = "b")

## A1. zero-inflated Poisson richness (g_birds) --------------------------
## Does horseshoe behave sensibly when the family carries an extra
## zi parameter? The zi parameter is NOT under class="b", so it should
## be unaffected - confirm rather than assume.

fit_prior_gbirds <- brm(
  bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
       abundance_sd + I(abundance_sd^2),
     family = zero_inflated_poisson()),
  data = data_rec$g_birds,
  prior = hs_check,
  sample_prior = "only",
  cores = 4, chains = 4
)

draws_g  <- as_draws_df(fit_prior_gbirds)
b_cols_g <- draws_g[, grepl("^b_", names(draws_g))]

mcmc_areas(draws_g, pars = names(b_cols_g))
apply(b_cols_g, 2, function(x) quantile(exp(x), probs = c(0.05, 0.5, 0.95)))
# Expect medians ~1.0 and a 90% interval in the same ~0.1x-8x range as
# before. Ignore b_Intercept - it is not under the horseshoe (only
# class="b" is targeted), so its wide interval is expected and
# non-diagnostic. Also check the quadratic term specifically: a squared
# predictor has a different natural scale than a linear one.


## A2. log-transformed mediator (bats) -----------------------------------
## log_abundance_sd is on a different scale from scale(abundance).
## Since horseshoe's shrinkage is scale-dependent, confirm the implied
## effect range is still reasonable for this predictor.

fit_prior_bats <- brm(
  bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
       log(abundance_sd),
     family = poisson()),
  data = data_rec$bats,
  prior = hs_check,
  sample_prior = "only",
  cores = 4, chains = 4
)

draws_b  <- as_draws_df(fit_prior_bats)
b_cols_b <- draws_b[, grepl("^b_", names(draws_b))]

mcmc_areas(draws_b, pars = names(b_cols_b))
apply(b_cols_b, 2, function(x) quantile(exp(x), probs = c(0.05, 0.5, 0.95)))
# If b_log_abundance_sd's 90% interval is much WIDER than the scaled
# structural predictors', that is a real argument for scaling the log
# mediator too (see the DECISION POINT note in 05_full_SEMs_data_rec.R).


# =============================================================
# PART B — CONVERGENCE PILOT (3 taxa, chosen for structure)
# =============================================================
## Not a random sample - these three span the structurally novel
## and hardest fits in the new pipeline:
##   g_birds : ZI on BOTH equations + quadratic mediator + horseshoe.
##             Two shrinkage/mixture mechanisms stacked on 45 rows.
##             If anything breaks, expect it here.
##   ll_art  : n = 22 with 4 predictors, NB on both equations.
##             Least data per parameter in the whole set.
##   moths   : NB richness is NEW on data_rec, and moths has a
##             documented history of NB shape pathology
##             (715 divergences, shape into the septillions on
##             data_all). Direct test of whether that recurs.
##
## Starting at adapt_delta = 0.99 rather than 0.999. The old pilot's
## 0.999 came from data_all specs that no longer exist - do not
## inherit it. Escalate only if these show divergences.

hs_prior_biv <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich")
)

## B1. g_birds ------------------------------------------------------------

bf_abund_gbirds <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      family = zero_inflated_negbinomial())
bf_rich_gbirds  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                        abundance_sd + I(abundance_sd^2),
                      family = zero_inflated_poisson())
fit_hs_pilot_gbirds <- brm(
  bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
  data = data_rec$g_birds, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_pilot_gbirds), na.rm = TRUE)
sum(nuts_params(fit_hs_pilot_gbirds)$Value[nuts_params(fit_hs_pilot_gbirds)$Parameter == "divergent__"])
sum(nuts_params(fit_hs_pilot_gbirds)$Value[nuts_params(fit_hs_pilot_gbirds)$Parameter == "treedepth__"] == 12)

fit_hs_pilot_gbirds_v2 <- update(fit_hs_pilot_gbirds, control = list(adapt_delta = 0.999, max_treedepth = 12))
max(brms::rhat(fit_hs_pilot_gbirds_v2), na.rm = TRUE)
sum(nuts_params(fit_hs_pilot_gbirds_v2)$Value[nuts_params(fit_hs_pilot_gbirds_v2)$Parameter == "divergent__"])

mcmc_parcoord(as.array(fit_hs_pilot_gbirds_v2), np = nuts_params(fit_hs_pilot_gbirds_v2))
draws_array <- as.array(fit_hs_pilot_gbirds_v2)
np <- nuts_params(fit_hs_pilot_gbirds_v2)
apply(draws_array, 3, function(x) max(abs(x))) %>% sort(decreasing = TRUE) %>% head(10)

## B2. ll_art -------------------------------------------------------------
bf_abund_llart <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_llart  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       log(abundance_sd),
                     family = negbinomial())
fit_hs_pilot_llart <- brm(
  bf_abund_llart + bf_rich_llart + set_rescor(FALSE),
  data = data_rec$ll_art, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_pilot_llart), na.rm = TRUE)
sum(nuts_params(fit_hs_pilot_llart)$Value[nuts_params(fit_hs_pilot_llart)$Parameter == "divergent__"])

## B3. moths --------------------------------------------------------------
bf_abund_moths <- bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                     family = negbinomial())
bf_rich_moths  <- bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(abundance),
                     family = negbinomial())
fit_hs_pilot_moths <- brm(
  bf_abund_moths + bf_rich_moths + set_rescor(FALSE),
  data = data_rec$moths, prior = hs_prior_biv,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  save_pars = save_pars(all = TRUE)
)
max(brms::rhat(fit_hs_pilot_moths), na.rm = TRUE)
sum(nuts_params(fit_hs_pilot_moths)$Value[nuts_params(fit_hs_pilot_moths)$Parameter == "divergent__"])
# check the shape parameter specifically - this is the one that blew up
# on data_all
rhat(fit_hs_pilot_moths)[grepl("shape", names(rhat(fit_hs_pilot_moths)))]


# ---- DECISION -------------------------------------------------------------
# All three clean (R-hat <= 1.01, ~no divergences, no treedepth
# saturation) -> use adapt_delta = 0.99 for the full 13-taxon run.
#
# Only g_birds struggles -> raise adapt_delta for g_birds ALONE rather
# than penalising all 13 with slower sampling.
#
# Several struggle -> raise to 0.999 uniformly and re-pilot before
# committing to the full run.
#
# moths shows shape pathology again -> that is a real finding about the
# NB richness family under horseshoe, not a tuning problem. Stop and
# reconsider rather than cranking adapt_delta.