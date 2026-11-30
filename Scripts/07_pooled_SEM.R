#############################################################
## 07_pooled_SEM.R
## Pooled (cross-community) main SEM, horseshoe priors, plus plot-level structural equations (MAIN RESULTS)
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv, pca_indexes_rec.csv}
## Output: Output/Models/Simp models raw rich - REC/Pooled/*.rds
## Paths are relative to the project root via here().
#############################################################
#############################################################
## SIMPLIFIED POOLED SEM — data_rec, 13 taxa
##
## SIMPLIFICATION (hypothesis-only paths):
##   abundance : DROP R_RegTime and DeltaIndex1, keep MeanIndex1
##               (H1: mean structure -> abundance)
##   richness  : DROP MeanIndex1, keep R_RegTime (H3 direct),
##               DeltaIndex1 (H2 direct) and the abundance
##               mediator (H1 indirect)
##
## Everything else is unchanged from the full pooled SEM:
## uncorrelated random slopes (||), shape ~ (1|group), exponential(2)
## prior on the shape random-effect SD, no zero-inflation, shared log(abundance+1) mediator
## scaled within taxon, structural equations included for
## consistency but REPORTED FROM THE PLOT-LEVEL FITS (their
## intervals here are deflated ~3.5x by repeated plot rows).
##
## Random-effect terms are simplified to match the fixed effects
## in each equation - keeping random slopes for predictors that
## are no longer in the model would be incoherent.
##
## HORSESHOE ON A ONE-PREDICTOR EQUATION: the simplified
## abundance equation has a single predictor, so horseshoe has
## nothing to shrink it relative to and acts as a heavy-tailed
## weakly-informative prior rather than a selection mechanism.
## Kept for prior consistency across model variants, so that
## full-vs-simplified differences reflect structure rather than
## a mixed prior specification. Watch its convergence.
#############################################################

#############################################################
## PSEUDO-REPLICATION IN THE STRUCTURAL EQUATIONS — TESTED,
## CONFIRMED, AND NOT FIXABLE INSIDE THIS MODEL
##
## MeanIndex1 and DeltaIndex1 are plot-level variables, identical
## across taxa at a given plot. In this taxon-stacked frame each
## plot appears ~12 times, so these two equations treat each
## plot's value as up to 12 independent observations.
##
## Measured against the correct plot-level fit (n = 45):
##   MeanIndex1 ~ log(R_RegTime)
##     plot level : 0.856, SE 0.0777, CI [0.699, 1.007]
##     pooled     : 0.856, SE 0.0218, CI [0.814, 0.899]
##   DeltaIndex1 ~ R_RegTime
##     plot level : -0.136, SE 0.1531, CI [-0.435,  0.159]
##     pooled     : -0.154, SE 0.0437, CI [-0.240, -0.067]
##
## SE deflation factor 3.56 and 3.50 respectively - i.e. exactly
## the predicted sqrt(12). POINT ESTIMATES are essentially
## unaffected, but for DeltaIndex1 the deflation CHANGES THE
## CONCLUSION: the pooled interval excludes zero while the correct
## plot-level interval does not.
##
## The obvious fix, a (1 | Plot_ID) intercept on those equations,
## was tested and FAILS: R-hat 3.58 (MeanIndex1) and 4.22
## (DeltaIndex1), treedepth saturation, low BFMI. With values
## literally identical across taxa within a plot the residual
## sigma collapses toward zero and the plot effect absorbs
## everything, producing a funnel the sampler cannot navigate.
## This is structural geometry, not a tuning problem - do not try
## to rescue it with higher max_treedepth.
##
## DECISION: the structural equations stay in the joint model for
## structural consistency with the per-taxon SEMs, BUT their
## reported coefficients and intervals are taken from the
## plot-level fits below, not from the pooled fit.
## Since the point estimates agree, nothing substantive changes -
## only the uncertainty is sourced from the model that estimates
## it correctly. State this explicitly in the methods.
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

# sanity checks
n_distinct(data_pooled$group)   # 13
nrow(data_pooled)               # 526

data_pooled %>%
  group_by(group) %>%
  summarise(n = n(), mean_la = mean(log_abund_s), sd_la = sd(log_abund_s))
# per-taxon scaling should give mean ~0 / sd ~1 within every group

# how many times does each plot repeat? (the pseudo-replication above)
data_pooled %>% count(Plot_ID) %>% count(n)

# visual check of the shared log mediator transform
data_pooled %>%
  ggplot(aes(x = log_abund_s, y = raw_rich)) +
  geom_point(alpha = 0.4, size = 1) +
  geom_smooth(method = "loess", se = TRUE, span = 1.2, linewidth = 0.6) +
  facet_wrap(~ group, scales = "free_y") +
  theme_classic(base_size = 9)


#############################################################
## PART 0 — PLOT-LEVEL STRUCTURAL EQUATIONS (n = 45)
##
## These are the versions whose coefficients and intervals get
## REPORTED for the two structural paths. The same equations
## inside the pooled model below are kept for structural
## consistency but their intervals are deflated ~3.5x by the
## repeated plot rows (see header) and must not be reported.
##
## Note: no ants filter here. MeanIndex1/DeltaIndex1/R_RegTime
## are plot-level and identical across taxa, so distinct() gives
## the same 45 plots regardless of which taxa are in the frame.
#############################################################

plot_level <- bind_rows(data_rec) %>%
  distinct(Plot_ID, R_RegTime, MeanIndex1, DeltaIndex1) %>%
  mutate(
    RegTime_s    = as.numeric(scale(R_RegTime)),
    logRegTime_s = as.numeric(scale(log(R_RegTime)))
  )
nrow(plot_level)   # 45

fit_mean_plotlevel_hs <- brm(
  MeanIndex1 ~ logRegTime_s,
  data = plot_level, family = gaussian(),
  prior = prior(horseshoe(df = 3), class = "b"),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99)
)

# adapt_delta = 0.999: the single, near-zero slope puts the horseshoe in
# its funnel (14 divergences at 0.99)
fit_delta_plotlevel_hs <- brm(
  DeltaIndex1 ~ RegTime_s,
  data = plot_level, family = gaussian(),
  prior = prior(horseshoe(df = 3), class = "b"),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.999)
)
sum(nuts_params(fit_delta_plotlevel_hs)$Value[nuts_params(fit_delta_plotlevel_hs)$Parameter == "divergent__"])

max(brms::rhat(fit_mean_plotlevel_hs), na.rm = TRUE)
max(brms::rhat(fit_delta_plotlevel_hs), na.rm = TRUE)
fixef(fit_mean_plotlevel_hs)
fixef(fit_delta_plotlevel_hs)

structural_reported <- bind_rows(
  tibble(equation = "MeanIndex1",
         estimate = fixef(fit_mean_plotlevel_hs)["logRegTime_s", "Estimate"],
         lower    = fixef(fit_mean_plotlevel_hs)["logRegTime_s", "Q2.5"],
         upper    = fixef(fit_mean_plotlevel_hs)["logRegTime_s", "Q97.5"]),
  tibble(equation = "DeltaIndex1",
         estimate = fixef(fit_delta_plotlevel_hs)["RegTime_s", "Estimate"],
         lower    = fixef(fit_delta_plotlevel_hs)["RegTime_s", "Q2.5"],
         upper    = fixef(fit_delta_plotlevel_hs)["RegTime_s", "Q97.5"])
)
stopifnot(structural_reported$lower[2] < 0, structural_reported$upper[2] > 0)  # Delta must stay non-significant

# NOT USED — the (1 | Plot_ID) fix was tested and fails to converge
# (R-hat 3.58 / 4.22, treedepth saturation, low BFMI). Kept here only so
# the failed attempt is on record rather than silently absent.
# bf(MeanIndex1  ~ logRegTime_s + (1 | Plot_ID), family = gaussian())
# bf(DeltaIndex1 ~ RegTime_s    + (1 | Plot_ID), family = gaussian())

#############################################################
## POOLED SEM — HORSESHOE PRIORS
#############################################################

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

hs_prior_simp <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich"),
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1"),
  shape_sd_prior
)

fit_simp_hs <- brm(
  bf_pooled_mean + bf_pooled_delta + bf_simp_abund + bf_simp_rich +
    set_rescor(FALSE),
  data = data_pooled,
  prior = hs_prior_simp,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(brms::rhat(fit_simp_hs), na.rm = TRUE)
sum(nuts_params(fit_simp_hs)$Value[
  nuts_params(fit_simp_hs)$Parameter == "divergent__"])
min(neff_ratio(fit_simp_hs), na.rm = TRUE)
summary(fit_simp_hs)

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
    compute_pct_rank(fit_simp_hs, "abundance",   data_pooled$abundance),
    compute_pct_rank(fit_simp_hs, "rawrich",     data_pooled$raw_rich),
    compute_pct_rank(fit_simp_hs, "MeanIndex1",  data_pooled$MeanIndex1),
    compute_pct_rank(fit_simp_hs, "DeltaIndex1", data_pooled$DeltaIndex1))
)
# Full-model reference: abundance 0.096-0.103 (borderline notable, driven
# largely by g_birds), richness 0.31-0.32, structural equations 0.47-0.50.
# Check whether dropping predictors makes abundance calibration worse.

# per group — g_birds is expected at the edge (no ZI in the pooled model)
pp_check(fit_simp_hs, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_simp_hs, resp = "abundance", type = "stat_grouped", group = "group", stat = "sd")
pp_check(fit_simp_hs, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_simp_hs, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "sd")

#############################################################
## SAVE
#############################################################

saveRDS(fit_simp_hs,
        here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_pooled_sem_hs_rec_simp.rds"))
saveRDS(fixef(fit_simp_hs),
        here("Output", "Model selection", "Pooled", "fixef_pooled_sem_hs_rec_simp.rds"))

saveRDS(fit_mean_plotlevel_hs,
        here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_mean_plotlevel_hs_rec.rds"))
saveRDS(fit_delta_plotlevel_hs,
        here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_delta_plotlevel_hs_rec.rds"))
