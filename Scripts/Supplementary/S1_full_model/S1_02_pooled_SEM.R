#############################################################
## S1_02_pooled_SEM.R
## SI full model: pooled (cross-community) full SEM, horseshoe priors, and LOO comparison with the main model
##
## Input : Data/Processed/*, Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_hs_rec_simp.rds (from 07)
## Output: Output/Models/Full models raw rich - REC/Pooled/fit_pooled_sem_hs_rec.rds
##
## The structural equations (time -> amount of structure, time -> heterogeneity)
## are identical in the full and main models; they are reported from the
## plot-level fits in 07_pooled_SEM.R.
## Paths are relative to the project root via here().
#############################################################
#############################################################
## POOLED SEM — data_rec, 13 taxa as random effects
## All four equations fitted JOINTLY, horseshoe priors
##
## Structure now mirrors the per-taxon SEMs: abundance, richness,
## MeanIndex1 and DeltaIndex1 in one brm() call with
## set_rescor(FALSE), rather than separate abundance and richness
## models.
##
## SPECIFICATION (settled earlier on data_rec):
##   - uncorrelated random slopes (||). Correlated slopes converge
##     on data_rec (R-hat 1.010, 0 divergences) but every
##     correlation CI spans zero with widths of 1.2-1.5 on a
##     [-1,1] parameter - the LKJ prior handed back. 10
##     unidentified parameters cost sampling efficiency
##     (Bulk_ESS down to 513) for nothing.
##   - shape ~ (1 | group) for both count equations. Decisively
##     better than a shared shape: elpd_diff -80.8, se_diff 12.6.
##     Not optional for richness: per-taxon families are mixed
##     (Poisson for most, NB for ll_art/moths/noc_insc, ZI-Poisson
##     for g_birds), and a group-varying shape can absorb that
##     while a shared one cannot.
##   - exponential(2) prior on the shape random-effect SD.
##   - NO zero-inflation. zi ~ (1|group) was non-decisive
##     (ratio 1.52). g_birds' misfit documented as a limitation.
##   - shared mediator transform log(abundance + 1), scaled WITHIN
##     taxon. Majority choice: log for 7 taxa, linear for 4,
##     quadratic for 1 (g_birds). bees, g_birds and noc_insc
##     visibly deviate from a log-straightened relationship even
##     after per-taxon scaling -> state as a known simplification.
##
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


# ---- FORMULAS -------------------------------------------------------------
# Structural equations use the functional forms settled on the 45 plots:
# MeanIndex1 is LOG in R_RegTime (decisive, ratio 2.93), DeltaIndex1 is
# LINEAR (quadratic non-decisive, ratio 0.35). No random slopes: these
# variables do not vary by taxon, so there is nothing taxon-specific for a
# group-level term to estimate.

bf_pooled_abund <- bf(
  abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_pooled_rich <- bf(
  raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
    (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
  shape ~ (1 | group),
  family = negbinomial()
)

bf_pooled_mean  <- bf(MeanIndex1  ~ logRegTime_s, family = gaussian())
bf_pooled_delta <- bf(DeltaIndex1 ~ RegTime_s,  family = gaussian())

#############################################################
## POOLED FULL SEM — HORSESHOE PRIORS
#############################################################

## Applied to the population-level (class = "b") coefficients of
## all four equations, matching the per-taxon SEMs. NOT applied to
## the random-effect SDs: shrinking those would change how much
## partial pooling happens, a different question from "which
## population-level paths are real".
##
## The two structural equations have a single predictor each, so
## horseshoe has nothing to shrink them relative to and behaves as
## a heavy-tailed weakly-informative prior there rather than as a
## selection mechanism. Kept for prior consistency across
## equations so that default-vs-horseshoe differences reflect
## structure, not a mixed prior specification - same reasoning
## used for the simplified per-taxon models.
##
## Response names: brms strips underscores, so raw_rich -> rawrich.

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

hs_prior_pooled <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich"),
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1"),
  shape_sd_prior
)

fit_pooled_hs <- brm(
  bf_pooled_mean + bf_pooled_delta + bf_pooled_abund + bf_pooled_rich + 
    set_rescor(FALSE),
  data = data_pooled,
  prior = hs_prior_pooled,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(brms::rhat(fit_pooled_hs), na.rm = TRUE)
sum(nuts_params(fit_pooled_hs)$Value[
  nuts_params(fit_pooled_hs)$Parameter == "divergent__"])
summary(fit_pooled_hs)
summary(fit_pooled_hs)$random$group

# if divergences appear, check whether they sit in horseshoe's own
# auxiliary machinery rather than in the b_* coefficients — that pattern
# was benign in the per-taxon fits:

min(neff_ratio(fit_pooled_hs), na.rm = TRUE)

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
    compute_pct_rank(fit_pooled_hs, "abundance",   data_pooled$abundance),
    compute_pct_rank(fit_pooled_hs, "rawrich",     data_pooled$raw_rich),
    compute_pct_rank(fit_pooled_hs, "MeanIndex1",  data_pooled$MeanIndex1),
    compute_pct_rank(fit_pooled_hs, "DeltaIndex1", data_pooled$DeltaIndex1))
)
# <0.05 or >0.95 severe | 0.05-0.15 or 0.85-0.95 notable

# aggregate
pp_check(fit_pooled_hs, resp = "abundance", type = "stat", stat = "mean")
pp_check(fit_pooled_hs, resp = "abundance", type = "stat", stat = "sd")
pp_check(fit_pooled_hs, resp = "rawrich",   type = "stat", stat = "mean")
pp_check(fit_pooled_hs, resp = "rawrich",   type = "stat", stat = "sd")

# per group — the important one, given the shared family/shape risk.
# EXPECT g_birds at the edge in both count equations: it needs
# zero-inflation individually (64.4% zeros) and this model has none
# (zi ~ (1|group) was non-decisive, ratio 1.52). Documented limitation.
pp_check(fit_pooled_hs, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_pooled_hs, resp = "abundance", type = "stat_grouped", group = "group", stat = "sd")
pp_check(fit_pooled_hs, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_pooled_hs, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "sd")

#############################################################
## LOO — FULL vs MAIN (hypothesis-specified) MODEL
## The models are nested and fitted on identical data, so LOO
## is meaningful here. Reported in the SI (full model section).
##
## NOTE: elpd is summed across ALL FOUR response equations. The
## two structural equations are identical between full and
## simplified, so any difference comes from abundance/richness -
## but the totals are dominated by the count equations either
## way, which is worth remembering when reading the magnitude.
#############################################################

fit_simp_hs <- readRDS(here("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_hs_rec_simp.rds"))

loo_full_hs <- loo(fit_pooled_hs, moment_match = TRUE)
loo_simp_hs <- loo(fit_simp_hs, moment_match = TRUE)

loo_full_hs; loo_simp_hs

loo_compare(loo_full_hs, loo_simp_hs)

# observations with high Pareto k after moment matching
prob_idx <- which(loo_full_hs$diagnostics$pareto_k > 0.7)
data_pooled[prob_idx, c("Plot_ID", "group", "abundance", "raw_rich")]

#############################################################
## SAVE
#############################################################

saveRDS(fit_pooled_hs,
        here("Output", "Models","Full models raw rich - REC", "Pooled", "fit_pooled_sem_hs_rec.rds"))
saveRDS(fixef(fit_pooled_hs),
        here("Output", "Model selection", "Pooled", "fixef_pooled_sem_hs_rec.rds"))
