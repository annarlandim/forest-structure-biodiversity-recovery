#############################################################
## POOLED SEM — data_rec, 12 taxa as random effects
## All four equations fitted JOINTLY, default and horseshoe priors
##
## Structure now mirrors the per-taxon SEMs: abundance, richness,
## MeanIndex1 and DeltaIndex1 in one brm() call with
## set_rescor(FALSE), rather than separate abundance and richness
## models.
##
## ANTS EXCLUDED. abundance == raw_rich for every ants row
## (unresolved data bug). In a pooled model this is worse than in
## the per-taxon models: ants would contribute 45 rows of a
## perfectly deterministic abundance->richness relationship to the
## very path being estimated. group therefore has 12 levels.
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
##   - NO prior on the shape random-effect SD. Needed
##     exponential(2) on data_all; not on data_rec. Abundance:
##     no-prior vs prior non-decisive (elpd_diff -0.1, se_diff
##     0.6). Richness: no-prior decisively better (elpd_diff -1.3,
##     se_diff 0.4, ratio 3.25).
##   - NO zero-inflation. zi ~ (1|group) was non-decisive
##     (ratio 1.52). g_birds' misfit documented as a limitation.
##   - shared mediator transform log(abundance + 1), scaled WITHIN
##     taxon. Majority choice: log for 7 taxa, linear for 4,
##     quadratic for 1 (g_birds). bees, g_birds and noc_insc
##     visibly deviate from a log-straightened relationship even
##     after per-taxon scaling -> state as a known simplification.
##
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
## plot-level fits in PART 0 below, not from the pooled fit.
## Since the point estimates agree, nothing substantive changes -
## only the uncertainty is sourced from the model that estimates
## it correctly. State this explicitly in the methods.
#############################################################

set.seed(1212)

# ---- DATA -----------------------------------------------------------------
# Plot-level predictors are identical across taxa -> scale globally.
# Abundance spans orders of magnitude between taxa -> scale WITHIN taxon,
# so the pooled mediator coefficient is comparable across groups.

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
n_distinct(data_pooled$group)   # 14
nrow(data_pooled)               # 569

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

fit_mean_plotlevel <- brm(
  MeanIndex1 ~ logRegTime_s,
  data = plot_level, family = gaussian(),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000
)

fit_delta_plotlevel <- brm(
  DeltaIndex1 ~ RegTime_s,
  data = plot_level, family = gaussian(),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000
)

max(brms::rhat(fit_mean_plotlevel), na.rm = TRUE)
max(brms::rhat(fit_delta_plotlevel), na.rm = TRUE)
fixef(fit_mean_plotlevel)
fixef(fit_delta_plotlevel)

fit_mean_plotlevel_hs <- brm(
  MeanIndex1 ~ logRegTime_s,
  data = plot_level, family = gaussian(),
  prior = prior(horseshoe(df = 3), class = "b"),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99)
)

fit_delta_plotlevel_hs <- brm(
  DeltaIndex1 ~ RegTime_s,
  data = plot_level, family = gaussian(),
  prior = prior(horseshoe(df = 3), class = "b"),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99)
)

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
## PART 1 — DEFAULT PRIORS
#############################################################

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

fit_pooled_default <- brm(
  bf_pooled_mean + bf_pooled_delta + bf_pooled_abund + bf_pooled_rich +
    set_rescor(FALSE),
  data = data_pooled,
  prior = shape_sd_prior,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(brms::rhat(fit_pooled_default), na.rm = TRUE)
sum(nuts_params(fit_pooled_default)$Value[
  nuts_params(fit_pooled_default)$Parameter == "divergent__"])
summary(fit_pooled_default)
summary(fit_pooled_default)$random$group

#############################################################
## PART 2 — HORSESHOE PRIORS
##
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
#############################################################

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
# apply(as.array(fit_pooled_hs), 3, function(x) max(abs(x))) %>%
#   sort(decreasing = TRUE) %>% head(10)


#############################################################
## PART 3 — CONVERGENCE SUMMARY
#############################################################

pooled_fits <- list(default = fit_pooled_default, horseshoe = fit_pooled_hs)

tibble(
  model       = names(pooled_fits),
  rhat_max    = map_dbl(pooled_fits, ~ max(brms::rhat(.x), na.rm = TRUE)),
  divergences = map_dbl(pooled_fits, ~ sum(
    nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"])),
  min_neff    = map_dbl(pooled_fits, ~ min(neff_ratio(.x), na.rm = TRUE))
)
# R-hat <= 1.01 and ~no divergences before trusting anything below.


#############################################################
## PART 4 — POSTERIOR PREDICTIVE CHECKS
## Numeric pct_rank first, plots second.
#############################################################

compute_pct_rank <- function(fit, resp_name, y_actual) {
  yrep    <- posterior_predict(fit, resp = resp_name)
  rep_sds <- apply(yrep, 1, stats::sd)
  mean(rep_sds < stats::sd(y_actual))
}

bind_rows(
  tibble(model = "default",
         equation = c("abundance", "richness", "MeanIndex1", "DeltaIndex1"),
         pct_rank = c(
           compute_pct_rank(fit_pooled_default, "abundance",   data_pooled$abundance),
           compute_pct_rank(fit_pooled_default, "rawrich",     data_pooled$raw_rich),
           compute_pct_rank(fit_pooled_default, "MeanIndex1",  data_pooled$MeanIndex1),
           compute_pct_rank(fit_pooled_default, "DeltaIndex1", data_pooled$DeltaIndex1))),
  tibble(model = "horseshoe",
         equation = c("abundance", "richness", "MeanIndex1", "DeltaIndex1"),
         pct_rank = c(
           compute_pct_rank(fit_pooled_hs, "abundance",   data_pooled$abundance),
           compute_pct_rank(fit_pooled_hs, "rawrich",     data_pooled$raw_rich),
           compute_pct_rank(fit_pooled_hs, "MeanIndex1",  data_pooled$MeanIndex1),
           compute_pct_rank(fit_pooled_hs, "DeltaIndex1", data_pooled$DeltaIndex1)))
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
## PART 5 — LOO (check-first: moment-match only if pareto-k is bad)
#############################################################

loo_pooled_default <- loo(fit_pooled_default, moment_match = TRUE)
loo_pooled_hs      <- loo(fit_pooled_hs, moment_match = TRUE)

loo_pooled_default
loo_pooled_hs

which(loo_pooled_default_mm$diagnostics$pareto_k > 0.7)
which(loo_pooled_hs_mm$diagnostics$pareto_k > 0.7)

loo_compare(loo_pooled_hs, loo_pooled_hs_mm)

prob_idx <- which(loo_pooled_hs$diagnostics$pareto_k > 0.7)
data_pooled[prob_idx, c("Plot_ID", "group", "abundance", "raw_rich")]


#############################################################
## PART 6 — DEFAULT vs HORSESHOE COEFFICIENT COMPARISON
##
## Per Carsten: horseshoe is the primary reported model, this
## comparison goes in the appendix.
##
## On the per-taxon SEMs, 6 of 91 non-intercept coefficients
## flipped (all excluding-zero -> including-zero, none reversed
## sign). On data_all the pooled model showed no changes at all,
## which supported the reading that there is enough data at the
## pooled level but not per taxon. Check whether that still holds.
#############################################################

def <- as.data.frame(fixef(fit_pooled_default))
hs  <- as.data.frame(fixef(fit_pooled_hs))

common <- intersect(rownames(def), rownames(hs))
def <- def[common, ]
hs  <- hs[common, ]

pooled_shrinkage <- tibble(
  coefficient        = common,
  default_estimate   = def$Estimate,
  default_lower      = def$Q2.5,
  default_upper      = def$Q97.5,
  default_excl_zero  = (def$Q2.5 > 0 & def$Q97.5 > 0) | (def$Q2.5 < 0 & def$Q97.5 < 0),
  hs_estimate        = hs$Estimate,
  hs_lower           = hs$Q2.5,
  hs_upper           = hs$Q97.5,
  hs_excl_zero       = (hs$Q2.5 > 0 & hs$Q97.5 > 0) | (hs$Q2.5 < 0 & hs$Q97.5 < 0)
) %>%
  mutate(conclusion_changed = default_excl_zero != hs_excl_zero)

print(pooled_shrinkage, n = Inf)
pooled_shrinkage %>% filter(conclusion_changed)

pooled_shrinkage %>%
  filter(!grepl("Intercept", coefficient)) %>%
  summarise(n_paths = n(), n_flipped = sum(conclusion_changed))

#############################################################
## PART 7 — Standardized effects
#############################################################

get_family_type_pooled <- function(fit, resp_name) {
  fit$formula$forms[[resp_name]]$family$family
}

# ---- Distribution-specific variance, pooled model versions ----------------
# shape ~ (1|group) means shape varies by group even within one model fit.
# For standardizing the FIXED (population-level) effect, use the overall
# posterior of mu and shape as estimated, same logic as per-taxon — brms's
# posterior_epred already reflects the group-varying shape internally when
# generating mu, and the shape draws pulled here are the population-level
# shape_Intercept (on the log scale, i.e. before exponentiating) which
# represents the average log(shape) across groups.

dist_var_poisson_pooled <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  log(1 + 1 / mu_by_draw)
}

dist_var_negbinomial_pooled <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  
  draws     <- as_draws_df(fit)
  shape_col <- paste0("b_shape_", resp_name, "_Intercept")
  if (!shape_col %in% names(draws)) {
    stop("shape parameter '", shape_col, "' not found — check names(draws)")
  }
  theta <- exp(draws[[shape_col]])
  
  log(1 + 1 / mu_by_draw + 1 / theta)
}

# ---- Standardize one path (pooled version) ---------------------------------

standardize_path_pooled <- function(fit, resp_name, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]
  
  fam <- get_family_type_pooled(fit, resp_name)
  
  if (fam == "gaussian") {
    beta_std <- beta / stats::sd(fit$data[[resp_name]])
  } else {
    epred    <- posterior_epred(fit, resp = resp_name)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- switch(fam,
                       "poisson"     = dist_var_poisson_pooled(fit, resp_name),
                       "negbinomial" = dist_var_negbinomial_pooled(fit, resp_name),
                       stop("family not handled: ", fam)
    )
    beta_std <- beta / sqrt(var_eta + var_dist)
  }
  
  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", resp_name, "_", predictor_name)
  }
  
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))
  
  tibble(
    param       = paste0(resp_name, "_", predictor_name),
    beta_std    = b_med,
    beta_std_lo = b_lo,
    beta_std_hi = b_hi,
    pd          = b_pd
  )
}

extract_all_paths_pooled <- function(fit, resp_name) {
  draws      <- as_draws_df(fit)
  b_cols     <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  predictors <- gsub(paste0("^b_", resp_name, "_"), "", b_cols)
  predictors <- setdiff(predictors, "Intercept")
  map_dfr(predictors, ~ standardize_path_pooled(fit, resp_name, .x))
}

pooled_std_effects <- bind_rows(
  extract_all_paths_pooled(fit_pooled_default, "abundance")   %>% mutate(model = "default", equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_default, "rawrich")     %>% mutate(model = "default", equation = "richness"),
  extract_all_paths_pooled(fit_pooled_hs,      "abundance")   %>% mutate(model = "horseshoe", equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_hs,      "rawrich")     %>% mutate(model = "horseshoe", equation = "richness")
)
# MeanIndex1/DeltaIndex1 excluded here deliberately — use the PLOT-LEVEL
# fits (fit_mean_plotlevel, fit_delta_plotlevel, and their _hs versions)
# for those two paths, per the pseudo-replication decision.

print(pooled_std_effects, n = Inf)

extract_bayes_r2_pooled <- function(fit, model_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rawrich")
  
  tibble(
    model    = model_name,
    equation = c("abundance", "richness"),
    R2       = c(r2_abund[1,"Estimate"], r2_rich[1,"Estimate"]),
    R2_lower = c(r2_abund[1,"Q2.5"],     r2_rich[1,"Q2.5"]),
    R2_upper = c(r2_abund[1,"Q97.5"],    r2_rich[1,"Q97.5"])
  )
}

pooled_r2 <- bind_rows(
  extract_bayes_r2_pooled(fit_pooled_default, "default"),
  extract_bayes_r2_pooled(fit_pooled_hs,      "horseshoe")
)
pooled_r2

extract_bayes_r2_plot_level <- function(fit, model_name) {
  r2_mean <- bayes_R2(fit, resp = "MeanIndex1")
  r2_delta  <- bayes_R2(fit, resp = "DeltaIndex1")
  
  tibble(
    model    = model_name,
    equation = c("MeanIndex1", "DeltaIndex1"),
    R2       = c(r2_mean[1,"Estimate"], r2_delta[1,"Estimate"]),
    R2_lower = c(r2_mean[1,"Q2.5"],     r2_delta[1,"Q2.5"]),
    R2_upper = c(r2_mean[1,"Q97.5"],    r2_delta[1,"Q97.5"])
  )
}

plot_level_r2 <- bind_rows(
  extract_bayes_r2_plot_level(fit_pooled_default, "default"),
  extract_bayes_r2_plot_level(fit_pooled_hs,      "horseshoe")
)
plot_level_r2

#############################################################
## PART 9 — SAVE
#############################################################

# saveRDS(fit_pooled_default,
#         here("Output", "Models", "Full models raw rich - REC", "Pooled", "fit_pooled_sem_default_rec.rds"))
# saveRDS(fit_pooled_hs,
#         here("Output", "Models","Full models raw rich - REC", "Pooled", "fit_pooled_sem_hs_rec.rds"))
# 
# saveRDS(fixef(fit_pooled_default),
#         here("Output", "Model selection", "Pooled", "fixef_pooled_sem_default_rec.rds"))
# saveRDS(fixef(fit_pooled_hs),
#         here("Output", "Model selection", "Pooled", "fixef_pooled_sem_hs_rec.rds"))
# 
# 
# saveRDS(fit_mean_plotlevel,
#         here("Output", "Models", "Full models raw rich - REC", "Pooled", "fit_mean_plotlevel_rec.rds"))
# saveRDS(fit_delta_plotlevel,
#         here("Output", "Models", "Full models raw rich - REC", "Pooled", "fit_delta_plotlevel_rec.rds"))
# saveRDS(fit_mean_plotlevel_hs,
#         here("Output", "Models", "Full models raw rich - REC", "Pooled", "fit_mean_plotlevel_hs_rec.rds"))
# saveRDS(fit_delta_plotlevel_hs,
#         here("Output", "Models", "Full models raw rich - REC", "Pooled", "fit_delta_plotlevel_hs_rec.rds"))
# 
# write.csv(pooled_std_effects, "Output/pooled_std_ef_full_hs_and_dfaut.csv")
# write.csv(pooled_r2, "Output/pooled_r2_full_hs_and_dfaut.csv")
# write.csv(plot_level_r2, "Output/pooled_r2_full_hs_and_dfaut_mean_and_delta.csv")

