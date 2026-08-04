library(bayesplot)

library(bayesplot)

hs_prior_check <- prior(horseshoe(df = 3), class = "b")

fit_prior_only <- brm(
  bf(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
     family = negbinomial()),
  data = data_all$bats,
  prior = hs_prior_check,
  sample_prior = "only",
  cores = 4, chains = 4
)

draws <- as_draws_df(fit_prior_only)
b_cols <- draws[, grepl("^b_", names(draws))]

# Raw coefficient scale
mcmc_areas(draws, pars = names(b_cols))

# More useful for you: since predictors are scaled and the link is log,
# a coefficient of 1 means a 1-SD change in that predictor multiplies
# abundance by e^1 ≈ 2.7x. Look at the implied multiplicative effect:
summary(exp(b_cols))
apply(b_cols, 2, function(x) quantile(exp(x), probs = c(0.05, 0.5, 0.95)))

# ── Check 2: richness equation (4 predictors, incl. log_abund) ─────────────
# Using dbtl as representative -- any taxon with the standard
# NB-abundance/Poisson-richness spec and log(abundance+1) as a
# richness predictor would do; dbtl fits that.

hs_prior_rich_check <- prior(horseshoe(df = 3), class = "b")

fit_prior_only_rich <- brm(
  bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
       scale(log_abund),
     family = poisson()),
  data = data_all$dbtl,
  prior = hs_prior_rich_check,
  sample_prior = "only",
  cores = 4, chains = 4
)

draws_rich <- as_draws_df(fit_prior_only_rich)
b_cols_rich <- draws_rich[, grepl("^b_", names(draws_rich))]

mcmc_areas(draws_rich, pars = names(b_cols_rich))
apply(b_cols_rich, 2, function(x) quantile(exp(x), probs = c(0.05, 0.5, 0.95)))


# ── Check 3: f_birds abundance equation (5 terms, incl. quadratic) ─────────
# Same formula as bf_abund_fbirds in the script -- this is the one
# spec in the whole pipeline with an extra quadratic term, so it's
# worth checking on its own rather than assuming it behaves like the
# 3-predictor case.

hs_prior_fbirds_check <- prior(horseshoe(df = 3), class = "b")

fit_prior_only_fbirds <- brm(
  bf(abundance ~ scale(R_RegTime) + I(scale(R_RegTime)^2) +
       scale(MeanIndex1) + scale(DeltaIndex1),
     family = negbinomial()),
  data = data_all$f_birds,
  prior = hs_prior_fbirds_check,
  sample_prior = "only",
  cores = 4, chains = 4
)

draws_fbirds <- as_draws_df(fit_prior_only_fbirds)
b_cols_fbirds <- draws_fbirds[, grepl("^b_", names(draws_fbirds))]

mcmc_areas(draws_fbirds, pars = names(b_cols_fbirds))
apply(b_cols_fbirds, 2, function(x) quantile(exp(x), probs = c(0.05, 0.5, 0.95)))
