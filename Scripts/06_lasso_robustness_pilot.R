#############################################################
## INFORMAL ROBUSTNESS CHECK — Bayesian LASSO priors on core paths
## Goal: does each hypothesis path (RegTime, MeanIndex1,
## DeltaIndex1, log_abund/abundance) survive a shrinkage-inducing
## prior, or does it get pulled to ~0?
##
## Uses brms::lasso() — a Laplace (double-exponential) prior with
## a single shared scale across coefficients (the actual Bayesian
## LASSO, not horseshoe -- horseshoe is a different, more
## aggressive local+global shrinkage prior; corrected here after
## an earlier mix-up in this script).
##
## CAUTION (flagged in chat, not yet resolved with Carsten):
## lasso()'s shared scale parameter is estimated from the data;
## with only 3-4 predictors per taxon there's limited information
## to pin that scale down precisely, so treat convergence
## diagnostics carefully. PILOT ON 2-3 TAXA FIRST.
#############################################################

# ---- PILOT TAXON 1: ants (Poisson/Poisson, simplest family) --------------

lasso_prior_ants <- c(
  prior(lasso(df = 1), class = "b", resp = "abundance"),
  prior(lasso(df = 1), class = "b", resp = "rawrich")
)

fit_lasso_ants <- brm(
  bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
  data = data_all$ants,
  prior = lasso_prior_ants,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99)  # lasso geometry can still be harder to sample than default priors; start high
)

max(rhat(fit_lasso_ants), na.rm = TRUE)
sum(nuts_params(fit_lasso_ants)$Value[nuts_params(fit_lasso_ants)$Parameter == "divergent__"])
summary(fit_lasso_ants)

# Compare: did any coefficient's CI change conclusion vs. the default-prior fit?
# (pull the same rows from summary(fit_sem_ants) for side-by-side comparison)


# ---- PILOT TAXON 2: sbtl (NB/Poisson, moderate overdispersion) -----------

lasso_prior_sbtl <- c(
  prior(lasso(df = 1), class = "b", resp = "abundance"),
  prior(lasso(df = 1), class = "b", resp = "rawrich")
)

fit_lasso_sbtl <- brm(
  bf_abund_sbtl + bf_rich_sbtl + set_rescor(FALSE),
  data = data_all$sbtl,
  prior = lasso_prior_sbtl,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99)
)

max(rhat(fit_lasso_sbtl), na.rm = TRUE)
sum(nuts_params(fit_lasso_sbtl)$Value[nuts_params(fit_lasso_sbtl)$Parameter == "divergent__"])
summary(fit_lasso_sbtl)


# ---- PILOT TAXON 3: g_birds (NB, lowest shape/highest overdispersion) ----
# Chosen deliberately as a stress test: if lasso is going to struggle
# anywhere, a taxon with wide CIs and high dispersion (shape=0.31) already
# is a likely candidate.

lasso_prior_gbirds <- c(
  prior(lasso(df = 1), class = "b", resp = "abundance"),
  prior(lasso(df = 1), class = "b", resp = "rawrich")
)

fit_lasso_gbirds <- brm(
  bf_abund_gbirds + bf_rich_gbirds + set_rescor(FALSE),
  data = data_all$g_birds,
  prior = lasso_prior_gbirds,
  cores = 4, chains = 4,
  control = list(adapt_delta = 0.99)
)

max(rhat(fit_lasso_gbirds), na.rm = TRUE)
sum(nuts_params(fit_lasso_gbirds)$Value[nuts_params(fit_lasso_gbirds)$Parameter == "divergent__"])
summary(fit_lasso_gbirds)


# ---- DECISION POINT --------------------------------------------------------
# If all three pilots show: R-hat ~1.00, zero (or very few) divergences,
# and coefficient signs/CIs broadly consistent with the default-prior fits
# -> lasso is workable, extend to remaining 10 taxa.
#
# If any pilot shows high divergences, huge treedepth, or wildly unstable
# shrinkage estimates -> lasso is likely unstable at this predictor
# count, and the alternative below (fixed skeptical prior) is the safer
# path forward. Don't scale up to all 13 taxa before checking this.


# =============================================================
# ALTERNATIVE — fixed tight skeptical prior (previously recommended)
# Uncomment and use this instead if the lasso pilots above misbehave.
# =============================================================

# skeptical_prior_ants <- c(
#   prior(normal(0, 0.5), class = "b", resp = "abundance"),
#   prior(normal(0, 0.5), class = "b", resp = "rawrich")
# )
#
# fit_skeptical_ants <- brm(
#   bf_abund_ants + bf_rich_ants + set_rescor(FALSE),
#   data = data_all$ants,
#   prior = skeptical_prior_ants,
#   cores = 4, chains = 4
# )
#
# summary(fit_skeptical_ants)
# Compare CIs to the default-prior fit: does the estimate still clear zero
# under a prior that actively pulls it toward zero? If yes, that's a much
# more direct and stable version of the same "does this survive skepticism"
# question, without lasso's shared-scale hyperparameter.
