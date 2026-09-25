#############################################################
## SIMPLIFIED POOLED SEM — data_rec, 12 taxa (ants excluded)
##
## Append to / run after 05_pooled_SEM_data_rec.R. Needs
## data_pooled, plot_level, and the full-model fits
## (fit_pooled_default, fit_pooled_hs) already in the session.
##
## SIMPLIFICATION (hypothesis-only paths):
##   abundance : DROP R_RegTime and DeltaIndex1, keep MeanIndex1
##               (H1: mean structure -> abundance)
##   richness  : DROP MeanIndex1, keep R_RegTime (H3 direct),
##               DeltaIndex1 (H2 direct) and the abundance
##               mediator (H1 indirect)
##
## Everything else is unchanged from the full pooled SEM:
## uncorrelated random slopes (||), shape ~ (1|group), no shape
## prior, no zero-inflation, shared log(abundance+1) mediator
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

set.seed(1212)

# ---- DATA -----------------------------------------------------------------
# Plot-level predictors are identical across taxa -> scale globally.
# Abundance spans orders of magnitude between taxa -> scale WITHIN taxon,
# so the pooled mediator coefficient is comparable across groups.

resp_data   <- readRDS("Data/Processed/resp_data.RDS")
exp_data    <- read.csv("Data/Processed/pca_indexes.csv")
pca_ind_rec <- read.csv("Data/Processed/pca_indexes_rec.csv")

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

# structural equations unchanged from the full model
bf_pooled_mean  <- bf(MeanIndex1  ~ logRegTime_s, family = gaussian())
bf_pooled_delta <- bf(DeltaIndex1 ~ RegTime_s,    family = gaussian())


#############################################################
## PART 1 — DEFAULT PRIORS
#############################################################

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

fit_simp_default <- brm(
  bf_pooled_mean + bf_pooled_delta + bf_simp_abund + bf_simp_rich +
    set_rescor(FALSE),
  data = data_pooled,
  prior = shape_sd_prior,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(brms::rhat(fit_simp_default), na.rm = TRUE)
sum(nuts_params(fit_simp_default)$Value[
  nuts_params(fit_simp_default)$Parameter == "divergent__"])
summary(fit_simp_default)


#############################################################
## PART 2 — HORSESHOE PRIORS
#############################################################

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
summary(fit_simp_hs)


#############################################################
## PART 3 — CONVERGENCE SUMMARY (all four pooled models)
#############################################################

all_pooled_fits <- list(
  simp_default  = fit_simp_default,
  simp_hs       = fit_simp_hs
)

tibble(
  model       = names(all_pooled_fits),
  rhat_max    = map_dbl(all_pooled_fits, ~ max(brms::rhat(.x), na.rm = TRUE)),
  divergences = map_dbl(all_pooled_fits, ~ sum(
    nuts_params(.x)$Value[nuts_params(.x)$Parameter == "divergent__"])),
  min_neff    = map_dbl(all_pooled_fits, ~ min(neff_ratio(.x), na.rm = TRUE))
)


#############################################################
## PART 4 — POSTERIOR PREDICTIVE CHECKS
#############################################################

compute_pct_rank <- function(fit, resp_name, y_actual) {
  yrep    <- posterior_predict(fit, resp = resp_name)
  rep_sds <- apply(yrep, 1, stats::sd)
  mean(rep_sds < stats::sd(y_actual))
}

map_dfr(names(all_pooled_fits), function(m) {
  fit <- all_pooled_fits[[m]]
  tibble(
    model    = m,
    equation = c("abundance", "richness", "MeanIndex1", "DeltaIndex1"),
    pct_rank = c(
      compute_pct_rank(fit, "abundance",   data_pooled$abundance),
      compute_pct_rank(fit, "rawrich",     data_pooled$raw_rich),
      compute_pct_rank(fit, "MeanIndex1",  data_pooled$MeanIndex1),
      compute_pct_rank(fit, "DeltaIndex1", data_pooled$DeltaIndex1))
  )
})
# Full-model reference: abundance 0.096-0.103 (borderline notable, driven
# largely by g_birds), richness 0.31-0.32, structural equations 0.47-0.50.
# Check whether dropping predictors makes abundance calibration worse.

# per group — g_birds is expected at the edge (no ZI in the pooled model)
pp_check(fit_simp_hs, resp = "abundance", type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_simp_hs, resp = "abundance", type = "stat_grouped", group = "group", stat = "sd")
pp_check(fit_simp_hs, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_simp_hs, resp = "rawrich",   type = "stat_grouped", group = "group", stat = "sd")


#############################################################
## PART 5 — FULL vs SIMPLIFIED (this is the new, informative
## comparison - the models are nested and fitted on identical
## data, so LOO is meaningful here in a way that
## default-vs-horseshoe never was)
##
## NOTE: elpd is summed across ALL FOUR response equations. The
## two structural equations are identical between full and
## simplified, so any difference comes from abundance/richness -
## but the totals are dominated by the count equations either
## way, which is worth remembering when reading the magnitude.
#############################################################

loo_full_default <- loo(fit_pooled_default, moment_match = TRUE)
loo_simp_default <- loo(fit_simp_default, moment_match = TRUE)
loo_full_hs      <- loo(fit_pooled_hs, moment_match = TRUE)
loo_simp_hs      <- loo(fit_simp_hs, moment_match = TRUE)

loo_full_default; loo_simp_default
loo_full_hs;      loo_simp_hs

loo_compare(loo_full_default, loo_simp_default)
loo_compare(loo_full_hs,      loo_simp_hs)

#############################################################
## PART 6 — DEFAULT vs HORSESHOE WITHIN THE SIMPLIFIED MODEL
#############################################################

def_s <- as.data.frame(fixef(fit_simp_default))
hs_s  <- as.data.frame(fixef(fit_simp_hs))

common_s <- intersect(rownames(def_s), rownames(hs_s))
def_s <- def_s[common_s, ]
hs_s  <- hs_s[common_s, ]

simp_shrinkage <- tibble(
  coefficient        = common_s,
  default_estimate   = def_s$Estimate,
  default_lower      = def_s$Q2.5,
  default_upper      = def_s$Q97.5,
  default_excl_zero  = (def_s$Q2.5 > 0 & def_s$Q97.5 > 0) | (def_s$Q2.5 < 0 & def_s$Q97.5 < 0),
  hs_estimate        = hs_s$Estimate,
  hs_lower           = hs_s$Q2.5,
  hs_upper           = hs_s$Q97.5,
  hs_excl_zero       = (hs_s$Q2.5 > 0 & hs_s$Q97.5 > 0) | (hs_s$Q2.5 < 0 & hs_s$Q97.5 < 0)
) %>%
  mutate(conclusion_changed = default_excl_zero != hs_excl_zero)

print(simp_shrinkage, n = Inf)
simp_shrinkage %>% filter(conclusion_changed)

simp_shrinkage %>%
  filter(!grepl("Intercept", coefficient)) %>%
  summarise(n_paths = n(), n_flipped = sum(conclusion_changed))
# Full pooled model gave 0 of 9 flipped. Expect the same here.


#############################################################
## PART 7 — STANDARDIZED EFFECTS
## Uses the *_pooled helper functions defined for the full model
## (get_family_type_pooled, dist_var_*_pooled,
##  standardize_path_pooled, extract_all_paths_pooled).
##
## MeanIndex1/DeltaIndex1 deliberately excluded - report those
## two paths from the PLOT-LEVEL fits instead.
#############################################################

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

get_family_type_pooled <- function(fit, resp_name) {
  fit$formula$forms[[resp_name]]$family$family
}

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

simp_std_effects <- bind_rows(
  extract_all_paths_pooled(fit_simp_default, "abundance") %>%
    mutate(model = "simp_default", equation = "abundance"),
  extract_all_paths_pooled(fit_simp_default, "rawrich")   %>%
    mutate(model = "simp_default", equation = "richness"),
  extract_all_paths_pooled(fit_simp_hs, "abundance")      %>%
    mutate(model = "simp_hs", equation = "abundance"),
  extract_all_paths_pooled(fit_simp_hs, "rawrich")        %>%
    mutate(model = "simp_hs", equation = "richness")
)

print(simp_std_effects, n = Inf)

# side by side with the full model
# bind_rows(pooled_std_effects, simp_std_effects) %>%
#   arrange(param, model) %>%
#   print(n = Inf)


#############################################################
## PART 8 — BAYES R2
#############################################################

extract_bayes_r2_pooled <- function(fit, model_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rawrich")
  r2_mean  <- bayes_R2(fit, resp = "MeanIndex1")
  r2_delta <- bayes_R2(fit, resp = "DeltaIndex1")
  
  tibble(
    model    = model_name,
    equation = c("abundance", "richness", "MeanIndex1", "DeltaIndex1"),
    R2       = c(r2_abund[1,"Estimate"], r2_rich[1,"Estimate"],
                 r2_mean[1,"Estimate"],  r2_delta[1,"Estimate"]),
    R2_lower = c(r2_abund[1,"Q2.5"],     r2_rich[1,"Q2.5"],
                 r2_mean[1,"Q2.5"],      r2_delta[1,"Q2.5"]),
    R2_upper = c(r2_abund[1,"Q97.5"],    r2_rich[1,"Q97.5"],
                 r2_mean[1,"Q97.5"],     r2_delta[1,"Q97.5"])
  )
}

all_pooled_r2 <- bind_rows(
  # extract_bayes_r2_pooled(fit_pooled_default, "full_default"),
  # extract_bayes_r2_pooled(fit_pooled_hs,      "full_hs"),
  extract_bayes_r2_pooled(fit_simp_default,   "simp_default"),
  extract_bayes_r2_pooled(fit_simp_hs,        "simp_hs")
)
all_pooled_r2

#############################################################
## PART 9 — SAVE
#############################################################

# saveRDS(fit_simp_default,
#         here("Output", "Models", "Simp models raw rich - REC", "Pooled", "fit_pooled_sem_default_rec_simp.rds"))
# saveRDS(fit_simp_hs,
#         here("Output", "Models","Simp models raw rich - REC", "Pooled", "fit_pooled_sem_hs_rec_simp.rds"))
# 
# saveRDS(fixef(fit_simp_default),
#         here("Output", "Model selection", "Pooled", "fixef_pooled_sem_default_rec_simp.rds"))
# saveRDS(fixef(fit_simp_hs),
#         here("Output", "Model selection", "Pooled", "fixef_pooled_sem_hs_rec_simp.rds"))

# write.csv(simp_std_effects, "Output/pooled_std_ef_simp_hs_and_dfaut.csv")
# write.csv(all_pooled_r2, "Output/pooled_r2_simp_hs_and_dfaut.csv")
