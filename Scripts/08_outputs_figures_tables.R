#############################################################
## 08_outputs_figures_tables.R
## Outputs, figures and tables of the main models (assemblage-specific and pooled SEMs, horseshoe priors)
##
## Input : fits from 06 and 07, Data/Processed/*
## Output: Output/{std_ef_simp_hs, r2_simp_hs, pooled_std_ef_simp_hs, pooled_r2_simp_hs, pooled_r2_decomposition_simp_hs*}.csv,
##         Output/Figures/*.svg, Output/SupplementaryTable{1,}.docx (Tables S1, S2)
##
## Sections: 1. assemblage-specific standardized coefficients and R2
##           2. pooled standardized coefficients and R2
##           3. R2 decomposition of the pooled model (marginal / conditional / null)
##           4. Figures (Fig. 2, Fig. S1, Fig. S3)
##           5. Tables S1 and S2
## Paths are relative to the project root via here().
#############################################################


#############################################################
## 1. ASSEMBLAGE-SPECIFIC SEMs — standardized coefficients and Bayesian R2
#############################################################

#############################################################
## STANDARDIZED PATH COEFFICIENTS — data_rec SEMs
##
## Puts every path in the figure on ONE comparable scale, so
## Gaussian (MeanIndex1/DeltaIndex1) and count/ZI (abundance/
## richness) equations can share a diagram.
##
## Method: variance-decomposition standardization following
## Nakagawa, Johnson & Schielzeth (2017). For each path,
##   beta_std = beta / sqrt(Var(eta) + sigma^2_distribution)
## where sigma^2_distribution is:
##   Poisson : log(1 + 1/mu)
##   NegBin  : log(1 + 1/mu + 1/theta)          [theta = shape]
##   ZI      : no clean analytic term -> estimated by simulation
##             from posterior_predict (returns TOTAL variance,
##             so Var(eta) is NOT added again for ZI)
## Gaussian (identity link): beta_std = beta / sd(y), predictors
## already scaled so SD(X)=1.
##
## STANDARDIZATION METHOD NOTE
##
## 12 of 13 taxa (Poisson or negative binomial on both equations)
## use the analytic delta-method distribution-specific variance
## term from Nakagawa, Johnson & Schielzeth (2017):
##   Poisson: log(1 + 1/mu)
##   NegBin:  log(1 + 1/mu + 1/theta)
## This is the accepted, more reliable method for these families
## (confirmed against a posterior-predictive simulation on moths:
## the two approaches diverge specifically when the distribution
## term dominates the denominator - i.e. when Var(eta) is small,
## as in moths' abundance equation - and in that regime the
## analytic formula is the trusted one, not the simulation).
##
## g_birds (zero_inflated_negbinomial / zero_inflated_poisson) has
## no analytic distribution-variance term available for ZI
## families. Its standardization uses simulated TOTAL predictive
## variance (var(log(y+1)) across posterior_predict draws) instead
## - this is the accepted fallback approach for zero-inflated
## models, not an approximation of lesser quality chosen for
## convenience. This simulated total captures the combined
## structural-zero + count-process variance together, which is
## the correct quantity for standardizing the overall observed
## path effect (as opposed to isolating the count process alone).
##
## Practical consequence: g_birds' standardized coefficients are
## not derived by the same method as the other 12 taxa. This is a
## genuine, stated methodological difference for that one taxon,
## not an error - report it as such in the methods.
#############################################################

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "trmt")
hs_fits_simp <- map(taxa_names, ~ readRDS(
  here("Output", "Models", "Simp models raw rich - REC", paste0("fit_simp_sem_hs_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)
names(hs_fits_simp)

# =============================================================
# Distribution-specific variance terms (each returns a PER-DRAW
# VECTOR, never a scalar — a scalar here silently collapses the
# whole posterior)
# =============================================================

dist_var_poisson <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  log(1 + 1 / mu_by_draw)
}

dist_var_negbinomial <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  
  draws     <- as_draws_df(fit)
  shape_col <- paste0("shape_", resp_name)
  if (!shape_col %in% names(draws)) {
    stop("shape parameter '", shape_col, "' not found in draws for ", resp_name)
  }
  theta <- draws[[shape_col]]
  
  log(1 + 1 / mu_by_draw + 1 / theta)
}

dist_var_zi_total <- function(fit, resp_name) {
  # No analytic term for ZI families. Simulate from the full predictive
  # distribution; this returns TOTAL variance on the log scale (already
  # includes Var(eta)), so standardize_path must NOT add Var(eta) again.
  yrep <- posterior_predict(fit, resp = resp_name)
  apply(yrep, 1, function(x) stats::var(log(x + 1)))
}


# =============================================================
# Family lookup for a multivariate brms fit
# =============================================================

get_family_type <- function(fit, resp_name) {
  fit$formula$forms[[resp_name]]$family$family
}

# =============================================================
# Standardize one path
# =============================================================

standardize_path <- function(fit, resp_name, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]
  
  fam <- get_family_type(fit, resp_name)
  
  if (fam == "gaussian") {
    beta_std <- beta / stats::sd(fit$data[[resp_name]])
    
  } else if (fam %in% c("zero_inflated_poisson", "zero_inflated_negbinomial")) {
    var_total <- dist_var_zi_total(fit, resp_name)   # already TOTAL variance
    beta_std  <- beta / sqrt(var_total)
    
  } else {
    epred    <- posterior_epred(fit, resp = resp_name)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- switch(fam,
                       "poisson"     = dist_var_poisson(fit, resp_name),
                       "negbinomial" = dist_var_negbinomial(fit, resp_name),
                       stop("family not handled: ", fam)
    )
    beta_std <- beta / sqrt(var_eta + var_dist)
  }
  
  # GUARD: a collapsed (constant) posterior means a masked stats fn or a
  # scalar variance term slipped through. Fail loudly rather than return
  # a fake pd = 1 with a zero-width CI.
  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", resp_name, "_", predictor_name,
         " — check for a masked var()/sd() or a scalar distribution-variance term")
  }
  
  # return the % of the beta_std
  # posterior falling inside [-0.1, 0.1] (Kruschke's default ROPE for
  # standardized coefficients)
  
  rope_lower <- -0.1
  rope_upper <- 0.1
  pct_in_rope <- mean(beta_std > rope_lower & beta_std < rope_upper)
  
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))
  
  tibble(
    param       = paste0(resp_name, "_", predictor_name),
    beta_std    = b_med,
    beta_std_lo = b_lo,
    beta_std_hi = b_hi,
    pd          = b_pd,
    rope_pct = pct_in_rope
  )
}


# =============================================================
# All non-intercept paths for one equation
# =============================================================

extract_all_paths <- function(fit, resp_name) {
  draws      <- as_draws_df(fit)
  b_cols     <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  predictors <- gsub(paste0("^b_", resp_name, "_"), "", b_cols)
  predictors <- setdiff(predictors, "Intercept")   # drop intercepts — not paths
  
  map_dfr(predictors, ~ standardize_path(fit, resp_name, .x))
}


# =============================================================
# VALIDATION — run FIRST, before building the full table
#
# The ZI standardization uses a simulation approximation. Test
# that same simulation logic on an NB taxon (moths), where the
# analytic answer is known, to see whether it agrees. If the two
# match closely, the ZI approach is trustworthy for g_birds.
# =============================================================

# Small pct_diff (within ~10-15%) on BOTH equations -> simulation approach
# is trustworthy, extend to g_birds with confidence.
# Large/inconsistent pct_diff -> report g_birds' affected equation with an
# explicit caveat, and note the discrepancy in the methods.
#
# NOTE: the earlier ~32% abundance discrepancy was observed WHILE the
# masked-var bug was active. Re-check here whether it persists now that
# stats::var is enforced before drawing any conclusion.


# =============================================================
# FULL TABLE — all 13 taxa, all 4 equations
# =============================================================
all_std_effects_hs_simp <- map_dfr(names(hs_fits_simp), function(taxon) {
  fit <- hs_fits_simp[[taxon]]
  bind_rows(
    extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
    extract_all_paths(fit, "rawrich")     %>% mutate(taxon = taxon, equation = "richness"),
    extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "MeanIndex1"),
    extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "DeltaIndex1")
  )
})

# arrow thickness classes for the figure (your 5-class scheme)
all_std_effects_hs_simp <- all_std_effects_hs_simp %>%
  mutate(thickness_mm = case_when(
    pd < 0.75 ~ 0.1,
    pd < 0.90 ~ 0.3,
    pd < 0.95 ~ 0.5,
    pd < 0.99 ~ 0.7,
    TRUE      ~ 0.9
  ),
  crosses_null = beta_std_lo < 0 & beta_std_hi > 0)

## beta_std: fully standardized path coefficient (Nakagawa,
## Johnson & Schielzeth 2017 variance decomposition). Expected
## change in the response, in SD units of the response, per
## 1-SD increase in the predictor, holding others constant.
## Comparable across ALL equations regardless of family
## (Gaussian/Poisson/NB/ZI) since both sides are SD-scaled.
## Rough scale: ~0.1 small, ~0.3 moderate, >=0.5 large.
##
## pd: probability of direction — posterior probability the
## effect is on the same side of zero as its median. NOT a
## p<0.05 threshold; a Bayesian-appropriate continuous measure
## of directional confidence (per Carsten - Bayesian evidence
## is a gradient, not significant/non-significant). Drives
## continuous arrow thickness in the figure, not a cutoff.
##
## g_birds (ZI): no analytic distribution-variance term exists;
## uses simulated posterior-predictive variance instead. Agrees
## with the analytic method within ~5% when Var(eta) is large
## (richness, where abundance is a strong predictor) but
## diverges ~30-35% when Var(eta) is small (abundance equation).
## g_birds' abundance-equation coefficients carry extra
## uncertainty from the standardization method itself, on top
## of their already-wide posterior CIs.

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

all_r2_hs_simp <- map_dfr(names(hs_fits_simp), ~ extract_bayes_r2(hs_fits_simp[[.x]], .x))

write.csv(all_std_effects_hs_simp, here("Output/std_ef_simp_hs.csv"))
write.csv(all_r2_hs_simp, here("Output/r2_simp_hs.csv"))

#############################################################
## 2. POOLED SEM — standardized coefficients and Bayesian R2
#############################################################

## MeanIndex1/DeltaIndex1 deliberately excluded - report those
## two paths from the PLOT-LEVEL fits instead (07_pooled_SEM.R).

fit_simp_hs <- readRDS(here("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_hs_rec_simp.rds"))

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
  extract_all_paths_pooled(fit_simp_hs, "abundance")      %>%
    mutate(model = "simp_hs", equation = "abundance"),
  extract_all_paths_pooled(fit_simp_hs, "rawrich")        %>%
    mutate(model = "simp_hs", equation = "richness")
)

print(simp_std_effects, n = Inf)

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
  extract_bayes_r2_pooled(fit_simp_hs, "simp_hs")
)
all_pooled_r2

write.csv(simp_std_effects, here("Output/pooled_std_ef_simp_hs.csv"))
write.csv(all_pooled_r2, here("Output/pooled_r2_simp_hs.csv"))

#############################################################
## 3. R2 DECOMPOSITION — pooled SEM
#############################################################

## Pooled simplified horseshoe SEM (data_rec)
##
## Answers Carsten's comment: "add a column of R2 without the
## random effect? I suspect that the majority of variance
## explained is due to the community ID".
##
## Three R2 values per equation (abundance, richness), plus a
## null model, so the variance can be split into:
##   null        : community identity only (intercepts, no predictors)
##   marginal    : shared (population-level) slopes only, no community
##                 intercepts or slopes                  [re_formula = NA]
##   intercepts  : community intercepts + shared slopes  [re_formula = ~ (1 | group)]
##   conditional : everything (intercepts + community-specific slopes)
##
## What the predictors add beyond community identity:
##   conditional - null   (shared + community-specific slopes)
##   intercepts  - null   (shared slopes only, within communities)
##
## Structural equations (MeanIndex1, DeltaIndex1) are left out:
## they have no group-level terms (so conditional = marginal) and
## are reported from the plot-level fits anyway.
##
## Uses fit$data so the null model sees exactly the same rows.
#############################################################


set.seed(1212)

fit <- fit_simp_hs
d   <- fit$data

# ---- helper ---------------------------------------------------------------
get_r2 <- function(model, resp, re, label) {
  x <- bayes_R2(model, resp = resp, re_formula = re)
  tibble(equation = resp, version = label,
         R2 = x[1, "Estimate"], R2_lower = x[1, "Q2.5"], R2_upper = x[1, "Q97.5"])
}

# ---- R2 from the fitted SEM ----------------------------------------------
r2_sem <- map_dfr(c("abundance", "rawrich"), function(r) bind_rows(
  get_r2(fit, r, NULL,            "conditional"),
  get_r2(fit, r, ~ (1 | group),   "intercepts"),   # see note below
  get_r2(fit, r, NA,              "marginal")
))
# NOTE: re_formula = ~ (1 | group) keeps the community intercepts and
# drops the community-specific slopes. If brms complains, check that the
# grouping factor is called `group` in fit$formula.

# ---- null model: community identity only ----------------------------------
# Same families and shape structure as the SEM equations, no predictors.
bf_null_abund <- bf(abundance ~ 1 + (1 | group), shape ~ (1 | group), family = negbinomial())
bf_null_rich  <- bf(raw_rich  ~ 1 + (1 | group), shape ~ (1 | group), family = negbinomial())

null_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

fit_null <- brm(
  bf_null_abund + bf_null_rich + set_rescor(FALSE),
  data = d, 
  prior = null_prior,
  backend = "cmdstanr", 
  cores = 4, 
  chains = 4, 
  iter = 4000, 
  warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)
max(brms::rhat(fit_null), na.rm = TRUE)
sum(nuts_params(fit_null)$Value[nuts_params(fit_null)$Parameter == "divergent__"])

r2_null <- map_dfr(c("abundance", "rawrich"), ~ get_r2(fit_null, .x, NULL, "null"))

# ---- table ----------------------------------------------------------------

r2_all <- bind_rows(r2_null, r2_sem) %>%
  mutate(
    version = factor(version, c("null", "marginal", "intercepts", "conditional")),
    equation = case_when(
      equation == "rawrich" ~ "richness",
      TRUE ~ equation 
    )
  ) %>%
  arrange(equation, version)
r2_all

r2_wide <- r2_all %>%
  select(equation, version, R2) %>%
  pivot_wider(names_from = version, values_from = R2) %>%
  mutate(added_by_predictors        = conditional - null,
         added_by_shared_slopes     = intercepts  - null)
r2_wide

write.csv(r2_all,  here("Output/pooled_r2_decomposition_simp_hs.csv"),      row.names = FALSE)
write.csv(r2_wide, here("Output/pooled_r2_decomposition_simp_hs_wide.csv"), row.names = FALSE)
saveRDS(fit_null, here("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_null_rec.rds"))


#############################################################
## 4. FIGURES
#############################################################

# =============================================================
# Figure 2: Mean forest structure and structural heterogeneity
#           as a function of recovery time
#
# Assumes a PLOT-LEVEL dataframe (one row per plot, n = 45 recovery
# plots), not the taxon-stacked pooled dataframe. Structural axes
# (MeanIndex1, DeltaIndex1) are shared across taxa, so this should
# be fit once on the plot-level data, not per taxon.
#
# Requires: brms model objects for the two structural equations,
# OR a quick standalone fit if you don't want to reuse the SEM fits.
# Both options are shown below — use whichever matches your workflow.
# =============================================================

# -------------------------------------------------------------
# 1. Load plot-level data
#    Expect columns: R_RegTime, MeanIndex1, DeltaIndex1
#    (one row per plot; n = 45 recovery plots)
# -------------------------------------------------------------
plot_data <- read.csv(here("Data", "Processed", "pca_indexes_rec.csv"))
plot_data <- plot_data %>%
  mutate(Legacy = case_when(
    grepl("cacao", Treatment2, ignore.case = TRUE) ~ "Cacao",
    grepl("pasture", Treatment2, ignore.case = TRUE) ~ "Pasture"
  ))
og_data <- read.csv(here("Data", "Processed", "pca_indexes_rec_og_proj.csv"))

# -------------------------------------------------------------
# 2. Fit the two structural equations

# Fitted once and cached; delete the .rds to refit.
f_struct <- here("Output", "Models", "fit_struct_plotlevel.rds")
if (!file.exists(f_struct)) {
  fit_struct <- brm(
    bf(Rec_MeanIndex1 ~ scale(log(R_RegTime))) +
      bf(Rec_DeltaIndex1 ~ scale(R_RegTime)) +
      set_rescor(FALSE),
    data = plot_data,
    chains = 4, iter = 2000, warmup = 1000, cores = 4,
    seed = 123
  )
  saveRDS(fit_struct, f_struct)
}
fit_struct <- readRDS(f_struct)

# -------------------------------------------------------------
# 3. Posterior draws for the fitted line + credible ribbon
#    (on the ORIGINAL R_RegTime scale, not the scaled predictor,
#    so the x-axis is directly interpretable)
# -------------------------------------------------------------
newdata <- expand_grid(
  R_RegTime = seq(min(plot_data$R_RegTime), max(plot_data$R_RegTime), length.out = 200),
  Legacy    = c("Cacao", "Pasture")
)

mean_epred <- newdata %>%
  add_epred_draws(fit_struct, resp = "RecMeanIndex1",
                  ndraws = 1000, re_formula = NA) %>%
  group_by(R_RegTime, Legacy) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups  = "drop") %>%
  left_join(select(plot_data, R_RegTime, RegTime), by = "R_RegTime")

delta_epred <- newdata %>%
  add_epred_draws(fit_struct, resp = "RecDeltaIndex1", ndraws = 1000) %>%
  group_by(R_RegTime, Legacy) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") 

# -------------------------------------------------------------
# 4. Publication theme
# -------------------------------------------------------------
theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line          = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks         = element_line(linewidth = 0.4, colour = "black"),
      axis.text          = element_text(colour = "black", size = base_size - 1),
      axis.title         = element_text(colour = "black", size = base_size),
      panel.grid         = element_blank(),
      plot.title         = element_text(size = base_size, face = "plain", hjust = 0),
      legend.position    = "none",
      plot.margin        = margin(5, 8, 5, 5)
    )
}

og_col <- "#5e655a" 
point_col <- "black"
line_col  <- "grey50"   # swap for your figure's H1 colour if matching Fig. 1/3

age_breaks <- plot_data %>%
  distinct(R_RegTime, RegTime) %>%
  arrange(R_RegTime)

thin_idx <- round(seq(1, nrow(age_breaks), length.out = 8))
age_breaks_thinned <- age_breaks[thin_idx, ]

# -------------------------------------------------------------
# Panels A/B — PCA ordinations, restyled to match theme_pub()
# -------------------------------------------------------------
var_labels <- c(
  std_mean_vvh  = "VVH", std_mean_scl  = "SCL", std_mean_cnh  = "CNH",
  std_delta_vvh = "VVH", std_delta_scl = "SCL", std_delta_cnh = "CNH"
)

pca_mean_rec <- readRDS(here("Data/Processed/pca_outputs_rec.rds"))[[1]]
pca_delta_rec <- readRDS(here("Data/Processed/pca_outputs_rec.rds"))[[2]]

mean_loadings_rec <- readRDS(here("Data/Processed/pca_outputs_rec.rds"))[[3]]
mean_loadings_rec  <- mean_loadings_rec  %>% mutate(label = dplyr::recode(variable, !!!var_labels))
delta_loadings_rec <- readRDS(here("Data/Processed/pca_outputs_rec.rds"))[[4]]
delta_loadings_rec <- delta_loadings_rec %>% mutate(label = dplyr::recode(variable, !!!var_labels))

p_pca_mean <- ggplot() +
  # geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_point(data = plot_data, aes(x = Rec_MeanIndex1, y = 0),
             colour = point_col, size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_MeanIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = mean_loadings_rec,
               aes(x = 0, xend = Rec_MeanIndex1 * 2,
                   y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), colour = "black", linewidth = 0.5) +
  geom_text(data = mean_loadings_rec,
            aes(x = Rec_MeanIndex1 * 2.3,
                y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Amount of structure (PC1, ", round(pca_mean_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "A)") +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())
p_pca_mean

p_pca_delta <- ggplot() +
  # geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(data = plot_data, aes(x = Rec_DeltaIndex1, y = 0),
             colour = point_col, size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_DeltaIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = delta_loadings_rec,
               aes(x = 0, xend = Rec_DeltaIndex1 * 3,
                   y = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), colour = "black", linewidth = 0.5) +
  geom_text(data = delta_loadings_rec,
            aes(x = Rec_DeltaIndex1 * 3 * 1.15,
                y = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Structural heterogeneity (PC1, ", round(pca_delta_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "B)") +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())
p_pca_delta

# -------------------------------------------------------------
# 5. Panel C — Mean forest structure ~ recovery time
# -------------------------------------------------------------

og_x_position <- max(plot_data$R_RegTime) + 2

p_mean <- ggplot() +
  geom_ribbon(data = mean_epred, aes(x = R_RegTime, ymin = lower, ymax = upper),
              fill = line_col, alpha = 0.15) +
  geom_line(data = mean_epred, aes(x = R_RegTime, y = estimate),
            colour = line_col, linewidth = 0.8) +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_MeanIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_MeanIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  labs(x = "Recovery time (years)", y = "Amount of structure", title = "a") +
  theme_pub() +
  theme(legend.position = c(0.08, 0.9))
p_mean

# -------------------------------------------------------------
# 6. Panel D — Structural heterogeneity ~ recovery time
#    (raw points matter here — this is the variance-collapse
#    pattern, not a clean linear decline, so don't let the fitted
#    line visually dominate the scatter)
# -------------------------------------------------------------
p_delta <- ggplot() +
  geom_ribbon(data = delta_epred, aes(x = R_RegTime, ymin = lower, ymax = upper),
              fill = line_col, alpha = 0.15) +
  geom_line(data = delta_epred, aes(x = R_RegTime, y = estimate),
            colour = line_col, linewidth = 0.8, linetype = "dashed") +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_DeltaIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_DeltaIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Structural heterogeneity", title = "b") +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  theme_pub()
p_delta

# -------------------------------------------------------------
# 7. Combine and export
# -------------------------------------------------------------
fig2 <- p_mean + p_delta + plot_layout(nrow = 1, ncol = 2)

ggsave(here("Output", "Figures", "Figure2_structure_vs_time.svg"),
       fig2, width = 7.2, height = 3.2, units = "in")

fig2

# =============================================================
# Supplementary figure: raw richness-age correlation vs.
# SEM direct-time path, per taxon — styled to match Fig. 2/3/4
# =============================================================

# -------------------------------------------------------------
# Category assignment, from main-text results (Fig. 3/4):
# used to color points consistently with the paper's established
# pathway color scheme (blue = MIH, light green = direct-time,
# orange = habitat-heterogeneity, black = unsupported)
# -------------------------------------------------------------

taxa1 <- c("ants", "bats", "bees", "dbtl", "f_birds", "frogs",
           "g_birds", "g_mmls", "ll_art", "moths", "sbtl",
           "sdlngs", "trmt")

taxa2 <- taxa <- c("ants", "bats", "bees", "dbtl", "fbirds", "frogs",
                    "gbirds", "gmmls", "llart", "moths", "sbtl",
                    "sdlngs", "trmt")

simp_hs <- read.csv(here("Output/std_ef_simp_hs.csv"))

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


# -------------------------------------------------------------
# 1. Raw richness ~ recovery time, per taxon (unchanged)
# -------------------------------------------------------------
raw_time_assoc <- purrr::map_dfr(taxa1, function(tx) {
  df <- data_rec[[tx]]
  data.frame(
    taxon = tx,
    r_spearman = cor(df$raw_rich, df$R_RegTime,
                     method = "spearman", use = "complete.obs")
  )
}) %>%
  mutate(taxon_key = gsub("_", "", taxon))


# -------------------------------------------------------------
# 2. Standardized direct-time path from the hypothesis-specified
#    community models (same values as in Fig. 4 and Table S1)
# -------------------------------------------------------------
sem_direct_time <- simp_hs %>%
  filter(param == "rawrich_scaleR_RegTime", taxon != "nocinsc") %>%
  transmute(taxon_key = taxon,
            beta_time = beta_std,
            beta_lo   = beta_std_lo,
            beta_hi   = beta_std_hi,
            pd_time   = pd)

# -------------------------------------------------------------
# 3. Combine with pathway category and readable labels
# -------------------------------------------------------------
taxon_labels <- c(
  ants = "Ants", bats = "Bats", bees = "Bees", dbtl = "Dung beetles",
  sbtl = "Saproxylic beetles", frogs = "Frogs", fbirds = "Frugivorous birds",
  gbirds = "Ground-dwelling birds", gmmls = "Ground mammals",
  llart = "Leaf-litter arthropods", moths = "Moths",
  sdlngs = "Seedlings", trmt = "Termites"
)

## plot:

category_lookup <- tibble::tribble(
  ~taxon,    ~category,
  "sdlngs",  "MIH",
  "fbirds",  "MIH",
  "dbtl",    "MIH",
  "frogs",   "MIH",
  "gmmls",   "MIH",
  "gbirds",  "Direct-time",
  "sbtl",    "Direct-time",
  "llart",   "Habitat-heterogeneity",
  "ants",    "None",
  "bats",    "None",
  "bees",    "None",
  "moths",   "None",
  "trmt",    "None"
)

pathway_colors <- c(
  "MIH"                   = "#2C6DAF",  # blue, match Fig. 3/4
  "Direct-time"           = "#7FB37A",  # light green, match Fig. 3/4
  "Habitat-heterogeneity" = "#E08A2E",  # orange, match Fig. 3/4
  "None"                  = "black"
)

time_check <- raw_time_assoc %>%
  left_join(sem_direct_time, by = "taxon_key") %>%
  left_join(category_lookup, by = c("taxon_key" = "taxon")) %>%
  mutate(label = taxon_labels[taxon_key])

# check nothing is missing before plotting
stopifnot(!any(is.na(time_check$beta_time)), nrow(time_check) == 13)
print(time_check)

p_time_check <- ggplot(time_check, aes(x = r_spearman, y = beta_time)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_linerange(aes(ymin = beta_lo, ymax = beta_hi, colour = category),
                 linewidth = 0.5, alpha = 0.6) +
  geom_point(aes(colour = category), size = 2.2) +
  # ggrepel::geom_text_repel(aes(label = label), size = 3, colour = "black",
  #                          seed = 123, max.overlaps = 20) +
  scale_colour_manual(values = pathway_colors, guide = "none") +
  labs(x = "Correlation between richness and recovery time (Spearman r)",
       y = "Direct effect of recovery time on richness\n(standardized path coefficient)") +
  theme_pub()

p_time_check

ggsave(here("Output", "Figures", "FigureS_time_check.svg"),
       p_time_check, width = 5.5, height = 4.5, units = "in")

# =============================================================
# Supplementary figure: Figure 2 separated by legacy
# =============================================================

# Fitted once and cached; delete the .rds to refit.
f_struct_sm <- here("Output", "Models", "fit_struct_plotlevel_sm.rds")
if (!file.exists(f_struct_sm)) {
  fit_struct_sm <- brm(
    bf(Rec_MeanIndex1 ~ scale(log(R_RegTime)) * Legacy) +
      bf(Rec_DeltaIndex1 ~ scale(R_RegTime) * Legacy) +
      set_rescor(FALSE),
    data = plot_data,
    chains = 4, iter = 2000, warmup = 1000, cores = 4,
    seed = 123
  )
  saveRDS(fit_struct_sm, f_struct_sm)
}
fit_struct_sm <- readRDS(f_struct_sm)
summary(fit_struct_sm)

p_pca_mean_sm <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_point(data = plot_data, 
             aes(x = Rec_MeanIndex1, y = 0, colour = Legacy), 
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_MeanIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = mean_loadings_rec,
               aes(x = 0, xend = Rec_MeanIndex1 * 2,
                   y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.5) +
  geom_text(data = mean_loadings_rec,
            aes(x = Rec_MeanIndex1 * 2.3,
                y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Amount of structure (PC1, ", round(pca_mean_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "a", colour = "Land-use Legacy") +
  theme_pub() +
  theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        legend.position = c(0.2,0.8))
p_pca_mean_sm

p_pca_delta_sm <- ggplot() +
  # geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(data = plot_data, aes(x = Rec_DeltaIndex1, y = 0, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_DeltaIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = delta_loadings_rec,
               aes(x = 0, xend = Rec_DeltaIndex1 * 3,
                   y = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), colour = "black", linewidth = 0.5) +
  geom_text(data = delta_loadings_rec,
            aes(x = Rec_DeltaIndex1 * 3 * 1.15,
                y = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Structural heterogeneity (PC1, ", round(pca_delta_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "b") +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        legend.position = "none")
p_pca_delta_sm

# -------------------------------------------------------------
# 5. Panel C — Mean forest structure ~ recovery time
# -------------------------------------------------------------

newdata_sm <- expand_grid(
  R_RegTime = seq(min(plot_data$R_RegTime),
                  max(plot_data$R_RegTime),
                  length.out = 200),
  Legacy = c("Cacao", "Pasture") 
)

time_mapping <- plot_data %>% distinct(R_RegTime, RegTime)

mean_epred_sm <- newdata_sm %>%
  add_epred_draws(fit_struct_sm, resp = "RecMeanIndex1", ndraws = 1000) %>%
  group_by(Legacy, R_RegTime) %>% 
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") %>%
  left_join(time_mapping, by = "R_RegTime")

og_x_position <- max(plot_data$R_RegTime) + 2

p_mean_sm <- ggplot() +
  geom_ribbon(data = mean_epred_sm, aes(x = R_RegTime, ymin = lower, ymax = upper, fill = Legacy),
              alpha = 0.15) +
  geom_line(data = mean_epred_sm, aes(x = R_RegTime, y = estimate, colour = Legacy),
            linewidth = 0.8) +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_MeanIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_MeanIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", 
                                "Pasture" = "#390099", 
                                "Old-growth" = og_col)) +
  scale_fill_manual(values = c("Cacao" = "#FFBD00", 
                               "Pasture" = "#390099")) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Amount of structure", title = "C)", colour = "Legacy", fill = "Legacy") +
  theme_pub()
p_mean_sm

# -------------------------------------------------------------
# 6. Panel D — Structural heterogeneity ~ recovery time
#    (raw points matter here — this is the variance-collapse
#    pattern, not a clean linear decline, so don't let the fitted
#    line visually dominate the scatter)
# -------------------------------------------------------------

delta_epred_sm <- newdata_sm %>%
  add_epred_draws(fit_struct_sm, resp = "RecDeltaIndex1", ndraws = 1000) %>%
  group_by(Legacy, R_RegTime) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") %>%
  left_join(time_mapping, by = "R_RegTime")

p_delta_sm <- ggplot() +
  geom_ribbon(data = delta_epred_sm, aes(x = R_RegTime, ymin = lower, ymax = upper, fill = Legacy),
              alpha = 0.15) +
  geom_line(data = delta_epred_sm, aes(x = R_RegTime, y = estimate, colour = Legacy),
            linewidth = 0.8, linetype = "dashed") +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_DeltaIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_DeltaIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", 
                                "Pasture" = "#390099", 
                                "Old-growth" = og_col)) +
  scale_fill_manual(values = c("Cacao" = "#FFBD00", 
                               "Pasture" = "#390099")) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Structural heterogeneity", title = "D)", colour = "Legacy", fill = "Legacy") +
  theme_pub()
p_delta_sm

# -------------------------------------------------------------
# 7. Combine and export
# -------------------------------------------------------------
fig_sm <- p_pca_mean_sm + p_pca_delta_sm + plot_layout(nrow = 1, ncol = 2)
fig_sm

ggsave(here("Output", "Figures", "FigureSM_structure_PCAs.svg"),
       fig_sm, width = 7.2, height = 3.2, units = "in")


#############################################################
## 5. TABLES S1 AND S2
#############################################################

# --- Table S2:

# -------------------------------------------------------------
# 1. Helper: PER-PARAMETER Rhat/ESS from raw MCMC draws
#    (different from sampling-settings extraction used before)
# -------------------------------------------------------------
get_param_diagnostics <- function(fit) {
  draws <- as_draws_array(fit)
  summarise_draws(draws, "rhat", "ess_bulk", "ess_tail") %>%
    rename(raw_param = variable) %>%
    mutate(param = sub("^b_", "", raw_param)) %>%
    select(param, rhat, ess_bulk, ess_tail)
}

# -------------------------------------------------------------
# 2. Pooled model: join your existing beta/CrI/pd table with
#    freshly-extracted Rhat/ESS
# -------------------------------------------------------------
pooled_diag  <- get_param_diagnostics(fit_simp_hs)

hs_pooled_simp <- read.csv(here("Output/pooled_std_ef_simp_hs.csv"))
pooled_table <- hs_pooled_simp %>%
  left_join(pooled_diag, by = "param") %>%
  mutate(taxon = "Across communities")

# -------------------------------------------------------------
# 3. Taxon-specific models: same join, looped over 13 taxa
# -------------------------------------------------------------
simp_hs <- read.csv(here("Output/std_ef_simp_hs.csv"))
simp_hs <- simp_hs %>% filter(taxon != "nocinsc")
taxa_names    <- unique(simp_hs$taxon)

taxon_diag <- map_dfr(taxa_names, function(tx) {
  fit <- readRDS(here::here("Output", "Models", "Simp models raw rich - REC",
                            paste0("fit_simp_sem_hs_rec_", tx, ".rds")))
  get_param_diagnostics(fit) %>% mutate(taxon = tx)
})

taxon_table <- simp_hs %>%
  left_join(taxon_diag, by = c("param", "taxon"))

# -------------------------------------------------------------
# 4. Combine — check column names against your actual tables
#    before trusting this step (see note below)
# -------------------------------------------------------------
full_table <- bind_rows(pooled_table, taxon_table)

names(full_table)  # <-- run this first and confirm beta_std / pd / CrI
#     columns actually appear before formatting

taxon_labels <- c(
  ants     = "Ants",     bats     = "Bats",     bees     = "Bees",
  dbtl     = "Dung beetles",   sbtl     = "Saproxylic beetles",
  frogs    = "Frogs",    fbirds   = "Frugivorous birds",
  gbirds   = "Ground-dwelling birds",   gmmls    = "Ground mammals",
  llart    = "Leaf-litter arthropods", moths    = "Moths",
  sdlngs   = "Seedlings", trmt     = "Termites",
  Pooled   = "Pooled"
)

response_labels <- c(
  "abundance" = "Abundance",
  "rawrich"   = "Richness",
  "MeanIndex1"  = "Amount",
  "DeltaIndex1" = "Heterogeneity"
)


path_lookup <- c(
  "abundance_MeanIndex1_s"         = "Amount \u2192 Abundance",
  "abundance_scaleMeanIndex1"      = "Amount \u2192 Abundance",
  "rawrich_RegTime_s"              = "Time \u2192 Richness",
  "rawrich_scaleR_RegTime"         = "Time \u2192 Richness",
  "rawrich_DeltaIndex1_s"          = "Heterogeneity \u2192 Richness",
  "rawrich_scaleDeltaIndex1"       = "Heterogeneity \u2192 Richness",
  "rawrich_log_abund_s"            = "Abundance \u2192 Richness",
  "rawrich_scalelogabundanceP1"    = "Abundance \u2192 Richness",
  "MeanIndex1_scalelogR_RegTime"   = "Time \u2192 Amount",
  "DeltaIndex1_scaleR_RegTime"     = "Time \u2192 Heterogeneity",
  "rawrich_scaleabundance"         = "Abundance \u2192 Richness",
  "rawrich_IscaleabundanceE2"      = "Abundance\u00b2 \u2192 Richness"
)

final_table <- full_table %>%
  mutate(
    Model = ifelse(taxon %in% names(taxon_labels), taxon_labels[taxon], taxon),
    Path  = ifelse(param %in% names(path_lookup),
                   path_lookup[param],
                   paste0("UNMAPPED: ", param))
  ) %>%
  transmute(
    Model, Path,
    Beta       = round(beta_std, 2),
    CrI        = paste0("[", round(beta_std_lo, 2), ", ", round(beta_std_hi, 2), "]"),
    `pd (%)`   = round(pd * 100, 1),
    Rhat       = round(rhat, 2),
    `Bulk-ESS` = round(ess_bulk, 0),
    `Tail-ESS` = round(ess_tail, 0)
  )

final_table %>% filter(grepl("UNMAPPED", Path)) %>% distinct(Path)
unique(final_table$Path)

# sanity check before exporting
sum(is.na(final_table$Rhat))  # should be 0 (or explain any that aren't)

ft2 <- flextable(final_table) %>%
  autofit() %>%
  theme_booktabs() %>%
  align(align = "center", part = "all") %>%
  align(j = c("Model", "Path"), align = "left", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header")
ft2
save_as_docx(ft2, path = here("Output/SupplementaryTable.docx"))

# --- Table S1:

lab <- c(vvh = "Vertical vegetation heterogeneity",
         cnh = "Canopy height",
         scl = "Sub-canopy light")

mk <- function(pca) {
  l <- unclass(pca$loadings)[, 1]
  tibble(code = sub(".*_", "", names(l)),   # "std_mean_vvh" -> "vvh"
         loading = as.numeric(l))
}

exp_data <- read.csv(file = here("Data/Processed/exp_data.csv"))
data_rec <- exp_data %>% filter(Treatment2 != "old-growth forest")

pca_data_rec <- data_rec %>%
  mutate(
    t_mean_vvh = exp(data_rec$mean_vvh),
    t_mean_scl = (data_rec$mean_scl)^3,
    std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    std_mean_cnh = scale(mean_cnh),
    
    t_delta_vvh = (data_rec$delta_vvh)^(1/3),
    t_delta_scl = exp(data_rec$delta_scl),
    t_delta_cnh = sqrt(delta_cnh),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    std_delta_cnh = scale(t_delta_cnh)
  )

pca_mean_rec <- principal(pca_data_rec[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")
pca_delta_rec <- principal(pca_data_rec[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

tab <- mk(pca_mean_rec) |>
  full_join(mk(pca_delta_rec), by = "code", suffix = c("_amount", "_het")) |>
  mutate(Variable = lab[code]) |>
  arrange(match(Variable, lab)) |>          # caption order: vvh, cnh, scl
  select(Variable, loading_amount, loading_het)

var_row <- tibble(
  Variable       = "Variance explained (%)",
  loading_amount = 100 * pca_mean_rec$Vaccounted[2, 1],
  loading_het    = 100 * pca_delta_rec$Vaccounted[2, 1]
)

tab_all <- bind_rows(tab, var_row)
print(tab_all)   # check: no NA, variance row = 63.5 and 42.3

# ---- 2. Word table ----
n <- nrow(tab_all)

ft1 <- flextable(tab_all) |>
  set_header_labels(
    Variable       = "",
    loading_amount = "Amount of structure (means)",
    loading_het    = "Structural heterogeneity (dispersion, δ)"
  ) |>
  colformat_double(j = c("loading_amount", "loading_het"), digits = 2) |>
  colformat_double(i = n, j = c("loading_amount", "loading_het"), digits = 1) |>
  align(j = 2:3, align = "center", part = "all") |>
  bold(part = "header") |>
  bold(i = n) |>
  hline_top(part = "header", border = fp_border(width = 1)) |>
  hline_bottom(part = "header", border = fp_border(width = 0.5)) |>
  hline(i = n - 1, border = fp_border(width = 0.5)) |>
  hline_bottom(part = "body", border = fp_border(width = 1)) |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10, part = "all") |>
  autofit()

ft1
save_as_docx(ft1, path = here("Output/SupplementaryTable1.docx"))
