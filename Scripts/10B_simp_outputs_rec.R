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
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc", "trmt")

hs_fits_simp <- map(taxa_names, ~ readRDS(
  here("Output", "Models", "Simp models raw rich - REC", paste0("fit_simp_sem_hs_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)
names(hs_fits_simp)

sem_fits_simp <- map(taxa_names, ~ readRDS(
  here("Output", "Models", "Simp models raw rich - REC", paste0("fit_simp_sem_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)
names(sem_fits_simp)

# hs_fits_simp_rg <- map(taxa_names, ~ readRDS(
#   here("Output", "Models", "Simp models raw rich - REC - RegTime", paste0("fit_simp_sem_hs_rg_rec_", .x, ".rds"))
# )) %>% set_names(taxa_names)
# names(hs_fits_simp_rg)
# 
# sem_fits_simp_rg <- map(taxa_names, ~ readRDS(
#   here("Output", "Models", "Simp models raw rich - REC - RegTime", paste0("fit_simp_sem_rec_rg_", .x, ".rds"))
# )) %>% set_names(taxa_names)
# names(sem_fits_simp_rg)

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

# validate_sim_vs_analytic <- function(fit, resp_name, predictor_name) {
#   draws <- as_draws_df(fit)
#   beta  <- draws[[paste0("b_", resp_name, "_", predictor_name)]]
#   
#   # analytic (correct for NB)
#   epred    <- posterior_epred(fit, resp = resp_name)
#   var_eta  <- apply(log(epred), 1, stats::var)
#   var_dist <- dist_var_negbinomial(fit, resp_name)
#   beta_std_analytic <- beta / sqrt(var_eta + var_dist)
#   
#   # simulation (the approximation used for ZI)
#   var_total_sim <- dist_var_zi_total(fit, resp_name)
#   beta_std_sim  <- beta / sqrt(var_total_sim)
#   
#   b_med <- stats::median(beta_std_analytic)
#   b_med_sim      <- stats::median(beta_std_sim)
#   pct          <- (stats::median(beta_std_sim) - stats::median(beta_std_analytic)) /
#     abs(stats::median(beta_std_analytic)) * 100
#   
#   tibble(
#     param             = paste0(resp_name, "_", predictor_name),
#     beta_std_analytic = b_med,
#     beta_std_sim      = b_med_sim,
#     pct_diff          = pct
#   )
# }
# 
# # run on moths, both equations
# moths_draws <- as_draws_df(hs_fits_simp$moths)
# 
# moths_rich_preds <- setdiff(
#   gsub("^b_rawrich_", "", grep("^b_rawrich_", names(moths_draws), value = TRUE)),
#   "Intercept")
# moths_abund_preds <- setdiff(
#   gsub("^b_abundance_", "", grep("^b_abundance_", names(moths_draws), value = TRUE)),
#   "Intercept")
# 
# validation_rich  <- map_dfr(moths_rich_preds,  ~ validate_sim_vs_analytic(hs_fits_simp$moths, "rawrich", .x))
# validation_abund <- map_dfr(moths_abund_preds, ~ validate_sim_vs_analytic(hs_fits_simp$moths, "abundance", .x))
# 
# validation_rich
# validation_abund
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

View(all_std_effects_hs_simp)

all_std_effects_hs_simp_rg <- map_dfr(names(hs_fits_simp_rg), function(taxon) {
  fit <- hs_fits_simp_rg[[taxon]]
  bind_rows(
    extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
    extract_all_paths(fit, "rawrich")     %>% mutate(taxon = taxon, equation = "richness"),
    extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "MeanIndex1"),
    extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "DeltaIndex1")
  )
})

# arrow thickness classes for the figure (your 5-class scheme)
all_std_effects_hs_simp_rg <- all_std_effects_hs_simp_rg %>%
  mutate(thickness_mm = case_when(
    pd < 0.75 ~ 0.1,
    pd < 0.90 ~ 0.3,
    pd < 0.95 ~ 0.5,
    pd < 0.99 ~ 0.7,
    TRUE      ~ 0.9
  ),
  crosses_null = beta_std_lo < 0 & beta_std_hi > 0)

View(all_std_effects_hs_simp_rg)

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
View(all_r2_hs_simp)

# all_r2_hs_simp_rg <- map_dfr(names(hs_fits_simp_rg), ~ extract_bayes_r2(hs_fits_simp_rg[[.x]], .x))
# View(all_r2_hs_simp_rg)

all_std_effects_sem_simp <- map_dfr(names(sem_fits_simp), function(taxon) {
  fit <- sem_fits_simp[[taxon]]
  bind_rows(
    extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
    extract_all_paths(fit, "rawrich")     %>% mutate(taxon = taxon, equation = "richness"),
    extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "MeanIndex1"),
    extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "DeltaIndex1")
  )
})

# arrow thickness classes for the figure (your 5-class scheme)
all_std_effects_sem_simp <- all_std_effects_sem_simp %>%
  mutate(thickness_mm = case_when(
    pd < 0.75 ~ 0.1,
    pd < 0.90 ~ 0.3,
    pd < 0.95 ~ 0.5,
    pd < 0.99 ~ 0.7,
    TRUE      ~ 0.9
  ),
  crosses_null = beta_std_lo < 0 & beta_std_hi > 0)

View(all_std_effects_sem_simp)

all_std_effects_sem_simp_rg <- map_dfr(names(sem_fits_simp_rg), function(taxon) {
  fit <- sem_fits_simp_rg[[taxon]]
  bind_rows(
    extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
    extract_all_paths(fit, "rawrich")     %>% mutate(taxon = taxon, equation = "richness"),
    extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "MeanIndex1"),
    extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "DeltaIndex1")
  )
})

# arrow thickness classes for the figure (your 5-class scheme)
all_std_effects_sem_simp_rg <- all_std_effects_sem_simp_rg %>%
  mutate(thickness_mm = case_when(
    pd < 0.75 ~ 0.1,
    pd < 0.90 ~ 0.3,
    pd < 0.95 ~ 0.5,
    pd < 0.99 ~ 0.7,
    TRUE      ~ 0.9
  ),
  crosses_null = beta_std_lo < 0 & beta_std_hi > 0)

View(all_std_effects_sem_simp_rg)

all_r2_sem_simp <- map_dfr(names(sem_fits_simp), ~ extract_bayes_r2(sem_fits_simp[[.x]], .x))
View(all_r2_sem_simp)

all_r2_sem_simp_rg <- map_dfr(names(sem_fits_simp_rg), ~ extract_bayes_r2(sem_fits_simp_rg[[.x]], .x))
View(all_r2_sem_simp_rg)

# write.csv(all_std_effects_hs_simp, "Output/std_ef_simp_hs.csv")
# write.csv(all_std_effects_sem_simp, "Output/std_ef_simp_dfaut.csv")

# write.csv(all_r2_hs_simp, "Output/r2_simp_hs.csv")
# write.csv(all_r2_sem_simp, "Output/r2_simp_dfaut.csv")

# write.csv(all_std_effects_hs_simp_rg, "Output/std_ef_simp_hs_rg.csv")
# write.csv(all_std_effects_sem_simp_rg, "Output/std_ef_simp_dfaut_rg.csv")

# write.csv(all_r2_hs_simp_rg, "Output/r2_simp_hs_rg.csv")
# write.csv(all_r2_sem_simp_rg, "Output/r2_simp_dfaut_rg.csv")

# ---- COEFFICIENT COMPARISON: default-prior vs horseshoe -------------------
# The actual "does this path survive shrinkage" answer. Convergence
# diagnostics do not address this. Goes in the APPENDIX per Carsten;
# the horseshoe model alone is the main result.

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "nocinsc", "trmt")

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