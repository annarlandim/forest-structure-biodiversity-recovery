###################################
## SEMs to test the hypotheses: ##
## I) Energy-richness           ##
## II) Habitat heterogeneity    ##
##################################

# ============================================================
# STAGE 2 BASE = STAGE 1 WINNER (do NOT hardcode Model 2).
# Per taxon: determine the Stage 1 winner by the rule
#   (best only if elpd_diff > 2*se_diff over all others;
#    else tie -> simplest model that still contains BOTH
#    structural pathways, so Stage 2 can decompose them).
# Build H1_only / H2_only by editing the WINNER's response
#   submodels, and suffix objects with the winner's number
#   (_<winner>_5, _<winner>_6).
# Stage 2 loo_compare() includes exactly THREE models:
#   {winner, H1_only, H2_only}. Do NOT add other Stage 1
#   models (e.g. Model 1) into the Stage 2 comparison —
#   that reintroduces the time question and confounds it
#   with the pathway question.
# For ants/data_all the winner was Model 2 (full_mediation).
# 
# The reference script is filled in for ants/data_all, where 
# the Stage 1 winner happened to be Model 2 and the abundance 
# family is poisson. These are results for ants, not fixed settings. 
# When you eventually generalize, the Stage 1 winner must be 
# recomputed per taxon from the LOO rule, and the abundance 
# family chosen per taxon — never copy ants' Model 2 or poisson 
# onto other taxa.
# ============================================================
# Data:

resp_data <- readRDS("Data/Processed/resp_data.RDS")
str(resp_data)
exp_data <- read.csv("Data/Processed/pca_indexes.csv")
str(exp_data)

data_all <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, DeltaIndex2,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0),
      R_RegTime = dense_rank(RegTime)
    ) 
}, resp_data, names(resp_data))
str(data_all)

data_pasture <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active cacao", "cacao regeneration early", "cacao regeneration late"))
}, resp_data, names(resp_data))
str(data_pasture)

data_cacao <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, CMeanIndex1, CDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active pasture", "pasture regeneration early", "pasture regeneration late"))
}, resp_data, names(resp_data))
str(data_cacao)


# New model selection

data_all <- lapply(data_all, function(df) {
  df %>%
    mutate(R_RegTime_s = scale(R_RegTime)[,1],
           MeanIndex1_s  = scale(MeanIndex1)[,1],
           DeltaIndex1_s = scale(DeltaIndex1)[,1],
           abundance_s   = scale(abundance)[,1])
})

data_pasture <- lapply(data_pasture, function(df) {
  df %>%
    mutate(R_RegTime_s = scale(R_RegTime)[,1],
           PMeanIndex1_s  = scale(PMeanIndex1)[,1],
           PDeltaIndex1_s = scale(PDeltaIndex1)[,1],
           abundance_s   = scale(abundance)[,1])
})

data_cacao <- lapply(data_cacao, function(df) {
  df %>%
    mutate(R_RegTime_s = scale(R_RegTime)[,1],
           CMeanIndex1_s  = scale(CMeanIndex1)[,1],
           CDeltaIndex1_s = scale(CDeltaIndex1)[,1],
           abundance_s   = scale(abundance)[,1])
})

## Rarified richness:

# ============================================================
# Two-stage model selection — ANTS, data_all (PROTOTYPE)
# Stage 1: four time-structure models (1-4)
# Stage 2: two pathway reductions (5,6) from the Stage 1 winner
# Abundance family for ants = poisson (frozen); richness = gaussian
# ============================================================

# ---- Shared submodels (unchanged across several models) ----
# Structure submodels: RegTime -> mean / delta
ants_bf_mean  <- bf(MeanIndex1  ~ R_RegTime_s, family = gaussian())
ants_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())

# Intercept-only structure submodels (used ONLY in model 4)
ants_bf_mean_int  <- bf(MeanIndex1  ~ 1, family = gaussian())
ants_bf_delta_int <- bf(DeltaIndex1 ~ 1, family = gaussian())

# ============================================================
# STAGE 1 — four models, BOTH pathways present in all of them
# ============================================================

# ---- Model 1: PARTIAL (RegTime in all four submodels) ----
ants_bf_abun_1 <- bf(abundance  ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_1 <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_1 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),   # poisson: no shape prior
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

ants_fit_a_s_1 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_1 + ants_bf_rich_1 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_1,
  cores = 4, chains = 4, iter = 2000
)

# ---- Model 2: FULL MEDIATION (RegTime only upstream; out of abun & rich) ----
ants_bf_abun_2 <- bf(abundance  ~ MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_2 <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_2 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

ants_fit_a_s_2 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2 + ants_bf_rich_2 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_2,
  cores = 4, chains = 4, iter = 2000
)

# ---- Model 3: DIRECT (structure out of abun & rich; RegTime stays everywhere) ----
# Note: abundance_s KEPT in richness (it's the more-individuals link, not a structure path)
ants_bf_abun_3 <- bf(abundance  ~ R_RegTime_s,               family = poisson())
ants_bf_rich_3 <- bf(rr_rich_mn ~ R_RegTime_s + abundance_s, family = gaussian())

ants_priors_a_s_3 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

ants_fit_a_s_3 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_3 + ants_bf_rich_3 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_3,
  cores = 4, chains = 4, iter = 2000
)

# ---- Model 4: STRUCTURE-ONLY (RegTime fully absent; mean/delta intercept-only) ----
ants_bf_abun_4 <- bf(abundance  ~ MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_4 <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_4 <- c(
  prior(normal(0, 1),   class = Intercept, resp = MeanIndex1),  # intercept-only submodel
  prior(exponential(1), class = sigma,     resp = MeanIndex1),
  prior(normal(0, 1),   class = Intercept, resp = DeltaIndex1),
  prior(exponential(1), class = sigma,     resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,         resp = abundance),
  prior(normal(0, 1),   class = b,         resp = rrrichmn),
  prior(exponential(3), class = sigma,     resp = rrrichmn)
)

ants_fit_a_s_4 <- brm(
  ants_bf_mean_int + ants_bf_delta_int + ants_bf_abun_4 + ants_bf_rich_4 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_4,
  cores = 4, chains = 4, iter = 2000
)

# ============================================================
# STAGE 1 SELECTION
# ============================================================
ants_fit_a_s_1 <- add_criterion(ants_fit_a_s_1, "loo", moment_match = TRUE)
ants_fit_a_s_2 <- add_criterion(ants_fit_a_s_2, "loo", moment_match = TRUE)
ants_fit_a_s_3 <- add_criterion(ants_fit_a_s_3, "loo", moment_match = TRUE)
ants_fit_a_s_4 <- add_criterion(ants_fit_a_s_4, "loo", moment_match = TRUE)

# CHECK: same n across models, or LOO comparison is invalid
sapply(list(ants_fit_a_s_1, ants_fit_a_s_2, ants_fit_a_s_3, ants_fit_a_s_4), nobs)

loo_compare(ants_fit_a_s_1, ants_fit_a_s_2, ants_fit_a_s_3, ants_fit_a_s_4)
# Rule: best model only if elpd_diff > 2*se_diff over all others; otherwise tie -> simplest model.
# Complexity (fewest free coefs first): 4 (structure_only) < 3 (direct) ~ 2 (full_med) < 1 (partial)

# ============================================================
# STAGE 2 — pathway decomposition, built from the Stage 1 winner
# WINNER = Model 2 (full_mediation): RegTime upstream only,
#   both structural pathways present in the response submodels.
# Stage 1 result: Models 1-3 indistinguishable (Delta elpd < 2*se);
#   Model 4 decisively rejected (elpd_diff -59.9, se 7.5).
#   Model 2 retained as simplest config keeping BOTH structural
#   pathways, which Stage 2 needs to decompose.
# Base response submodels (from Model 2), for reference:
#   abundance  ~ MeanIndex1_s + DeltaIndex1_s
#   rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s
# Suffix convention: _<winner>_5 and _<winner>_6  -> here _2_5, _2_6
# ============================================================

# ---- Model 2_5: H1_only ----
# Mediated pathway only: mean -> abundance -> richness.
# Remove DeltaIndex1_s from BOTH abundance and richness.
ants_bf_abun_2_5 <- bf(abundance  ~ MeanIndex1_s,               family = poisson())
ants_bf_rich_2_5 <- bf(rr_rich_mn ~ abundance_s, family = gaussian())

ants_priors_a_s_2_5 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),   # poisson: no shape prior
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

ants_fit_a_s_2_5 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2_5 + ants_bf_rich_2_5 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_2_5,
  cores = 4, chains = 4, iter = 2000
)

# ---- Model 2_6: H2_only ----
# Direct niche pathway only: delta -> richness (direct).
# Remove MeanIndex1_s from BOTH abundance and richness,
#   AND remove DeltaIndex1_s from abundance.
# Keep abundance_s in richness (sampling control, belongs to neither hypothesis).
ants_bf_abun_2_6 <- bf(abundance  ~ 1,                          family = poisson())
ants_bf_rich_2_6 <- bf(rr_rich_mn ~ DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_2_6 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  # abundance is intercept-only here -> prior on Intercept, not b
  prior(normal(0, 1),   class = Intercept, resp = abundance),
  prior(normal(0, 1),   class = b,         resp = rrrichmn),
  prior(exponential(3), class = sigma,     resp = rrrichmn)
)

ants_fit_a_s_2_6 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2_6 + ants_bf_rich_2_6 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_2_6,
  cores = 4, chains = 4, iter = 2000
)

# ---- Stage 2 comparison: winner vs H1_only vs H2_only (THREE models) ----
ants_fit_a_s_2_5 <- add_criterion(ants_fit_a_s_2_5, "loo", moment_match = TRUE)
ants_fit_a_s_2_6 <- add_criterion(ants_fit_a_s_2_6, "loo", moment_match = TRUE)

# same n across all three, or comparison is invalid
sapply(list(ants_fit_a_s_2, ants_fit_a_s_2_5, ants_fit_a_s_2_6), nobs)

loo_compare(ants_fit_a_s_3, ants_fit_a_s_2, ants_fit_a_s_2_5, ants_fit_a_s_2_6)

summary(ants_fit_a_s_2)      # winner (both pathways)
summary(ants_fit_a_s_2_5)    # H1_only
summary(ants_fit_a_s_2_6)    # H2_only

bayes_R2(ants_fit_a_s_2)     # of the finally selected model 