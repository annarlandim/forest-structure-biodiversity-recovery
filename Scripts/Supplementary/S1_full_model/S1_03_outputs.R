#############################################################
## S1_03_outputs.R
## SI full model: standardized coefficients, Bayesian R2 and Table S3 (full vs main model)
##
## Input : fits from S1_01, S1_02, 06 and 07
## Output: Output/{std_ef_full_hs, r2_full_hs, pooled_std_ef_full_hs, pooled_r2_full_hs}.csv,
##         Output/FullModel/*.csv, Output/SupplementaryTable_FullModel.docx
## Paths are relative to the project root via here().
#############################################################


#############################################################
## 1. ASSEMBLAGE-SPECIFIC FULL SEMs — standardized coefficients and Bayesian R2
#############################################################

## Same method as 08_outputs_figures_tables.R (Nakagawa, Johnson &
## Schielzeth 2017 variance-decomposition standardization).

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "llart",
                "moths", "fbirds", "gbirds", "gmmls", "sdlngs", "trmt")
hs_fits <- map(taxa_names, ~ readRDS(
  here("Output", "Models", "Full models raw rich - REC", paste0("fit_sem_hs_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)
names(hs_fits)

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
# FULL TABLE — all 14 taxa, all 4 equations
# =============================================================
all_std_effects_hs <- map_dfr(names(hs_fits), function(taxon) {
  fit <- hs_fits[[taxon]]
  bind_rows(
    extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
    extract_all_paths(fit, "rawrich")     %>% mutate(taxon = taxon, equation = "richness"),
    extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "MeanIndex1"),
    extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "DeltaIndex1")
  )
})

# arrow thickness classes for the figure (your 5-class scheme)
all_std_effects_hs <- all_std_effects_hs %>%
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

all_r2_hs <- map_dfr(names(hs_fits), ~ extract_bayes_r2(hs_fits[[.x]], .x))

write.csv(all_std_effects_hs, here("Output/std_ef_full_hs.csv"))
write.csv(all_r2_hs, here("Output/r2_full_hs.csv"))

#############################################################
## 2. POOLED FULL SEM — standardized coefficients and Bayesian R2
#############################################################

fit_pooled_hs <- readRDS(here("Output/Models/Full models raw rich - REC/Pooled/fit_pooled_sem_hs_rec.rds"))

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
  extract_all_paths_pooled(fit_pooled_hs,      "abundance")   %>% mutate(model = "horseshoe", equation = "abundance"),
  extract_all_paths_pooled(fit_pooled_hs,      "rawrich")     %>% mutate(model = "horseshoe", equation = "richness")
)
# MeanIndex1/DeltaIndex1 excluded here deliberately — use the PLOT-LEVEL
# fits (07_pooled_SEM.R) for those two paths, per the pseudo-replication decision.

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
  extract_bayes_r2_plot_level(fit_pooled_hs,      "horseshoe")
)
plot_level_r2

write.csv(pooled_std_effects, here("Output/pooled_std_ef_full_hs.csv"))
write.csv(pooled_r2, here("Output/pooled_r2_full_hs.csv"))
write.csv(plot_level_r2, here("Output/pooled_r2_full_hs_mean_and_delta.csv"))

#############################################################
## 3. TABLE S3 — full model vs main (hypothesis-specified) model
#############################################################

# --- Table S3: full model (all paths estimated freely) vs hypothesis-specified model
# Same layout as the legacy table. Only the abundance and richness equations are
# shown: the structural equations (time -> amount, time -> heterogeneity) are
# identical in both models. Everything is recomputed from the saved fits and
# cached in Output/FullModel/, so the slow steps run only once.

prim_dir  <- here("Output", "Models", "Simp models raw rich - REC")
prim_pool <- file.path(prim_dir, "Pooled", "fit_pooled_sem_hs_rec_simp.rds")
full_dir  <- here("Output", "Models", "Full models raw rich - REC")
full_pool <- file.path(full_dir, "Pooled", "fit_pooled_sem_hs_rec.rds")
full_out  <- here("Output", "FullModel")
dir.create(full_out, showWarnings = FALSE)

# file names of the 13 assemblages (not called `taxa`, to avoid clashing with line 36)
tx_files <- c("ants","bats","bees","dbtl","sbtl","frogs","llart","moths",
              "fbirds","gbirds","gmmls","sdlngs","trmt")

fmt_ci <- function(e, lo, hi) sprintf("%.2f [%.2f, %.2f]", e, lo, hi)

comm_lab <- c(ants = "ants", bats = "bats", bees = "bees", dbtl = "dung beetles",
              sbtl = "saproxylic beetles", frogs = "frogs", llart = "leaf-litter arthropods",
              moths = "moths", fbirds = "frugivorous birds", gbirds = "ground-dwelling birds",
              gmmls = "ground mammals", sdlngs = "seedlings", trmt = "termites")

# ---- standardized coefficients (same logic as S2_03_outputs.R) ----
dist_var_poisson <- function(fit, resp_name) {
  epred <- posterior_epred(fit, resp = resp_name)
  log(1 + 1 / rowMeans(epred))
}
dist_var_negbinomial <- function(fit, resp_name) {
  epred <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws <- as_draws_df(fit)
  shape_col <- paste0("shape_", resp_name)
  if (!shape_col %in% names(draws)) stop("shape parameter not found: ", shape_col)
  log(1 + 1 / mu_by_draw + 1 / draws[[shape_col]])
}
dist_var_negbinomial_pooled <- function(fit, resp_name) {
  epred <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws <- as_draws_df(fit)
  shape_col <- paste0("b_shape_", resp_name, "_Intercept")
  if (!shape_col %in% names(draws)) stop("shape parameter not found: ", shape_col)
  log(1 + 1 / mu_by_draw + 1 / exp(draws[[shape_col]]))
}
dist_var_zi_total <- function(fit, resp_name) {
  yrep <- posterior_predict(fit, resp = resp_name)
  apply(yrep, 1, function(x) stats::var(log(x + 1)))
}
get_family_type <- function(fit, resp_name) fit$formula$forms[[resp_name]]$family$family

standardize_path <- function(fit, resp_name, predictor_name, pooled = FALSE) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]
  fam  <- get_family_type(fit, resp_name)
  if (fam == "gaussian") {
    beta_std <- beta / stats::sd(fit$data[[resp_name]])
  } else if (fam %in% c("zero_inflated_poisson", "zero_inflated_negbinomial")) {
    beta_std <- beta / sqrt(dist_var_zi_total(fit, resp_name))
  } else {
    epred   <- posterior_epred(fit, resp = resp_name)
    var_eta <- apply(log(epred), 1, stats::var)
    var_dist <- switch(fam,
                       "poisson"     = dist_var_poisson(fit, resp_name),
                       "negbinomial" = if (pooled) dist_var_negbinomial_pooled(fit, resp_name)
                       else dist_var_negbinomial(fit, resp_name),
                       stop("family not handled: ", fam))
    beta_std <- beta / sqrt(var_eta + var_dist)
  }
  if (length(unique(round(beta_std, 12))) == 1)
    stop("beta_std collapsed to a constant: ", resp_name, "_", predictor_name)
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025, names = FALSE)
  b_hi  <- stats::quantile(beta_std, 0.975, names = FALSE)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))
  tibble(param = paste0(resp_name, "_", predictor_name),
         beta_std = b_med, lo = b_lo, hi = b_hi, pd = b_pd)
}
extract_all_paths <- function(fit, resp_name, pooled = FALSE) {
  draws  <- as_draws_df(fit)
  b_cols <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  preds  <- setdiff(gsub(paste0("^b_", resp_name, "_"), "", b_cols), "Intercept")
  map_dfr(preds, ~ standardize_path(fit, resp_name, .x, pooled))
}

# map brms coefficient names to a path label; the first three paths exist only
# in the full model, the rest are shared with the main model
path_label_full <- function(param) {
  case_when(
    grepl("^abundance_(scaleR_RegTime|RegTime_s)$", param)       ~ "time -> abundance",
    grepl("^abundance_(scaleDeltaIndex1|DeltaIndex1_s)$", param) ~ "heterogeneity -> abundance",
    grepl("^rawrich_(scaleMeanIndex1|MeanIndex1_s)$", param)     ~ "amount -> richness",
    grepl("^abundance_(scaleMeanIndex1|MeanIndex1_s)", param)    ~ "amount -> abundance",
    grepl("^rawrich_(scaleR_RegTime|RegTime_s)", param)          ~ "time -> richness",
    grepl("^rawrich_(scaleDeltaIndex1|DeltaIndex1_s)", param)    ~ "heterogeneity -> richness",
    grepl("^rawrich_Iscaleabundance", param)                     ~ "abundance^2 -> richness",
    grepl("^rawrich_(scale(log)?abundance|log_abund_s)", param)  ~ "abundance -> richness",
    grepl("^MeanIndex1_(scalelogR_RegTime|logRegTime_s)", param) ~ "time -> amount",
    grepl("^DeltaIndex1_(scaleR_RegTime|RegTime_s)", param)      ~ "time -> heterogeneity",
    TRUE ~ NA_character_)
}

# ---- 1. Standardized coefficients, main vs full ---------------------------------
std_eqs <- function(fit, community, version, pooled = FALSE) {
  bind_rows(extract_all_paths(fit, "abundance", pooled),
            extract_all_paths(fit, "rawrich",   pooled)) %>%
    mutate(community = community, version = version,
           path = path_label_full(param))
}

cache_std <- file.path(full_out, "std_full_vs_main.csv")
res <- list()
for (fn in tx_files) {
  message("std: ", fn)
  res[[paste0(fn, "_m")]] <- std_eqs(readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds"))), fn, "main")
  res[[paste0(fn, "_f")]] <- std_eqs(readRDS(file.path(full_dir, paste0("fit_sem_hs_rec_", fn, ".rds"))), fn, "full")
  gc()
}
p_main <- readRDS(prim_pool)
p_full <- readRDS(full_pool)
stopifnot(nrow(p_main$data) == nrow(p_full$data))   # same pooled data in both
res$pool_m <- std_eqs(p_main, "POOLED", "main", pooled = TRUE)
res$pool_f <- std_eqs(p_full, "POOLED", "full", pooled = TRUE)
rm(p_main, p_full); gc()
std_full <- bind_rows(res)
stopifnot(!anyNA(std_full$path))   # an NA here means an unmapped parameter name
write.csv(std_full, cache_std, row.names = FALSE)
std_full <- read.csv(cache_std)

wide_full <- std_full %>%
  select(community, path, version, beta_std, lo, hi, pd) %>%
  pivot_wider(names_from = version, values_from = c(beta_std, lo, hi, pd)) %>%
  mutate(status = case_when(
    is.na(pd_main)                    ~ "new path (full)",
    pd_main > 0.95 & pd_full > 0.95   ~ "supported in both",
    pd_main <= 0.95 & pd_full <= 0.95 ~ "unsupported in both",
    pd_main > 0.95                    ~ "lost",
    TRUE                              ~ "gained"))
wide_full
write.csv(wide_full, file.path(full_out, "full_vs_main_std_coefficients.csv"), row.names = FALSE)

# ---- 2. Community-level summary (13 community-specific SEMs) ---------------------
comm_full <- wide_full %>%
  filter(community != "POOLED") %>%
  group_by(path) %>%
  summarise(n       = n(),
            is_new  = all(is.na(pd_main)),
            n_sup   = sum(pd_full > 0.95),
            who_sup = paste(comm_lab[community[pd_full > 0.95]], collapse = ", "),
            n_same  = sum(status %in% c("supported in both", "unsupported in both")),
            who_chg = paste0(comm_lab[community], ", ", status)[
              !status %in% c("supported in both", "unsupported in both")] %>%
              paste(collapse = "; "),
            .groups = "drop") %>%
  mutate(comm_txt = if_else(
    is_new,
    paste0(n_sup, "/", n, " supported", if_else(n_sup > 0, paste0(" (", who_sup, ")"), "")),
    paste0(n_same, "/", n, " unchanged", if_else(n_same < n, paste0(" (", who_chg, ")"), ""))))
print(comm_full, width = Inf)

# ---- 3. Bayesian R2 of the pooled models: estimate [95% CrI] -------------------
cache_r2 <- file.path(full_out, "r2_full_vs_main_ci.csv")
r2_ci <- function(fit, resp) {
  r <- bayes_R2(fit, resp = resp)                          # with community effects
  m <- bayes_R2(fit, resp = resp, re_formula = NA)         # shared effects only (not shown in table)
  tibble(est = r[1, "Estimate"], lo = r[1, "Q2.5"], hi = r[1, "Q97.5"],
         marg = m[1, "Estimate"])
}
p_main <- readRDS(prim_pool)
p_full <- readRDS(full_pool)
r2_tab <- map_dfr(c(Abundance = "abundance", Richness = "rawrich"), function(r) {
  a <- r2_ci(p_main, r); b <- r2_ci(p_full, r)
  tibble(main_est = a$est, main_lo = a$lo, main_hi = a$hi, main_marg = a$marg,
         full_est = b$est, full_lo = b$lo, full_hi = b$hi, full_marg = b$marg)
}, .id = "equation")
rm(p_main, p_full); gc()
write.csv(r2_tab, cache_r2, row.names = FALSE)
r2_raw <- read.csv(cache_r2)
print(r2_raw)   # marginal R2 kept here for checking only
r2_tab <- r2_raw %>%
  transmute(equation,
            R2_main = fmt_ci(main_est, main_lo, main_hi),
            R2_full = fmt_ci(full_est, full_lo, full_hi))

# ---- 4. LOO per response, pooled models (positive = full model better) ---------
cache_loo <- file.path(full_out, "loo_full_vs_main_per_response.csv")
safe_loo <- function(fit, ...) {
  l <- loo(fit, ...)
  if (any(l$diagnostics$pareto_k > 0.7)) {
    l2 <- tryCatch(loo(fit, ..., moment_match = TRUE), error = function(e) NULL)
    if (!is.null(l2)) l <- l2
  }
  l
}
p_main <- readRDS(prim_pool)
p_full <- readRDS(full_pool)
loo_full <- map_dfr(c(Abundance = "abundance", Richness = "rawrich"), function(r) {
  l0 <- safe_loo(p_main, resp = r)
  l1 <- safe_loo(p_full, resp = r)
  tibble(elpd_diff  = l1$estimates["elpd_loo", "Estimate"] - l0$estimates["elpd_loo", "Estimate"],
         se_diff    = loo_compare(l0, l1)[2, "se_diff"],
         p_loo_main = l0$estimates["p_loo", "Estimate"],
         p_loo_full = l1$estimates["p_loo", "Estimate"],
         k_bad_main = sum(l0$diagnostics$pareto_k > 0.7),
         k_bad_full = sum(l1$diagnostics$pareto_k > 0.7))
}, .id = "equation")
rm(p_main, p_full); gc()
write.csv(loo_full, cache_loo, row.names = FALSE)
loo_full <- read.csv(cache_loo)
print(loo_full)   # check k_bad_*: mention in the table note if > 0

# ---- 5. Assemble ---------------------------------------------------------------------
path_order_full <- tribble(
  ~equation,   ~path,                         ~Predictor,
  "Abundance", "amount -> abundance",         "Amount of structure",
  "Abundance", "time -> abundance",           "Time",
  "Abundance", "heterogeneity -> abundance",  "Structural heterogeneity",
  "Richness",  "abundance -> richness",       "Abundance",
  "Richness",  "time -> richness",            "Time",
  "Richness",  "heterogeneity -> richness",   "Structural heterogeneity",
  "Richness",  "amount -> richness",          "Amount of structure"
)

pool_coefs <- wide_full %>% filter(community == "POOLED")
stopifnot(all(path_order_full$path %in% pool_coefs$path))

tab_full <- path_order_full %>%
  left_join(pool_coefs, by = "path") %>%
  left_join(comm_full %>% select(path, comm_txt), by = "path") %>%
  left_join(r2_tab, by = "equation") %>%
  left_join(loo_full %>% transmute(equation, dloo = sprintf("%.1f (%.1f)", elpd_diff, se_diff)),
            by = "equation") %>%
  mutate(Response = equation,
         b_main = if_else(is.na(beta_std_main), "–", fmt_ci(beta_std_main, lo_main, hi_main)),
         b_full = fmt_ci(beta_std_full, lo_full, hi_full)) %>%
  select(Response, Predictor, b_main, pd_main, b_full, pd_full,
         comm_txt, R2_main, R2_full, dloo)
stopifnot(!anyNA(tab_full$pd_full), !anyNA(tab_full$comm_txt))
print(tab_full, n = Inf, width = Inf)

# ---- 6. Word table -----------------------------------------------------------------
group_ends_full <- head(cumsum(rle(tab_full$Response)$lengths), -1)

ft4 <- flextable(tab_full) |>
  set_header_labels(Response = "Response", Predictor = "Predictor",
                    b_main = "β [95% CrI]", pd_main = "pd",
                    b_full = "β [95% CrI]", pd_full = "pd",
                    comm_txt = "Community models",
                    R2_main = "Main", R2_full = "Full",
                    dloo = "Δelpd (SE)") |>
  add_header_row(values = c("", "", "Main model", "Full model", "",
                            "Bayesian R²", ""),
                 colwidths = c(1, 1, 2, 2, 1, 2, 1)) |>
  colformat_double(j = c("pd_main", "pd_full"), digits = 3, na_str = "–") |>
  merge_v(j = c("Response", "R2_main", "R2_full", "dloo")) |>
  bold(i = ~ !is.na(pd_main) & pd_main > 0.95, j = c("b_main", "pd_main")) |>
  bold(i = ~ pd_full > 0.95, j = c("b_full", "pd_full")) |>
  bold(part = "header") |>
  align(j = 3:10, align = "center", part = "all") |>
  valign(valign = "top", part = "body") |>
  hline(i = group_ends_full, border = fp_border(color = "grey60", width = 0.5)) |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 9, part = "all") |>
  fix_border_issues() |>
  autofit()
ft4
save_as_docx(ft4, path = here("Output/SupplementaryTable_FullModel.docx"))
