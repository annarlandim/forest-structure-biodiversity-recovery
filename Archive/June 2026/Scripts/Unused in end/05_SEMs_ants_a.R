###############################################################
## Two-stage LOO SEM selection — ANTS, data_all             ##
## Template: Scripts/04_Test_SEMs_new_model_selection.R     ##
## Stage 1: four structural models (1-4)                    ##
## Stage 2: two pathway reductions (2_5, 2_6) from winner   ##
## Abundance family: poisson (frozen)                       ##
## Richness response: rr_rich_mn, family = gaussian()       ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

# ---- Output directories -----------------------------------------------
dir.create(here("Output/Models"),          showWarnings = FALSE, recursive = TRUE)
dir.create(here("Output/model_selection"), showWarnings = FALSE, recursive = TRUE)

# ---- Data (verbatim from reference script) ----------------------------
resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, DeltaIndex2,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0),
      R_RegTime   = dense_rank(RegTime)
    )
}, resp_data, names(resp_data))

data_all <- lapply(data_all, function(df) {
  df %>%
    mutate(
      R_RegTime_s   = scale(R_RegTime)[, 1],
      MeanIndex1_s  = scale(MeanIndex1)[, 1],
      DeltaIndex1_s = scale(DeltaIndex1)[, 1],
      abundance_s   = scale(abundance)[, 1]
    )
})

cat("nrow(data_all$ants):", nrow(data_all$ants), "\n")

# ---- Shared structural submodels --------------------------------------
ants_bf_mean      <- bf(MeanIndex1  ~ R_RegTime_s, family = gaussian())
ants_bf_delta     <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_mean_int  <- bf(MeanIndex1  ~ 1,           family = gaussian())  # Model 4 only
ants_bf_delta_int <- bf(DeltaIndex1 ~ 1,           family = gaussian())  # Model 4 only

# ======================================================================
# STAGE 1 — four structural models
# ======================================================================

# ---- Model 1: partial (RegTime in all four submodels) ----------------
ants_bf_abun_1 <- bf(abundance  ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_1 <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_1 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

cat("Fitting Model 1 (partial)...\n")
ants_fit_a_s_1 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_1 + ants_bf_rich_1 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_1,
  cores = 4, chains = 4, iter = 2000
)
saveRDS(ants_fit_a_s_1, here("Output/Models/ants_a_1.rds"))
cat("  -> saved ants_a_1.rds\n")

# ---- Model 2: full_mediation (RegTime only upstream) -----------------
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

cat("Fitting Model 2 (full_mediation)...\n")
ants_fit_a_s_2 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2 + ants_bf_rich_2 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_2,
  cores = 4, chains = 4, iter = 2000
)
saveRDS(ants_fit_a_s_2, here("Output/Models/ants_a_2.rds"))
cat("  -> saved ants_a_2.rds\n")

# ---- Model 3: direct (structure out of abundance & richness) ---------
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

cat("Fitting Model 3 (direct)...\n")
ants_fit_a_s_3 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_3 + ants_bf_rich_3 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_3,
  cores = 4, chains = 4, iter = 2000
)
saveRDS(ants_fit_a_s_3, here("Output/Models/ants_a_3.rds"))
cat("  -> saved ants_a_3.rds\n")

# ---- Model 4: structure_only (RegTime fully absent; intercept-only structure subs) ----
ants_bf_abun_4 <- bf(abundance  ~ MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_4 <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_4 <- c(
  prior(normal(0, 1),   class = Intercept, resp = MeanIndex1),
  prior(exponential(1), class = sigma,     resp = MeanIndex1),
  prior(normal(0, 1),   class = Intercept, resp = DeltaIndex1),
  prior(exponential(1), class = sigma,     resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,         resp = abundance),
  prior(normal(0, 1),   class = b,         resp = rrrichmn),
  prior(exponential(3), class = sigma,     resp = rrrichmn)
)

cat("Fitting Model 4 (structure_only)...\n")
ants_fit_a_s_4 <- brm(
  ants_bf_mean_int + ants_bf_delta_int + ants_bf_abun_4 + ants_bf_rich_4 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_4,
  cores = 4, chains = 4, iter = 2000
)
saveRDS(ants_fit_a_s_4, here("Output/Models/ants_a_4.rds"))
cat("  -> saved ants_a_4.rds\n")

# ======================================================================
# STAGE 1 SELECTION
# ======================================================================
cat("\nComputing Stage 1 LOO...\n")
ants_fit_a_s_1 <- add_criterion(ants_fit_a_s_1, "loo", moment_match = TRUE)
ants_fit_a_s_2 <- add_criterion(ants_fit_a_s_2, "loo", moment_match = TRUE)
ants_fit_a_s_3 <- add_criterion(ants_fit_a_s_3, "loo", moment_match = TRUE)
ants_fit_a_s_4 <- add_criterion(ants_fit_a_s_4, "loo", moment_match = TRUE)

nobs_s1 <- sapply(list(ants_fit_a_s_1, ants_fit_a_s_2, ants_fit_a_s_3, ants_fit_a_s_4), nobs)
cat("nobs check (Stage 1):", paste(nobs_s1, collapse = " "), "\n")
stopifnot(all(nobs_s1 == nobs_s1[1]))

cat("\n=== Stage 1 loo_compare ===\n")
s1_comp <- loo_compare(ants_fit_a_s_1, ants_fit_a_s_2, ants_fit_a_s_3, ants_fit_a_s_4)
print(s1_comp)

# Save Stage 1 LOO table
s1_df <- as.data.frame(s1_comp)
write.csv(s1_df, here("Output/model_selection/ants_a_stage1_loo.csv"))
cat("  -> saved ants_a_stage1_loo.csv\n")

# Winner identification (from reference script: Model 2 = full_mediation)
# Rule: decisive if elpd_diff > 2*se_diff over ALL others; else tie -> Model 2
# (simplest model retaining both structural pathways for Stage 2 decomposition).
s1_rows   <- rownames(s1_comp)            # ordered best -> worst
best_name <- s1_rows[1]
others_df <- as.data.frame(s1_comp)[s1_rows[-1], , drop = FALSE]
decisive  <- all(-others_df$elpd_diff > 2 * others_df$se_diff)

# Models with both structural pathways in response submodels: 1 & 2
both_paths <- c("ants_fit_a_s_1", "ants_fit_a_s_2")

if (decisive && best_name %in% both_paths) {
  winner_name   <- best_name
  winner_reason <- "decisively best and has both structural pathways"
} else if (!decisive || !best_name %in% both_paths) {
  winner_name   <- "ants_fit_a_s_2"
  winner_reason <- if (!decisive) {
    "tie (not all elpd_diff > 2*se_diff) -> simplest model with both structural pathways"
  } else {
    "decisive best lacks both pathways -> simplest model with both structural pathways"
  }
}

winner_num <- sub("ants_fit_a_s_", "", winner_name)
comp_df    <- as.data.frame(s1_comp)

# elpd_diff and se_diff for winner vs next competitor
winner_row_idx <- which(rownames(comp_df) == winner_name)
if (winner_row_idx == 1) {
  # Winner is the best; find smallest gap to any other model
  next_row       <- comp_df[s1_rows[2], ]
  vs_elpd_diff   <- next_row$elpd_diff    # negative
  vs_se_diff     <- next_row$se_diff
} else {
  # Winner is not row 1; its own elpd_diff vs best
  vs_elpd_diff   <- comp_df[winner_name, "elpd_diff"]
  vs_se_diff     <- comp_df[winner_name, "se_diff"]
}

winner_info <- data.frame(
  winner        = winner_name,
  winner_number = winner_num,
  reason        = winner_reason,
  elpd_diff_vs_next = round(vs_elpd_diff, 2),
  se_diff_vs_next   = round(vs_se_diff,   2)
)
write.csv(winner_info, here("Output/model_selection/ants_a_stage1_winner.csv"), row.names = FALSE)
cat("  -> saved ants_a_stage1_winner.csv\n")
cat("Stage 1 winner: Model", winner_num, "(", winner_reason, ")\n")

# ======================================================================
# STAGE 2 — pathway decomposition from Stage 1 winner (Model 2)
# Suffix convention: _2_5 and _2_6
# ======================================================================

# ---- Model 2_5: H1_only (mean -> abundance -> richness) --------------
# DeltaIndex1_s removed from BOTH abundance and richness
ants_bf_abun_2_5 <- bf(abundance  ~ MeanIndex1_s, family = poisson())
ants_bf_rich_2_5 <- bf(rr_rich_mn ~ abundance_s,  family = gaussian())

ants_priors_a_s_2_5 <- c(
  prior(normal(0, 1),   class = b,     resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1),   class = b,     resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

cat("Fitting Model 2_5 (H1_only)...\n")
ants_fit_a_s_2_5 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2_5 + ants_bf_rich_2_5 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_2_5,
  cores = 4, chains = 4, iter = 2000
)
saveRDS(ants_fit_a_s_2_5, here("Output/Models/ants_a_2_5.rds"))
cat("  -> saved ants_a_2_5.rds\n")

# ---- Model 2_6: H2_only (delta -> richness direct) -------------------
# MeanIndex1_s removed from BOTH abundance and richness;
# DeltaIndex1_s removed from abundance; abundance ~ 1 (intercept-only).
# abundance_s kept in richness (sampling control, not a hypothesis path).
ants_bf_abun_2_6 <- bf(abundance  ~ 1,                           family = poisson())
ants_bf_rich_2_6 <- bf(rr_rich_mn ~ DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_a_s_2_6 <- c(
  prior(normal(0, 1),   class = b,         resp = MeanIndex1),
  prior(exponential(1), class = sigma,     resp = MeanIndex1),
  prior(normal(0, 1),   class = b,         resp = DeltaIndex1),
  prior(exponential(1), class = sigma,     resp = DeltaIndex1),
  prior(normal(0, 1),   class = Intercept, resp = abundance),   # intercept-only poisson
  prior(normal(0, 1),   class = b,         resp = rrrichmn),
  prior(exponential(3), class = sigma,     resp = rrrichmn)
)

cat("Fitting Model 2_6 (H2_only)...\n")
ants_fit_a_s_2_6 <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2_6 + ants_bf_rich_2_6 + set_rescor(FALSE),
  data = data_all$ants, prior = ants_priors_a_s_2_6,
  cores = 4, chains = 4, iter = 2000
)
saveRDS(ants_fit_a_s_2_6, here("Output/Models/ants_a_2_6.rds"))
cat("  -> saved ants_a_2_6.rds\n")

# ======================================================================
# STAGE 2 SELECTION
# ======================================================================
cat("\nComputing Stage 2 LOO...\n")
ants_fit_a_s_2_5 <- add_criterion(ants_fit_a_s_2_5, "loo", moment_match = TRUE)
ants_fit_a_s_2_6 <- add_criterion(ants_fit_a_s_2_6, "loo", moment_match = TRUE)

nobs_s2 <- sapply(list(ants_fit_a_s_2, ants_fit_a_s_2_5, ants_fit_a_s_2_6), nobs)
cat("nobs check (Stage 2):", paste(nobs_s2, collapse = " "), "\n")
stopifnot(all(nobs_s2 == nobs_s2[1]))

cat("\n=== Stage 2 loo_compare (winner vs H1_only vs H2_only) ===\n")
s2_comp <- loo_compare(ants_fit_a_s_2, ants_fit_a_s_2_5, ants_fit_a_s_2_6)
print(s2_comp)

s2_df <- as.data.frame(s2_comp)
write.csv(s2_df, here("Output/model_selection/ants_a_stage2_loo.csv"))
cat("  -> saved ants_a_stage2_loo.csv\n")

# ---- Bayes R2 for Stage 1 winner (Model 2) ---------------------------
cat("\n=== Bayes R2: Stage 1 winner (Model 2) ===\n")
r2_winner <- bayes_R2(ants_fit_a_s_2)
print(r2_winner)
write.csv(as.data.frame(r2_winner), here("Output/model_selection/ants_a_bayes_r2.csv"))
cat("  -> saved ants_a_bayes_r2.csv\n")

# ---- Model summaries --------------------------------------------------
cat("\n=== Summary: Model 2 (full_mediation / Stage 1 winner) ===\n")
print(summary(ants_fit_a_s_2))

cat("\n=== Summary: Model 2_5 (H1_only) ===\n")
print(summary(ants_fit_a_s_2_5))

cat("\n=== Summary: Model 2_6 (H2_only) ===\n")
print(summary(ants_fit_a_s_2_6))

cat("\n=== DONE ===\n")
cat("Models saved to:    Output/Models/\n")
cat("Selection saved to: Output/model_selection/\n")
