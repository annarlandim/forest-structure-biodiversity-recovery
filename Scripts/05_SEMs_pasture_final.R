###############################################################
## SEMs_pasture_final.R                                      ##
## Consolidated analysis record — pasture (dataset_code "p")##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  10_SEMs_pasture.R  — all 14 taxa               ##
##   Rerun:   10b_sdlngs_pasture_rerun.R — sdlngs            ##
##            (Stage 2 crashed with conexão inválida in main ##
##             run; all 6 sdlngs_p_*.rds from rerun)        ##
##   Pipeline:  sem_pipeline.R                               ##
##   Rich family:  gaussian() throughout                     ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  16_SEMs_pasture_rr.R  — 13 taxa                ##
##   Rerun:   15e_bees_pasture_rr.R  — bees                  ##
##            (conexão inválida at Model 1 Stage 1 in main   ##
##             run; all 6 bees_p_rr_*.rds from rerun)       ##
##   Pipeline:  sem_pipeline_rr.R                            ##
##                                                            ##
## NOTES                                                      ##
##   • Models are on disk — do NOT re-fit.                   ##
##   • readRDS() calls below load the Stage 1 winner for     ##
##     each taxon; all 6 Stage 1/2 files exist in            ##
##     Output/Models/.                                       ##
##   • LOO tables are read live from                         ##
##     Output/model_selection/.                              ##
##   • Commented-out run_sem_pipeline*() blocks document     ##
##     exactly what was fitted.                              ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

# Source pipeline helpers (needed for family / prior objects if re-inspecting)
source(here("Scripts/05_sem_pipeline.R"))
source(here("Scripts/05_sem_pipeline_rr.R"))

# ================================================================== #
# SECTION 0: Data construction                                        #
# Identical for Sections A and B; verbatim from source scripts.      #
# Pasture filter: remove cacao treatments; borrow R_RegTime from     #
# data_all (data_all built first, pasture subset built from it).     #
# Predictors: PMeanIndex1_s / PDeltaIndex1_s                         #
# ================================================================== #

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

data_pasture <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active cacao",
                               "cacao regeneration early",
                               "cacao regeneration late"))
}, resp_data, names(resp_data))

data_pasture <- lapply(data_pasture, function(df) {
  df %>% mutate(
    R_RegTime_s    = scale(R_RegTime)[, 1],
    PMeanIndex1_s  = scale(PMeanIndex1)[, 1],
    PDeltaIndex1_s = scale(PDeltaIndex1)[, 1],
    abundance_s    = scale(abundance)[, 1]
  )
})

cat("data_pasture taxa:", paste(sort(names(data_pasture)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n"); print(sort(sapply(data_pasture, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn ~ ..., family = gaussian()
# Richness priors (all taxa): normal(0,1) on b; exponential(3) on sigma
# Dataset code: "p"   Predictors: PMeanIndex1_s / PDeltaIndex1_s
#
# Model structures (sem_pipeline.R):
#   M1  partial        abundance ~ R_RegTime_s + mean_s + delta_s
#                      rr_rich_mn ~ R_RegTime_s + mean_s + delta_s + abundance_s
#   M2  full_mediation abundance ~ mean_s + delta_s
#                      rr_rich_mn ~ mean_s + delta_s + abundance_s
#   M3  direct         abundance ~ R_RegTime_s
#                      rr_rich_mn ~ R_RegTime_s + abundance_s
#   M4  structure_only abundance ~ mean_s + delta_s  (upstream subs: ~1)
#                      rr_rich_mn ~ mean_s + delta_s + abundance_s
#   Stage 2 H1_only (_5): abundance ~ mean_s ; rr_rich_mn ~ abundance_s
#   Stage 2 H2_only (_6): abundance ~ 1     ; rr_rich_mn ~ delta_s + abundance_s
# ------------------------------------------------------------------

# ---- A1. Abundance families and shape priors ----
# All families from 10_SEMs_pasture.R confirmed family list (header).
# NB: ants, bats, bees, dbtl, sbtl, frogs, ll_art, moths
# lognormal: bact
# ZINB: f_birds, g_birds, g_mmls, sdlngs
# hurdle_lognormal: noc_insc

abun_families_A <- list(
  ants     = negbinomial(),
  bats     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  bact     = lognormal(),
  f_birds  = zero_inflated_negbinomial(),
  g_birds  = zero_inflated_negbinomial(),
  g_mmls   = zero_inflated_negbinomial(),
  sdlngs   = zero_inflated_negbinomial(),
  noc_insc = hurdle_lognormal()
)

# Abundance shape priors (NULL = no shape parameter for this family)
# Values extracted from saved winner models (_p_2.rds for each taxon).
# 10_SEMs_pasture.R Section 2: NB taxa use all-obs V/M; ZINB use non-zero V/M.
# All 12 NB/ZINB taxa settled at attempt 1 (Rhat OK, ESS OK).
abun_shape_priors_A <- list(
  ants     = "gamma(2, 0.0927)", # V/M=2.110  phi=21.582  att1 OK
  bats     = "gamma(2, 1.0040)", # V/M=20.299 phi=1.992   att1 OK
  bees     = "gamma(2, 0.7313)", # V/M=86.832 phi=2.735   att1 OK
  dbtl     = "gamma(2, 2.2883)", # V/M=14.930 phi=0.874   att1 OK
  sbtl     = "gamma(2, 2.0768)", # V/M=191.22 phi=0.963   att1 OK
  frogs    = "gamma(2, 0.7055)", # V/M=10.385 phi=2.835   att1 OK
  ll_art   = "gamma(2, 5.3763)", # V/M=341.15 phi=0.372   att1 OK
  moths    = "gamma(2, 1.0438)", # V/M=111.91 phi=1.916   att1 OK
  bact     = NULL,               # lognormal — no shape
  f_birds  = "gamma(2, 2.3121)", # V/M nz=34.551 phi=0.865 att1 OK
  g_birds  = "gamma(2, 1.1744)", # V/M nz=2.990  phi=1.703 att1 OK
  g_mmls   = "gamma(2, 1.7953)", # V/M nz=11.266 phi=1.114 att1 OK
  sdlngs   = "gamma(2, 0.9695)", # V/M nz=49.020 phi=2.063 att1 OK
  noc_insc = NULL                # hurdle_lognormal — no shape
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 10_SEMs_pasture.R  (all 14 taxa)
# Rerun:  10b_sdlngs_pasture_rerun.R (sdlngs — Stage 2 conexão inválida in main run)
#         sdlngs winner (M2) was confirmed from Stage 1 before crash; rerun fit all 6 models.
#         All sdlngs_p_*.rds on disk are from 10b_sdlngs_pasture_rerun.R.
# All runs: cores=4, chains=4, iter=2000 (10_); cores=4, chains=4, iter=2000 (10b_)

# for (tx in names(abun_families_A)) {
#   run_sem_pipeline(
#     taxon_name   = tx,
#     dat          = data_pasture[[tx]],
#     dataset_code = "p",
#     abun_family  = abun_families_A[[tx]],
#     shape_prior  = abun_shape_priors_A[[tx]],  # NULL for bact / noc_insc
#     cores = 4L, chains = 4L, iter = 2000L
#   )
# }
# # sdlngs re-run via 10b_sdlngs_pasture_rerun.R (Stage 2 conexão inválida)

# ---- A3. Load Stage 1 winner models ----
# Winners from Output/model_selection/<taxon>_p_stage1_winner.csv
# All 14 taxa: winner = M2 (tie -> full_mediation, both structural pathways)
# NOTE: bees = M2 here (pasture rr_rich_mn), which DIFFERS from data_all rr_rich_mn (M1).
#       Cross-dataset consistency for bees rr_rich_mn: data_all=M1, pasture=M2.

winners_A <- list(
  ants     = "2",  # tie -> M2
  bats     = "2",  # tie -> M2
  bees     = "2",  # tie -> M2  *** NB: data_all rr_rich_mn winner = M1 ***
  dbtl     = "2",  # tie -> M2
  sbtl     = "2",  # tie -> M2
  frogs    = "2",  # tie -> M2
  ll_art   = "2",  # tie -> M2
  moths    = "2",  # tie -> M2
  bact     = "2",  # tie -> M2
  f_birds  = "2",  # tie -> M2
  g_birds  = "2",  # tie -> M2
  g_mmls   = "2",  # tie -> M2
  sdlngs   = "2",  # tie -> M2  [10b_sdlngs_pasture_rerun.R]
  noc_insc = "2"   # tie -> M2
)

fits_A_winner <- lapply(names(winners_A), function(tx) {
  path <- here(paste0("Output/Models/", tx, "_p_", winners_A[[tx]], ".rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_p"), basename(path)))
  readRDS(path)
})
names(fits_A_winner) <- names(winners_A)

# ---- A4. Model selection tables ----

loo_A_s1 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_p_stage1_loo.csv")))
})
names(loo_A_s1) <- names(winners_A)

loo_A_s2 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_p_stage2_loo.csv")))
})
names(loo_A_s2) <- names(winners_A)

cat("\n=== Section A: Stage 1 winners (rr_rich_mn, pasture) ===\n")
for (tx in names(winners_A)) {
  w <- read.csv(here(paste0("Output/model_selection/", tx, "_p_stage1_winner.csv")))
  cat(sprintf("  %-12s  winner=M%s  reason: %s\n",
              tx, w$winner_number[1], w$reason[1]))
}


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Response: raw_rich ~ ..., per-taxon non-Gaussian family
# Dataset code: "p"   Predictors: PMeanIndex1_s / PDeltaIndex1_s
#
# Model structures: identical to Section A except rich submodel uses
# raw_rich (not rr_rich_mn) and the family is NB / Poisson / ZIP / ZINB.
#
# Pipeline: sem_pipeline_rr.R  (Stage 2 H1/H2 definitions analogous to A)
# ------------------------------------------------------------------

# ---- B1. Abundance families and shape priors ----
# Same abundance families as Section A (from 16_SEMs_pasture_rr.R / 15e_bees_pasture_rr.R).
# Shape priors re-derived independently in 16_SEMs_pasture_rr.R Section 2
# (same method as Section A but separate R session; values differ by up to ±0.001).
# bees abun prior: hardcoded in 15e_bees_pasture_rr.R from 16_pasture_rr.log Section 2.

abun_families_B <- abun_families_A   # identical

abun_shape_priors_B <- list(
  ants     = "gamma(2, 0.0927)", # V/M=2.110  phi=21.582  att1 OK
  bats     = "gamma(2, 1.0042)", # V/M=20.299 phi=1.992   att1 OK
  bees     = "gamma(2, 0.7312)", # V/M=86.832 phi=2.735   att1 OK  [hardcoded 15e]
  dbtl     = "gamma(2, 2.2874)", # V/M=14.930 phi=0.874   att1 OK
  sbtl     = "gamma(2, 2.0771)", # V/M=191.22 phi=0.963   att1 OK
  frogs    = "gamma(2, 0.7054)", # V/M=10.385 phi=2.835   att1 OK
  ll_art   = "gamma(2, 5.3768)", # V/M=341.15 phi=0.372   att1 OK
  moths    = "gamma(2, 1.0440)", # V/M=111.91 phi=1.916   att1 OK
  bact     = NULL,               # lognormal — no shape
  f_birds  = "gamma(2, 2.3115)", # V/M nz=34.551 phi=0.865 att1 OK
  g_birds  = "gamma(2, 1.1746)", # V/M nz=2.990  phi=1.703 att1 OK
  g_mmls   = "gamma(2, 1.7958)", # V/M nz=11.266 phi=1.114 att1 OK
  sdlngs   = "gamma(2, 0.9695)", # V/M nz=49.020 phi=2.063 att1 OK
  noc_insc = NULL                # hurdle_lognormal — no shape
)

# ---- B2. Richness families ----
# Historical defaults (user-specified in 16_SEMs_pasture_rr.R).
# No ZI-safety overrides for pasture (all ZI taxa retained sufficient zeros).
# NB: ants, bees, sbtl, ll_art, moths, bact, f_birds (ZINB), sdlngs (ZINB), noc_insc
# Poisson: bats, dbtl, frogs
# ZINB: f_birds, sdlngs
# ZIP: g_birds, g_mmls

rich_families_B <- list(
  ants     = negbinomial(),
  bats     = poisson(),
  bees     = negbinomial(),
  dbtl     = poisson(),
  sbtl     = negbinomial(),
  frogs    = poisson(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  bact     = negbinomial(),
  f_birds  = zero_inflated_negbinomial(),
  g_birds  = zero_inflated_poisson(),
  g_mmls   = zero_inflated_poisson(),
  sdlngs   = zero_inflated_negbinomial(),
  noc_insc = negbinomial()
)

# ---- B3. Richness shape priors ----
# Settled from V/M diagnostics in 16_SEMs_pasture_rr.R Section 3.
# bees rich prior: hardcoded in 15e_bees_pasture_rr.R from 16_pasture_rr.log Section 3.
# Poisson / ZIP taxa: no NB shape parameter (NULL).

rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.0927)", # V/M=2.110  phi=21.582  att1 OK
  bats     = NULL,               # Poisson — no shape
  bees     = "gamma(2, 0.0828)", # V/M=2.222  phi=24.155  att1 OK  [hardcoded 15e]
  dbtl     = NULL,               # Poisson — no shape
  sbtl     = "gamma(2, 0.3774)", # V/M=2.108  phi=5.299   att1 OK
  frogs    = NULL,               # Poisson — no shape
  ll_art   = "gamma(2, 0.5357)", # V/M=8.880  phi=3.734   att1 OK
  moths    = "gamma(2, 0.3403)", # V/M=10.097 phi=5.877   att1 OK
  bact     = "gamma(2, 0.3649)", # V/M=905.47 phi=5.481   att1 OK
  f_birds  = "gamma(2, 0.5329)", # V/M nz=2.365 phi=3.753 att1 OK
  g_birds  = NULL,               # ZIP — no shape
  g_mmls   = NULL,               # ZIP — no shape
  sdlngs   = "gamma(2, 0.3233)", # V/M nz=3.485 phi=6.187 att1 OK
  noc_insc = "gamma(2, 0.3272)"  # V/M=77.685 phi=6.112   att1 OK
)

# ---- B4. Fitting (completed — COMMENTED OUT; models on disk) ----
# 13 taxa from 16_SEMs_pasture_rr.R; bees from 15e_bees_pasture_rr.R.
# All runs: cores=2, chains=4, iter=2000.
#
# NOTE on bees (15e_bees_pasture_rr.R):
#   Original 16_SEMs_pasture_rr.R crashed at bees Model 1 Stage 1 with
#   "conexão inválida" (R parallel worker drop — not a fit failure).
#   All 6 bees_p_rr_*.rds files on disk are from 15e_bees_pasture_rr.R.

# for (tx in names(abun_families_B)) {
#   run_sem_pipeline_rr(
#     taxon_name       = tx,
#     dat              = data_pasture[[tx]],
#     dataset_code     = "p",
#     abun_family      = abun_families_B[[tx]],
#     rich_family      = rich_families_B[[tx]],
#     abun_shape_prior = abun_shape_priors_B[[tx]],
#     rich_shape_prior = rich_shape_priors_B[[tx]],
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }
# # bees re-run via 15e_bees_pasture_rr.R (conexão inválida at Model 1 Stage 1)

# ---- B5. Load Stage 1 winner models ----
# All taxa: winner = M2 (tie -> full_mediation, both structural pathways)
# EXCEPTION: bees = M1 (tie -> partial)
#   [bees raw_rich winner = M1 consistent across data_all and pasture]

winners_B <- list(
  ants     = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  bats     = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  bees     = "1",  # tie -> M1     [15e_bees_pasture_rr.R]  *** M1 consistent data_all+pasture ***
  dbtl     = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  sbtl     = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  frogs    = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  ll_art   = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  moths    = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  bact     = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  f_birds  = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  g_birds  = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  g_mmls   = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  sdlngs   = "2",  # tie -> M2     [16_SEMs_pasture_rr.R]
  noc_insc = "2"   # tie -> M2     [16_SEMs_pasture_rr.R]
)

fits_B_winner <- lapply(names(winners_B), function(tx) {
  path <- here(paste0("Output/Models/", tx, "_p_rr_", winners_B[[tx]], ".rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_p_rr"), basename(path)))
  readRDS(path)
})
names(fits_B_winner) <- names(winners_B)

# ---- B6. Model selection tables ----

loo_B_s1 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_p_rr_stage1_loo.csv")))
})
names(loo_B_s1) <- names(winners_B)

loo_B_s2 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_p_rr_stage2_loo.csv")))
})
names(loo_B_s2) <- names(winners_B)

cat("\n=== Section B: Stage 1 winners (raw_rich, pasture) ===\n")
for (tx in names(winners_B)) {
  w     <- read.csv(here(paste0("Output/model_selection/", tx, "_p_rr_stage1_winner.csv")))
  rerun <- if (tx == "bees") "  [RERUN: 15e_bees_pasture_rr.R]" else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
              tx, w$winner_number[1], w$reason[1], rerun))
}

cat("\n=== SEMs_pasture_final.R: loaded successfully ===\n")

###############################################################
## CONTINUATION of 05_SEMs_data_pasture_final.R  (v2 — all models)
##
## For data_pasture, for every taxon, reports the FOUR main models
## (M1-M4), not just the winner:
##   - summary()    for each of M1-M4            (from the fits)
##   - loo_compare  the 4-model table            (saved CC output)
##   - bayes_R2     for each of M1-M4            (computed per fit)
##
## Why bayes_R2 is recomputed: the Claude Code pipeline only saved
## bayes_R2(winner_fit) to <tx>_*_bayes_r2.csv, so the saved files
## hold the winner only. Since all four fits are loaded here for the
## summaries anyway, R2 is taken from each fit. The LOO table IS the
## saved 4-model comparison, so it is read from disk (not recomputed).
##
## Stage 2 (_5/_6) is ignored. Nothing is refit.
## Memory-safe: one fit in memory at a time, then rm() + gc().
##
## Run standalone (after the models exist) or append to the main
## script — it reads everything from disk and needs only:
##   library(brms); library(here)   and the project working dir.
##
## File-name conventions (from the two pipelines):
##   Section A  rr_rich_mn (rarefied) -> <tx>_a_<m>.rds
##              loo: <tx>_a_stage1_loo.csv  win: <tx>_a_stage1_winner.csv
##   Section B  raw_rich              -> <tx>_a_rr_<m>.rds
##              loo: <tx>_a_rr_stage1_loo.csv  win: <tx>_a_rr_stage1_winner.csv
###############################################################


ms   <- here("Output/model_selection")
mods <- here("Output/Models")
dir.create(ms, showWarnings = FALSE, recursive = TRUE)

taxa_all <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
              "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")

# ------------------------------------------------------------------ #
# Helpers                                                             #
# ------------------------------------------------------------------ #

# robust winner-number reader from a saved *_stage1_winner.csv
read_winner <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  w <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(w)) return(NA_character_)
  for (cand in c("winner_number", "winner_num", "winner")) {
    if (cand %in% names(w)) {
      v  <- as.character(w[[cand]][1])
      vn <- suppressWarnings(as.numeric(v))
      if (!is.na(vn)) return(as.character(as.integer(vn)))
      hit <- regmatches(v, regexpr("[0-9]+$", v))   # e.g. "bats_a_2" -> "2"
      if (length(hit)) return(hit)
    }
  }
  NA_character_
}

# print a saved loo_compare table (the 4-model Stage-1 comparison)
print_loo <- function(path, label) {
  cat("\n-- loo_compare (saved Claude Code output): ", label, " --\n", sep = "")
  if (file.exists(path)) {
    print(read.csv(path, stringsAsFactors = FALSE), row.names = FALSE)
  } else {
    cat("  [ ", basename(path), " not found ]\n", sep = "")
  }
}

# tidy bayes_R2 -> long data.frame (one row per response)
tidy_r2 <- function(fit, tx, section, m, winner_int) {
  r2 <- tryCatch(bayes_R2(fit), error = function(e) NULL)
  if (is.null(r2)) return(NULL)
  df <- as.data.frame(r2)
  data.frame(
    taxon        = tx,
    section      = section,
    model        = paste0("M", m),
    is_winner    = !is.na(winner_int) && m == winner_int,
    response     = rownames(df),
    R2_estimate  = round(df[["Estimate"]],  4),
    R2_est_error = round(df[["Est.Error"]], 4),
    R2_Q2.5      = round(df[["Q2.5"]],  4),
    R2_Q97.5     = round(df[["Q97.5"]], 4),
    stringsAsFactors = FALSE, row.names = NULL
  )
}

# one section: per taxon, load M1-M4, print summary + R2, collect R2 rows
run_section <- function(section_label, model_infix, loo_suffix, win_suffix) {
  cat("\n\n##############################################################\n")
  cat("##  ALL-MODELS REPORT — data_all — ", section_label, "\n", sep = "")
  cat("##############################################################\n")
  
  r2_rows <- list()
  for (tx in taxa_all) {
    winner     <- read_winner(file.path(ms, paste0(tx, win_suffix)))
    winner_int <- suppressWarnings(as.integer(winner))
    
    cat("\n================ ", tx, " | ", section_label,
        " | winner = ", ifelse(is.na(winner), "?", paste0("M", winner)),
        " ================\n", sep = "")
    
    print_loo(file.path(ms, paste0(tx, loo_suffix)), paste(tx, section_label))
    
    for (m in 1:4) {
      f <- file.path(mods, paste0(tx, "_", model_infix, m, ".rds"))
      if (!file.exists(f)) {
        cat("\n  [ M", m, ": file missing — ", basename(f), " ]\n", sep = "")
        next
      }
      fit <- readRDS(f)
      
      cat("\n----- ", tx, " | ", section_label, " | Model M", m,
          if (!is.na(winner_int) && m == winner_int) "  (winner)" else "",
          " -----\n", sep = "")
      print(summary(fit))
      
      r2 <- tidy_r2(fit, tx, section_label, m, winner_int)
      if (!is.null(r2)) {
        cat("\n  bayes_R2 (M", m, "):\n", sep = "")
        print(r2[, c("response", "R2_estimate", "R2_Q2.5", "R2_Q97.5")],
              row.names = FALSE)
        r2_rows[[length(r2_rows) + 1]] <- r2
      }
      
      rm(fit); gc()
    }
  }
  if (length(r2_rows)) do.call(rbind, r2_rows) else NULL
}

# ================================================================== #
# Section A — rr_rich_mn (rarefied)   files: <tx>_p_<m>.rds           #
# ================================================================== #
r2_A <- run_section("rr_rich_mn", "p_", "_p_stage1_loo.csv", "_p_stage1_winner.csv")

# ================================================================== #
# Section B — raw_rich                files: <tx>_p_rr_<m>.rds        #
# ================================================================== #
r2_B <- run_section("raw_rich", "p_rr_", "_o_rr_stage1_loo.csv", "_p_rr_stage1_winner.csv")

# ================================================================== #
# Combined R2 tables                                                  #
# ================================================================== #
r2_pasture <- rbind(r2_A, r2_B)

cat("\n\n=========== bayes_R2 — ALL models, Pasture taxa (long, all responses) ===========\n")
print(r2_pasture, row.names = FALSE)

compact <- r2_pasture[grepl("rich|abund", r2_pasture$response, ignore.case = TRUE),
                  c("taxon", "section", "model", "is_winner", "response", "R2_estimate")]
cat("\n=========== compact: richness & abundance R2 per model ===========\n")
print(compact, row.names = FALSE)

# write.csv(r2_all,
# here("Output/model_selection/data_pasture_allmodels_bayes_r2.csv"),
# row.names = FALSE)
cat("\nWritten: ",
    here("Output/model_selection/data_pasture_allmodels_bayes_r2.csv"), "\n", sep = "")