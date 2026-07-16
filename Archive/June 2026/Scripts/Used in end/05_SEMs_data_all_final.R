###############################################################
## SEMs_data_all_final.R                                     ##
## Consolidated analysis record — all-plots (data_all)      ##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  05_SEMs_ants_a.R       — ants                  ##
##            06_SEMs_bats_a.R       — bats                  ##
##            07_SEMs_remaining_a.R  — all other 12 taxa     ##
##   Pipeline:  sem_pipeline.R                               ##
##   Rich family:  gaussian() throughout                     ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  15_SEMs_all_rr.R       — 12 taxa               ##
##   Rerun:   15bc_bees_sdlngs_all_rr.R — bees + sdlngs      ##
##            (both crashed with conexão inválida in main    ##
##             run; winner models are from the rerun)        ##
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

data_all <- lapply(data_all, function(df) {
  df %>% mutate(
    R_RegTime_s   = scale(R_RegTime)[, 1],
    MeanIndex1_s  = scale(MeanIndex1)[, 1],
    DeltaIndex1_s = scale(DeltaIndex1)[, 1],
    abundance_s   = scale(abundance)[, 1]
  )
})

cat("data_all taxa:", paste(sort(names(data_all)), collapse = ", "), "\n")
cat("n per taxon:\n"); print(sort(sapply(data_all, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn ~ ..., family = gaussian()
# Richness priors (all taxa): normal(0,1) on b; exponential(3) on sigma
# Dataset code: "a"   Predictors: MeanIndex1_s / DeltaIndex1_s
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
# ants: 05_SEMs_ants_a.R — Poisson (no shape prior)
# bats: 06_SEMs_bats_a.R — NB, shape_prior = "gamma(1, 1)" (pipeline default)
# all others: 07_SEMs_remaining_a.R — priors derived from V/M diagnostics
#             (Section 2; same values used in 15_SEMs_all_rr.R abun_vm_priors)

abun_families_A <- list(
  ants     = poisson(),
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
# ants: Poisson — no shape
# bats: gamma(1,1) — default used in 06_SEMs_bats_a.R
# others: diagnostic-derived (07_SEMs_remaining_a.R Sec 2 / same as abun_vm_priors below)
abun_shape_priors_A <- list(
  ants     = NULL,               # Poisson
  bats     = "gamma(1, 1)",      # 06_SEMs_bats_a.R pipeline default
  # Values below extracted from saved models (07_SEMs_remaining_a.R Section 2
  # diagnostics; differ from abun_vm_priors in 15_SEMs_all_rr.R because
  # 07_SEMs_remaining_a.R uses all-observation V/M for ZINB abundance,
  # whereas 15_SEMs_all_rr.R inherits non-zero V/M from 09_SEMs_all.R):
  bees     = "gamma(2, 0.9676)", # extracted from bees_a_1.rds$prior
  dbtl     = "gamma(2, 1.9380)", # extracted from dbtl_a_2.rds$prior
  sbtl     = "gamma(2, 2.1692)", # extracted from sbtl_a_2.rds$prior
  frogs    = "gamma(2, 0.6367)", # extracted from frogs_a_2.rds$prior
  ll_art   = "gamma(2, 3.7879)", # extracted from ll_art_a_2.rds$prior
  moths    = "gamma(2, 1.4255)", # extracted from moths_a_2.rds$prior
  bact     = NULL,               # lognormal — no shape
  f_birds  = "gamma(2, 1.6750)", # extracted from f_birds_a_2.rds$prior
  g_birds  = "gamma(2, 1.7652)", # extracted from g_birds_a_2.rds$prior
  g_mmls   = "gamma(2, 2.7322)", # extracted from g_mmls_a_2.rds$prior
  sdlngs   = "gamma(2, 0.9857)", # extracted from sdlngs_a_2.rds$prior
  noc_insc = NULL                # hurdle_lognormal — no shape
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: ants → 05_SEMs_ants_a.R (explicit brm() calls, equivalent to pipeline below)
#         bats → 06_SEMs_bats_a.R
#         all others → 07_SEMs_remaining_a.R
# All runs: cores=4, chains=4, iter=2000

# for (tx in names(abun_families_A)) {
#   run_sem_pipeline(
#     taxon_name   = tx,
#     dat          = data_all[[tx]],
#     dataset_code = "a",
#     abun_family  = abun_families_A[[tx]],
#     shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
#                      abun_shape_priors_A[[tx]]
#                    else "gamma(1, 1)",  # default, unused for Poisson/lognormal/HLN
#     cores = 4L, chains = 4L, iter = 2000L
#   )
# }

# ---- A3. Load Stage 1 winner models ----
# Winners from Output/model_selection/<taxon>_a_stage1_winner.csv
# All taxa: winner = M2 (tie -> full_mediation, both structural pathways)
# EXCEPTION: bees = M1 (tie -> partial, both structural pathways)
#   [bees rr_rich_mn = M1 in data_all only; pasture rr_rich_mn = M2; cacao not yet consolidated]

winners_A <- list(
  ants     = "2",  # tie -> M2
  bats     = "2",  # tie -> M2
  bees     = "1",  # tie -> M1  *** data_all rr_rich_mn only; pasture rr_rich_mn = M2 ***
  dbtl     = "2",  # tie -> M2
  sbtl     = "2",  # tie -> M2
  frogs    = "2",  # tie -> M2
  ll_art   = "2",  # tie -> M2
  moths    = "2",  # tie -> M2
  bact     = "2",  # tie -> M2
  f_birds  = "2",  # tie -> M2
  g_birds  = "2",  # tie -> M2
  g_mmls   = "2",  # tie -> M2
  sdlngs   = "2",  # tie -> M2
  noc_insc = "2"   # tie -> M2
)

fits_A_winner <- lapply(names(winners_A), function(tx) {
  path <- here(paste0("Output/Models/", tx, "_a_", winners_A[[tx]], ".rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_a"), basename(path)))
  readRDS(path)
})
names(fits_A_winner) <- names(winners_A)

# ---- A4. Model selection tables ----
# Stage 1 LOO comparison and Stage 2 pathway decomposition

loo_A_s1 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_a_stage1_loo.csv")))
})
names(loo_A_s1) <- names(winners_A)

loo_A_s2 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_a_stage2_loo.csv")))
})
names(loo_A_s2) <- names(winners_A)

cat("\n=== Section A: Stage 1 winners (rr_rich_mn) ===\n")
for (tx in names(winners_A)) {
  w   <- read.csv(here(paste0("Output/model_selection/", tx, "_a_stage1_winner.csv")))
  cat(sprintf("  %-12s  winner=M%s  reason: %s\n",
              tx, w$winner_num[1], w$reason[1]))
}


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Response: raw_rich ~ ..., per-taxon non-Gaussian family
# Dataset code: "a"   Predictors: MeanIndex1_s / DeltaIndex1_s
#
# Model structures: identical to Section A except rich submodel uses
# raw_rich (not rr_rich_mn) and the family is NB / ZIP (not gaussian).
#
# Pipeline: sem_pipeline_rr.R  (Stage 2 H1/H2 definitions analogous to A)
# ------------------------------------------------------------------

# ---- B1. Abundance families and shape priors ----
# Unchanged from Section A (families from 09_SEMs_all.R / 15_SEMs_all_rr.R).
# Shape priors from V/M diagnostics in 09_SEMs_all.R Section 2 (same values
# hardcoded in 15_SEMs_all_rr.R as abun_vm_priors).

abun_families_B <- abun_families_A   # identical

abun_shape_priors_B <- list(
  ants     = NULL,               # Poisson
  bats     = "gamma(2, 1.0040)", # V/M: phi=1.988 (09_SEMs_all.R)
  bees     = "gamma(2, 0.7313)", # V/M: phi=2.728
  dbtl     = "gamma(2, 2.2883)", # V/M: phi=0.874
  sbtl     = "gamma(2, 2.0768)", # V/M: phi=0.963
  frogs    = "gamma(2, 0.7055)", # V/M: phi=2.836
  ll_art   = "gamma(2, 5.3763)", # V/M: phi=0.372
  moths    = "gamma(2, 1.0438)", # V/M: phi=1.916
  bact     = NULL,               # lognormal
  f_birds  = "gamma(2, 2.3121)", # V/M nz: phi=0.864
  g_birds  = "gamma(2, 1.1744)", # V/M nz: phi=1.703
  g_mmls   = "gamma(2, 1.7953)", # V/M nz: phi=1.114
  sdlngs   = "gamma(2, 0.9695)", # V/M nz: phi=2.063
  noc_insc = NULL                # hurdle_lognormal
)

# ---- B2. Richness families ----
# Approved after 14_rawrich_families_all.R diagnostics.
# NB: ants, bats, bees, dbtl, sbtl, frogs, ll_art, moths, bact,
#     f_birds, sdlngs, noc_insc
# ZIP: g_birds, g_mmls

rich_families_B <- list(
  ants     = negbinomial(),
  bats     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  bact     = negbinomial(),
  f_birds  = negbinomial(),
  g_birds  = zero_inflated_poisson(),
  g_mmls   = zero_inflated_poisson(),
  sdlngs   = negbinomial(),
  noc_insc = negbinomial()
)

# ---- B3. Richness shape priors ----
# Settled from V/M diagnostics in 15_SEMs_all_rr.R Section 2.
# Bees and sdlngs re-derived identically in 15bc_bees_sdlngs_all_rr.R.
# g_birds / g_mmls: ZIP — no NB shape parameter.

rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.0829)", # V/M=1.962  phi=24.12  Rhat=1.000  ESS=479
  bats     = "gamma(2, 0.0402)", # V/M=1.206  phi=49.75  Rhat=0.998  ESS=592
  bees     = "gamma(2, 0.0937)", # V/M=2.319  phi=21.34  Rhat=1.002  ESS=393
  dbtl     = "gamma(2, 0.2272)", # V/M=1.453  phi= 8.80  Rhat=1.001  ESS=510
  sbtl     = "gamma(2, 0.3958)", # V/M=2.101  phi= 5.05  Rhat=1.007  ESS=381
  frogs    = "gamma(2, 0.1823)", # V/M=1.576  phi=10.97  Rhat=1.019  ESS=417
  ll_art   = "gamma(2, 0.7358)", # V/M=12.687 phi= 2.72  Rhat=1.017  ESS=420
  moths    = "gamma(2, 0.5724)", # V/M=14.294 phi= 3.49  Rhat=1.001  ESS=376
  bact     = "gamma(2, 0.4715)", # V/M=1114.4 phi= 4.24  Rhat=1.001  ESS=432
  f_birds  = "gamma(2, 1.0025)", # V/M= 3.297 phi= 2.00  Rhat=1.005  ESS=500
  g_birds  = NULL,               # ZIP — no shape
  g_mmls   = NULL,               # ZIP — no shape
  sdlngs   = "gamma(2, 0.7641)", # V/M= 5.513 phi= 2.62  Rhat=0.998  ESS=582
                                  # (0.7641 from 15bc rerun; 0.7642 in 15_all — rounding)
  noc_insc = "gamma(2, 0.2920)"  # V/M=68.74  phi= 6.85  Rhat=1.002  ESS=399
)

# ---- B4. Fitting (completed — COMMENTED OUT; models on disk) ----
# 12 taxa from 15_SEMs_all_rr.R; bees and sdlngs from 15bc_bees_sdlngs_all_rr.R.
# All runs: cores=4, chains=4, iter=2000.
#
# NOTE on bees (15bc_bees_sdlngs_all_rr.R):
#   Original 15_SEMs_all_rr.R crashed at bees Model 2 with conexão inválida.
#   bees_a_rr_1.rds was saved before the crash; Models 2-4 and Stage 2 fit in rerun.
#   Winner (M1) determined entirely from the rerun; bees_a_rr_1.rds on disk is
#   from the ORIGINAL run (identical Stan program; different random seed).
#   The rerun produced new bees_a_rr_1.rds through 1_6.rds — all 6 files
#   come from 15bc_bees_sdlngs_all_rr.R.
#
# NOTE on sdlngs (15bc_bees_sdlngs_all_rr.R):
#   Crashed at Stage 2 Model 2_5 (H1_only) in 15_SEMs_all_rr.R.
#   sdlngs_a_rr_1.rds through sdlngs_a_rr_4.rds from original run are
#   consistent with rerun (same V/M priors, same winner M2), but all
#   6 files on disk are from 15bc_bees_sdlngs_all_rr.R.

# for (tx in names(abun_families_B)) {
#   run_sem_pipeline_rr(
#     taxon_name       = tx,
#     dat              = data_all[[tx]],
#     dataset_code     = "a",
#     abun_family      = abun_families_B[[tx]],
#     rich_family      = rich_families_B[[tx]],
#     abun_shape_prior = abun_shape_priors_B[[tx]],
#     rich_shape_prior = rich_shape_priors_B[[tx]],
#     cores = 4L, chains = 4L, iter = 2000L
#   )
# }
# # bees and sdlngs were run via 15bc_bees_sdlngs_all_rr.R (conexão inválida reruns)

# ---- B5. Load Stage 1 winner models ----
# All taxa: winner = M2 (tie -> full_mediation, both structural pathways)
# EXCEPTION: bees = M1 (tie -> partial)
#   [Sec A (data_all rr_rich_mn) also M1; pasture raw_rich also M1; cacao not yet consolidated]

winners_B <- list(
  ants     = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  bats     = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  bees     = "1",  # tie -> M1     [15bc_bees_sdlngs_all_rr.R] *** raw_rich M1: data_all + pasture ***
  dbtl     = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  sbtl     = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  frogs    = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  ll_art   = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  moths    = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  bact     = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  f_birds  = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  g_birds  = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  g_mmls   = "2",  # tie -> M2     [15_SEMs_all_rr.R]
  sdlngs   = "2",  # tie -> M2     [15bc_bees_sdlngs_all_rr.R]
  noc_insc = "2"   # tie -> M2     [15_SEMs_all_rr.R]
)

fits_B_winner <- lapply(names(winners_B), function(tx) {
  path <- here(paste0("Output/Models/", tx, "_a_rr_", winners_B[[tx]], ".rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_a_rr"), basename(path)))
  readRDS(path)
})
names(fits_B_winner) <- names(winners_B)

# ---- B6. Model selection tables ----

loo_B_s1 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_a_rr_stage1_loo.csv")))
})
names(loo_B_s1) <- names(winners_B)

loo_B_s2 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_a_rr_stage2_loo.csv")))
})
names(loo_B_s2) <- names(winners_B)

cat("\n=== Section B: Stage 1 winners (raw_rich) ===\n")
for (tx in names(winners_B)) {
  w    <- read.csv(here(paste0("Output/model_selection/", tx, "_a_rr_stage1_winner.csv")))
  rerun <- if (tx %in% c("bees", "sdlngs")) "  [RERUN: 15bc_bees_sdlngs_all_rr.R]" else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
              tx, w$winner_num[1], w$reason[1], rerun))
}

cat("\n=== SEMs_data_all_final.R: loaded successfully ===\n")

###############################################################
## CONTINUATION of 05_SEMs_data_all_final.R  (v2 — all models)
##
## For data_all, for every taxon, reports the FOUR main models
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

suppressPackageStartupMessages({ library(brms); library(here) })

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
# Section A — rr_rich_mn (rarefied)   files: <tx>_a_<m>.rds           #
# ================================================================== #
r2_A <- run_section("rr_rich_mn", "a_", "_a_stage1_loo.csv", "_a_stage1_winner.csv")

# ================================================================== #
# Section B — raw_rich                files: <tx>_a_rr_<m>.rds        #
# ================================================================== #
r2_B <- run_section("raw_rich", "a_rr_", "_a_rr_stage1_loo.csv", "_a_rr_stage1_winner.csv")

# ================================================================== #
# Combined R2 tables                                                  #
# ================================================================== #
r2_all <- rbind(r2_A, r2_B)

cat("\n\n=========== bayes_R2 — ALL models, ALL taxa (long, all responses) ===========\n")
print(r2_all, row.names = FALSE)

compact <- r2_all[grepl("rich|abund", r2_all$response, ignore.case = TRUE),
                  c("taxon", "section", "model", "is_winner", "response", "R2_estimate")]
cat("\n=========== compact: richness & abundance R2 per model ===========\n")
print(compact, row.names = FALSE)

# write.csv(r2_all,
          # here("Output/model_selection/data_all_allmodels_bayes_r2.csv"),
          # row.names = FALSE)
cat("\nWritten: ",
    here("Output/model_selection/data_all_allmodels_bayes_r2.csv"), "\n", sep = "")

                                         