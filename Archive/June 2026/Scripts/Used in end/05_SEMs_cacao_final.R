###############################################################
## SEMs_cacao_final.R                                        ##
## Consolidated analysis record — cacao (dataset_code "c")  ##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  11_SEMs_cacao.R  — 13 taxa (noc_insc excluded) ##
##   Rerun:   13a_bact_cacao_rerun.R — bact                  ##
##            (conexão inválida in main run; all 6            ##
##             bact_c_*.rds files are from 13a rerun)        ##
##   Excluded: noc_insc — 13b_noc_insc_cacao.R; Windows      ##
##            AppControl blocked Stan DLL, M4 never fitted,  ##
##            no Stage 1 winner CSV exists.                  ##
##   Pipeline:  sem_pipeline.R                               ##
##   Rich family:  gaussian() throughout                     ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  17b_SEMs_cacao_rr.R  — 14 taxa (noc_insc incl) ##
##            (17b is the targeted rerun of 17_SEMs_cacao_rr ##
##             which crashed at noc_insc during sampling;    ##
##             all _c_rr_ files on disk are from 17b)        ##
##   Pipeline:  sem_pipeline_rr.R                            ##
##                                                            ##
## NOTES                                                      ##
##   • Models are on disk — do NOT re-fit.                   ##
##   • readRDS() calls below load the Stage 1 winner for     ##
##     each taxon; all Stage 1/2 files exist in              ##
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
# Identical for Sections A and B; verbatim from 17b_SEMs_cacao_rr.R.#
# Cacao filter: keep cacao treatments only; borrow R_RegTime from    #
# data_all (data_all built first, cacao subset built from it).       #
# Predictors: CMeanIndex1_s / CDeltaIndex1_s                         #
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

data_cacao <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, CMeanIndex1, CDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(Treatment2 %in% c("active cacao",
                              "cacao regeneration early",
                              "cacao regeneration late"))
}, resp_data, names(resp_data))

data_cacao <- lapply(data_cacao, function(df) {
  df %>% mutate(
    R_RegTime_s    = scale(R_RegTime)[, 1],
    CMeanIndex1_s  = scale(CMeanIndex1)[, 1],
    CDeltaIndex1_s = scale(CDeltaIndex1)[, 1],
    abundance_s    = scale(abundance)[, 1]
  )
})

cat("data_cacao taxa:", paste(sort(names(data_cacao)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n"); print(sort(sapply(data_cacao, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn ~ ..., family = gaussian()
# Richness priors (all taxa): normal(0,1) on b; exponential(3) on sigma
# Dataset code: "c"   Predictors: CMeanIndex1_s / CDeltaIndex1_s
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
# All families from 11_SEMs_cacao.R confirmed family list.
# NB: ants, bats, bees, dbtl, sbtl, frogs, ll_art, moths
# lognormal: bact
# ZINB: f_birds, g_birds, g_mmls
# NB (not ZINB): sdlngs  -- 0 zeros in cacao -> ZI-safety override
#
# noc_insc EXCLUDED from Section A:
#   13b_noc_insc_cacao.R attempted two workarounds for Windows AppControl
#   blocking the Stan DLL in the TMP directory; both failed. M4 was never
#   fitted; no Stage 1 winner CSV exists for noc_insc_c.

taxa_A <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art",
            "moths","bact","f_birds","g_birds","g_mmls","sdlngs")

abun_families_A <- list(
  ants    = negbinomial(),
  bats    = negbinomial(),
  bees    = negbinomial(),
  dbtl    = negbinomial(),
  sbtl    = negbinomial(),
  frogs   = negbinomial(),
  ll_art  = negbinomial(),
  moths   = negbinomial(),
  bact    = lognormal(),
  f_birds = zero_inflated_negbinomial(),
  g_birds = zero_inflated_negbinomial(),
  g_mmls  = zero_inflated_negbinomial(),
  sdlngs  = negbinomial()                 # 0 zeros in cacao: ZI-safety -> NB
)

# Abundance shape priors (NULL = no shape parameter for this family)
# Values extracted from saved winner models (_c_<winner>.rds for each taxon).
# 11_SEMs_cacao.R Section 2: NB taxa use all-obs V/M; ZINB use non-zero V/M.
# bact: lognormal abundance — no NB shape (sigma ~ exponential(1) used instead).
abun_shape_priors_A <- list(
  ants    = "gamma(2, 0.0600)", # V/M=33.37  phi=33.340  att1 OK
  bats    = "gamma(2, 0.8244)", # V/M=3.432  phi=2.430   att1 OK
  bees    = "gamma(2, 1.3055)", # V/M=5.330  phi=1.532   att1 OK
  dbtl    = "gamma(2, 1.4440)", # V/M=2.385  phi=1.385   att1 OK
  sbtl    = "gamma(2, 2.4010)", # V/M=21.720 phi=0.833   att1 OK
  frogs   = "gamma(2, 0.4718)", # V/M=5.237  phi=4.237   att1 OK
  ll_art  = "gamma(2, 2.0161)", # V/M=33.170 phi=0.993   att1 OK
  moths   = "gamma(2, 2.0942)", # V/M=39.880 phi=0.955   att1 OK
  bact    = NULL,               # lognormal — no shape
  f_birds = "gamma(2, 0.7791)", # V/M nz=2.558  phi=2.568  att1 OK
  g_birds = "gamma(2, 1.5480)", # V/M nz=4.292  phi=1.293  att1 OK
  g_mmls  = "gamma(2, 3.4014)", # V/M nz=14.600 phi=0.588  att1 OK
  sdlngs  = "gamma(2, 0.8602)"  # V/M=3.327  phi=2.327   att1 OK  [NB: 0 zeros]
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 11_SEMs_cacao.R  (13 taxa; noc_insc excluded as above)
# Rerun:  13a_bact_cacao_rerun.R  (bact — conexão inválida in main run)
#         All 6 bact_c_*.rds files on disk are from 13a_bact_cacao_rerun.R.
#         NOTE: 13a script header states "Stage 1 winner already confirmed: M1"
#         (reflecting an earlier crashed run's estimate); the Stage 1 winner CSV
#         on disk (bact_c_stage1_winner.csv) records winner=M2. The CSV is the
#         ground truth — bact_c rr_rich_mn winner is M2.
# All runs: cores=2, chains=4, iter=2000.

# for (tx in taxa_A) {
#   run_sem_pipeline(
#     taxon_name   = tx,
#     dat          = data_cacao[[tx]],
#     dataset_code = "c",
#     abun_family  = abun_families_A[[tx]],
#     shape_prior  = abun_shape_priors_A[[tx]],  # NULL for bact
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }
# # bact re-run via 13a_bact_cacao_rerun.R (conexão inválida in main run)

# ---- A3. Load Stage 1 winner models ----
# Winners from Output/model_selection/<taxon>_c_stage1_winner.csv
#
# Most taxa: M2 (tie -> full_mediation, both structural pathways)
# EXCEPTIONS:
#   bees    = M1  tie -> partial        [data_all rr_rich_mn also M1; pasture = M2]
#   dbtl    = M3  decisive (all |elpd_diff| > 2*se_diff; elpd_diff_vs_next = -2.91)
#   ll_art  = M4  tie -> structure_only (top=M2; M4 simplest in both_paths c("4","2","1"))
#
# NOTE on bees rr_rich_mn: data_all=M1, pasture=M2, cacao=M1.
#   No consistent pattern across datasets; each is a tie with different tie resolution.

winners_A <- list(
  ants    = "2",  # tie -> M2
  bats    = "2",  # tie -> M2
  bees    = "1",  # tie -> M1       *** rr_rich_mn: data_all=M1, pasture=M2, cacao=M1 ***
  dbtl    = "3",  # decisive -> M3  *** only M3 winner in any dataset (rr_rich_mn) ***
  sbtl    = "2",  # tie -> M2
  frogs   = "2",  # tie -> M2
  ll_art  = "4",  # tie -> M4       (top=M2; M4 simplest with both structural pathways)
  moths   = "2",  # tie -> M2
  bact    = "2",  # tie -> M2       [13a_bact_cacao_rerun.R; CSV = M2]
  f_birds = "2",  # tie -> M2
  g_birds = "2",  # tie -> M2
  g_mmls  = "2",  # tie -> M2
  sdlngs  = "2"   # tie -> M2
)

fits_A_winner <- lapply(taxa_A, function(tx) {
  path <- here(paste0("Output/Models/", tx, "_c_", winners_A[[tx]], ".rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_c"), basename(path)))
  readRDS(path)
})
names(fits_A_winner) <- taxa_A

# ---- A4. Model selection tables ----

loo_A_s1 <- lapply(taxa_A, function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_c_stage1_loo.csv")))
})
names(loo_A_s1) <- taxa_A

loo_A_s2 <- lapply(taxa_A, function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_c_stage2_loo.csv")))
})
names(loo_A_s2) <- taxa_A

cat("\n=== Section A: Stage 1 winners (rr_rich_mn, cacao) ===\n")
for (tx in taxa_A) {
  w      <- read.csv(here(paste0("Output/model_selection/", tx, "_c_stage1_winner.csv")))
  rerun  <- if (tx == "bact") "  [RERUN: 13a_bact_cacao_rerun.R]" else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
              tx, w$winner_number[1], w$reason[1], rerun))
}


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Response: raw_rich ~ ..., per-taxon non-Gaussian family
# Dataset code: "c"   Predictors: CMeanIndex1_s / CDeltaIndex1_s
#
# Model structures: identical to Section A except rich submodel uses
# raw_rich (not rr_rich_mn) and the family is NB / Poisson / ZIP / ZINB.
#
# Pipeline: sem_pipeline_rr.R  (Stage 2 H1/H2 definitions analogous to A)
# ------------------------------------------------------------------

taxa_B <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art",
            "moths","bact","noc_insc","f_birds","g_birds","g_mmls","sdlngs")

# ---- B1. Abundance families and shape priors ----
# Same abundance families as Section A plus noc_insc (NB).
# noc_insc: integer count; 1 zero in cacao -> ZI-safety -> NB abundance.
# sdlngs: NB (0 zeros in cacao, same ZI-safety override as Section A).
# Shape priors from 17b_SEMs_cacao_rr.R Section 2 (diagnostic-verified,
# independent V/M computation; may differ from Section A by up to ±0.0002).

abun_families_B <- list(
  ants     = negbinomial(),
  bats     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  bact     = lognormal(),
  noc_insc = negbinomial(),              # 1 zero: ZI-safety -> NB
  f_birds  = zero_inflated_negbinomial(),
  g_birds  = zero_inflated_negbinomial(),
  g_mmls   = zero_inflated_negbinomial(),
  sdlngs   = negbinomial()              # 0 zeros: ZI-safety -> NB
)

abun_shape_priors_B <- list(
  ants     = "gamma(2, 0.0599)", # diagnostic-verified att1 OK
  bats     = "gamma(2, 0.8244)", # diagnostic-verified att1 OK
  bees     = "gamma(2, 1.3057)", # diagnostic-verified att1 OK
  dbtl     = "gamma(2, 1.4439)", # diagnostic-verified att1 OK
  sbtl     = "gamma(2, 2.4018)", # diagnostic-verified att1 OK
  frogs    = "gamma(2, 0.4718)", # diagnostic-verified att1 OK
  ll_art   = "gamma(2, 2.0167)", # diagnostic-verified att1 OK
  moths    = "gamma(2, 2.0941)", # diagnostic-verified att1 OK
  bact     = NULL,               # lognormal — no shape
  noc_insc = "gamma(2, 0.3015)", # diagnostic-verified att1 OK
  f_birds  = "gamma(2, 0.7792)", # diagnostic-verified att1 OK  [ZINB: nz V/M]
  g_birds  = "gamma(2, 1.5476)", # diagnostic-verified att1 OK  [ZINB: nz V/M]
  g_mmls   = "gamma(2, 3.4030)", # diagnostic-verified att1 OK  [ZINB: nz V/M]
  sdlngs   = "gamma(2, 0.8603)"  # diagnostic-verified att1 OK  [NB: 0 zeros]
)

# ---- B2. Richness families ----
# Historical defaults from 17_SEMs_cacao_rr.R / 17b_SEMs_cacao_rr.R.
# ZI-safety overrides applied where cacao has 0 or 1 zeros in raw_rich:
#   sdlngs: historical ZINB -> NB  (0 zeros in cacao raw_rich)
# All other ZI taxa retained sufficient zeros (f_birds: ZINB; g_birds, g_mmls: ZIP).
# noc_insc: NB (integer count, 1 zero -> ZI-safety; no hurdle_lognormal in raw_rich).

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
  noc_insc = negbinomial(),
  f_birds  = zero_inflated_negbinomial(),
  g_birds  = zero_inflated_poisson(),
  g_mmls   = zero_inflated_poisson(),
  sdlngs   = negbinomial()               # DEVIATION: historical ZINB -> NB (0 zeros)
)

# ---- B3. Richness shape priors ----
# From 17b_SEMs_cacao_rr.R Section 3 (mixed provenance — see notes).
# 6 diagnostic-verified (completed before crash in original 17_SEMs_cacao_rr.R);
# 3 analytically-computed from V/M formula only (noc_insc, sdlngs, f_birds);
#   analytic formula: phi = mean/(V/M - 1); prior = gamma(2, 2/phi).
#   f_birds: non-zero raw_rich values used (ZINB).
# Fallback if shape ESS < 100 or Rhat > 1.05 in pipeline fits: gamma(2, 2).
# Poisson / ZIP taxa: NULL (no NB shape parameter).

rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.0599)", # diagnostic-verified  Rhat=1.008 ESS=451
  bats     = NULL,               # Poisson — no shape
  bees     = "gamma(2, 0.0994)", # diagnostic-verified  Rhat=1.011 ESS=397
  dbtl     = NULL,               # Poisson — no shape
  sbtl     = "gamma(2, 0.4360)", # diagnostic-verified  Rhat=0.998 ESS=440
  frogs    = NULL,               # Poisson — no shape
  ll_art   = "gamma(2, 0.9886)", # diagnostic-verified  Rhat=1.002 ESS=312
  moths    = "gamma(2, 1.0702)", # diagnostic-verified  Rhat=1.003 ESS=427
  bact     = "gamma(2, 0.7254)", # diagnostic-verified  Rhat=1.001 ESS=286
  noc_insc = "gamma(2, 0.2402)", # ANALYTIC-ONLY: phi=8.325 V/M=55.77 n=23
  f_birds  = "gamma(2, 0.2262)", # ANALYTIC-ONLY: phi=8.840 nz-V/M=1.765 (ZINB)
  g_birds  = NULL,               # ZIP — no shape
  g_mmls   = NULL,               # ZIP — no shape
  sdlngs   = "gamma(2, 0.4884)"  # ANALYTIC-ONLY: phi=4.095 V/M=3.686  [NB: 0 zeros]
)

# ---- B4. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 17b_SEMs_cacao_rr.R (all 14 taxa incl. noc_insc).
# 17b is a targeted rerun: 17_SEMs_cacao_rr.R crashed at noc_insc during
# sampling (Windows sleep kill); Sections 2-3 priors were already completed
# and are hardcoded in 17b. All _c_rr_ files on disk are from 17b.
# All runs: cores=2, chains=4, iter=2000.

# for (tx in taxa_B) {
#   run_sem_pipeline_rr(
#     taxon_name       = tx,
#     dat              = data_cacao[[tx]],
#     dataset_code     = "c",
#     abun_family      = abun_families_B[[tx]],
#     rich_family      = rich_families_B[[tx]],
#     abun_shape_prior = abun_shape_priors_B[[tx]],
#     rich_shape_prior = rich_shape_priors_B[[tx]],
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- B5. Load Stage 1 winner models ----
# Winners from Output/model_selection/<taxon>_c_rr_stage1_winner.csv
#
# Most taxa: M2 (tie -> full_mediation, both structural pathways)
# EXCEPTIONS:
#   ants  = M3  decisive (all |elpd_diff| > 2*se_diff; elpd_diff_vs_next = -1.83)
#   bact  = M3  decisive (elpd_diff_vs_next = -2.64)
#   bees  = M1  tie -> partial
#
# NOTE on bees raw_rich: M1 consistent across data_all, pasture, and cacao.
# NOTE on ants raw_rich: M3 in cacao (decisive); M2 in data_all and pasture.
# NOTE on bact raw_rich: M3 in cacao (decisive); M2 in data_all and pasture.

winners_B <- list(
  ants     = "3",  # decisive -> M3  *** cacao-specific; data_all=M2, pasture=M2 ***
  bats     = "2",  # tie -> M2
  bees     = "1",  # tie -> M1       *** M1 consistent across data_all, pasture, cacao ***
  dbtl     = "2",  # tie -> M2
  sbtl     = "2",  # tie -> M2
  frogs    = "2",  # tie -> M2
  ll_art   = "2",  # tie -> M2
  moths    = "2",  # tie -> M2
  bact     = "3",  # decisive -> M3  *** cacao-specific; data_all=M2, pasture=M2 ***
  noc_insc = "2",  # tie -> M2
  f_birds  = "2",  # tie -> M2
  g_birds  = "2",  # tie -> M2
  g_mmls   = "2",  # tie -> M2
  sdlngs   = "2"   # tie -> M2
)

fits_B_winner <- lapply(taxa_B, function(tx) {
  path <- here(paste0("Output/Models/", tx, "_c_rr_", winners_B[[tx]], ".rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_c_rr"), basename(path)))
  readRDS(path)
})
names(fits_B_winner) <- taxa_B

# ---- B6. Model selection tables ----

loo_B_s1 <- lapply(taxa_B, function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_c_rr_stage1_loo.csv")))
})
names(loo_B_s1) <- taxa_B

loo_B_s2 <- lapply(taxa_B, function(tx) {
  read.csv(here(paste0("Output/model_selection/", tx, "_c_rr_stage2_loo.csv")))
})
names(loo_B_s2) <- taxa_B

cat("\n=== Section B: Stage 1 winners (raw_rich, cacao) ===\n")
for (tx in taxa_B) {
  w <- read.csv(here(paste0("Output/model_selection/", tx, "_c_rr_stage1_winner.csv")))
  cat(sprintf("  %-12s  winner=M%s  reason: %s\n",
              tx, w$winner_number[1], w$reason[1]))
}

cat("\n=== SEMs_cacao_final.R: loaded successfully ===\n")
