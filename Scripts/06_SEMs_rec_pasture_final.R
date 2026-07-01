###############################################################
## 06_SEMs_rec_pasture_final.R                               ##
## Consolidated analysis record — rec pasture (no OG)        ##
## dataset_code "recP"  n=16 plots                           ##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  06_SEMs_rec_pasture.R                          ##
##   Pipeline:  06_sem_pipeline.R                            ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  06_SEMs_rec_pasture.R                          ##
##   Pipeline:  06_sem_pipeline_rr.R                         ##
##                                                            ##
## NOTES                                                      ##
##   • Models on disk — do NOT re-fit.                       ##
##   • readRDS() calls load Stage 1 winners from             ##
##     Output/Models_06/.                                     ##
##   • LOO tables from Output/model_selection_06/.           ##
##   • No Stage 2 in step 06 — Stage 1 selection only.       ##
##                                                            ##
## POWER CAVEAT (applies to ALL results in this script)      ##
##   n=16 is insufficient for decisive LOO selection.        ##
##   ALL 14 taxa in both sections are ties — no decisive     ##
##   winners anywhere. Results are power-limited consistency ##
##   checks against rec_combined (n=33), not structural      ##
##   findings. Interpret tie-rule winners as parsimony       ##
##   choices under thin data, not evidence of structure.     ##
##                                                            ##
## POWER-LIMITED TAXA (strongly provisional):                 ##
##   bact   n=9                                              ##
##   frogs  n=9                                              ##
##   ll_art n=8  [note split: M4 rr_rich_mn / M1 raw_rich;  ##
##               both are tie-rule artifacts at n=8,         ##
##               not a real richness-type difference]        ##
##   sdlngs n=9                                              ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/06_sem_pipeline.R"))
source(here("Scripts/06_sem_pipeline_rr.R"))

# ================================================================== #
# SECTION 0: Data construction                                        #
# Verbatim from 06_SEMs_rec_pasture.R                                #
# ================================================================== #

resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all_rt <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime   = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))

recP_treatments <- c("pasture regeneration early", "pasture regeneration late")

data_recP_raw <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data06, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
    left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
    filter(Treatment2 %in% recP_treatments)
}, resp_data, names(resp_data))

data_recP <- lapply(data_recP_raw, function(df) {
  df %>% mutate(
    R_RegTime_s        = scale(R_RegTime)[, 1],
    Rec_PMeanIndex1_s  = scale(Rec_PMeanIndex1)[, 1],
    Rec_PDeltaIndex1_s = scale(Rec_PDeltaIndex1)[, 1],
    abundance_s        = scale(abundance)[, 1]
  )
})

cat("data_recP n per taxon (sorted):\n")
print(sort(sapply(data_recP, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn, family = gaussian()
# Dataset code: "recP"   Predictors: Rec_PMeanIndex1_s / Rec_PDeltaIndex1_s
# ------------------------------------------------------------------

# ---- A1. Abundance families and shape priors ----
# From fresh diagnostics on rec_pasture (see 06_SEMs_rec_pasture.R header).
# ZINB: g_birds (9 zeros, 56.2%)
# NB (ZI-safety): dbtl (2 zeros), f_birds (1 zero), g_mmls (5-zero override to NB),
#                 noc_insc (1 zero), sdlngs (2 zeros)
# lognormal: bact

abun_families_A <- list(
  ants     = negbinomial(),
  bats     = negbinomial(),
  bact     = lognormal(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  f_birds  = negbinomial(),
  g_birds  = zero_inflated_negbinomial(),
  g_mmls   = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  noc_insc = negbinomial(),
  sdlngs   = negbinomial()
)

abun_shape_priors_A <- list(
  ants     = "gamma(2, 0.1600)",  # phi_all=12.5
  bats     = "gamma(2, 0.8696)",  # phi_all=2.3
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 0.6250)",  # phi_all=3.2
  dbtl     = "gamma(2, 3.3333)",  # phi_all=0.6  (NB, ZI-safety)
  sbtl     = "gamma(2, 1.0526)",  # phi_all=1.9
  frogs    = "gamma(2, 1.3333)",  # phi_all=1.5
  f_birds  = "gamma(2, 2.5000)",  # phi_all=0.8  (NB, ZI-safety)
  g_birds  = "gamma(2, 1.8182)",  # phi_nz=1.1   (ZINB)
  g_mmls   = "gamma(2, 2.0000)",  # phi_all=1.0  (NB, 5-zero override)
  ll_art   = "gamma(2, 2.8571)",  # phi_all=0.7
  moths    = "gamma(2, 2.0000)",  # phi_all=1.0
  noc_insc = "gamma(2, 0.4082)",  # phi_all=4.9  (NB, ZI-safety)
  sdlngs   = "gamma(2, 1.8182)"   # phi_all=1.1  (NB, ZI-safety)
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_rec_pasture.R
# All runs: cores=2, chains=4, iter=2000

# for (tx in names(abun_families_A)) {
#   run_sem_pipeline_06(
#     taxon_name   = tx,
#     dat          = data_recP[[tx]],
#     dataset_code = "recP",
#     abun_family  = abun_families_A[[tx]],
#     shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
#                      abun_shape_priors_A[[tx]]
#                    else "gamma(1, 1)",
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- A3. Stage 1 winners ----
# ALL 14 TAXA: tie (not all elpd_diff > 2*se_diff).
# No decisive winners anywhere in rec_pasture Section A.
# This is expected at n=16; the dataset lacks power for decisive LOO selection.
#
# Notable tie-rule outcomes:
#   bats M2: consistent with bats rec_combined M3 decisive.
#     M3 not decisive here (power too low), but M2 retains both structural
#     pathways — not a contradiction. RegTime-direct signal not detectable at n=16.
#   ll_art M4: n=8; tie-rule parsimony. Same as rec_combined.
#   bact/frogs/sdlngs M4: n=9; tie-rule parsimony. Strongly provisional.
#
# POWER-LIMITED — do not interpret as structural findings.

winners_A <- list(
  ants     = "2",   # tie -> M2
  bats     = "2",   # tie -> M2  (no M3 at n=16; consistent with rec_combined M3)
  bact     = "4",   # tie -> M4       [PROVISIONAL: sparse n=9]
  bees     = "2",   # tie -> M2
  dbtl     = "2",   # tie -> M2
  sbtl     = "2",   # tie -> M2
  frogs    = "4",   # tie -> M4       [PROVISIONAL: sparse n=9]
  f_birds  = "2",   # tie -> M2
  g_birds  = "4",   # tie -> M4
  g_mmls   = "2",   # tie -> M2
  ll_art   = "4",   # tie -> M4       [PROVISIONAL: sparse n=8]
  moths    = "2",   # tie -> M2
  noc_insc = "2",   # tie -> M2
  sdlngs   = "4"    # tie -> M4       [PROVISIONAL: sparse n=9]
)

fits_A_winner <- lapply(names(winners_A), function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_recP_", winners_A[[tx]], ".rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_recP"), basename(path)))
  readRDS(path)
})
names(fits_A_winner) <- names(winners_A)

loo_A_s1 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection_06/", tx, "_recP_stage1_loo.csv")))
})
names(loo_A_s1) <- names(winners_A)

cat("\n=== Section A: Stage 1 winners (rr_rich_mn, rec_pasture) ===\n")
cat("    [ALL TIES — power-limited at n=16; no structural inference possible]\n")
for (tx in names(winners_A)) {
  w <- read.csv(here(paste0("Output/model_selection_06/", tx, "_recP_stage1_winner.csv")))
  sparse_flag <- if (tx %in% c("bact","frogs","sdlngs"))
                   " [PROVISIONAL: sparse n=9]"
                 else if (tx == "ll_art")
                   " [PROVISIONAL: sparse n=8; power, not structure]"
                 else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
              tx, w$winner_number[1], w$reason[1], sparse_flag))
}


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #

# ---- B1. Abundance families: same as Section A ----
abun_families_B  <- abun_families_A
abun_shape_priors_B <- abun_shape_priors_A

# ---- B2. Richness families ----
# ZI threshold ≥6 zeros: g_birds (9 zeros) → ZIP
# All other ZI candidates: <6 zeros → NB/Poisson
# Poisson: bats (V/M=1.36, near-Poisson), frogs (V/M=1.41, near-Poisson)
# ZINB: f_birds (V/M_nz>1, 1 zero → ZI-safety → NB)
# g_mmls: NB (5-zero override to NB, consistent with abundance)

rich_families_B <- list(
  ants     = negbinomial(),
  bats     = poisson(),
  bact     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = poisson(),
  f_birds  = negbinomial(),
  g_birds  = zero_inflated_poisson(),
  g_mmls   = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  noc_insc = negbinomial(),
  sdlngs   = negbinomial()
)

rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.1600)",  # phi=12.5
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.3571)",  # phi=5.6
  bees     = "gamma(2, 0.1905)",  # phi=10.5
  dbtl     = "gamma(2, 0.5882)",  # phi=3.4
  sbtl     = "gamma(2, 0.2381)",  # phi=8.4
  frogs    = NULL,                # Poisson
  f_birds  = "gamma(2, 0.6667)",  # phi=3.0
  g_birds  = NULL,                # ZIP
  g_mmls   = "gamma(2, 1.5385)",  # phi=1.3  (NB, 5-zero override)
  ll_art   = "gamma(2, 0.4651)",  # phi=4.3
  moths    = "gamma(2, 0.5882)",  # phi=3.4
  noc_insc = "gamma(2, 0.5556)",  # phi=3.6
  sdlngs   = "gamma(2, 1.0526)"   # phi=1.9
)

# ---- B3. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_rec_pasture.R

# for (tx in names(abun_families_B)) {
#   run_sem_pipeline_rr_06(
#     taxon_name       = tx,
#     dat              = data_recP[[tx]],
#     dataset_code     = "recP",
#     abun_family      = abun_families_B[[tx]],
#     rich_family      = rich_families_B[[tx]],
#     abun_shape_prior = if (!is.null(abun_shape_priors_B[[tx]]))
#                          abun_shape_priors_B[[tx]]
#                        else "gamma(1, 1)",
#     rich_shape_prior = rich_shape_priors_B[[tx]],
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- B4. Stage 1 winners ----
# ALL 14 TAXA: tie. Same power caveat as Section A.
#
# Notable:
#   ll_art: M1 (tie) in Section B vs M4 (tie) in Section A.
#     This SPLIT is a tie-rule artifact, not a real richness-type difference.
#     At n=8, the tied model set shifts between richness types by chance.
#     Do not interpret as evidence that ll_art responds to RegTime only
#     for raw richness. Both winners are provisional.
#   bees: M2 in Section B (vs M2 in Section A) — consistent.
#   bact/frogs/sdlngs M4: same as Section A.

winners_B <- list(
  ants     = "2",   # tie -> M2
  bats     = "2",   # tie -> M2
  bact     = "4",   # tie -> M4       [PROVISIONAL: sparse n=9]
  bees     = "2",   # tie -> M2
  dbtl     = "2",   # tie -> M2
  sbtl     = "2",   # tie -> M2
  frogs    = "4",   # tie -> M4       [PROVISIONAL: sparse n=9]
  f_birds  = "2",   # tie -> M2
  g_birds  = "2",   # tie -> M2
  g_mmls   = "2",   # tie -> M2
  ll_art   = "1",   # tie -> M1       [PROVISIONAL: sparse n=8; TIE ARTIFACT — see note]
  moths    = "2",   # tie -> M2
  noc_insc = "2",   # tie -> M2
  sdlngs   = "4"    # tie -> M4       [PROVISIONAL: sparse n=9]
)

fits_B_winner <- lapply(names(winners_B), function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_recP_rr_", winners_B[[tx]], ".rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_recP_rr"), basename(path)))
  readRDS(path)
})
names(fits_B_winner) <- names(winners_B)

loo_B_s1 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection_06/", tx, "_recP_rr_stage1_loo.csv")))
})
names(loo_B_s1) <- names(winners_B)

cat("\n=== Section B: Stage 1 winners (raw_rich, rec_pasture) ===\n")
cat("    [ALL TIES — power-limited at n=16; no structural inference possible]\n")
for (tx in names(winners_B)) {
  w <- read.csv(here(paste0("Output/model_selection_06/", tx, "_recP_rr_stage1_winner.csv")))
  sparse_flag <- if (tx %in% c("bact","frogs","sdlngs"))
                   " [PROVISIONAL: sparse n=9]"
                 else if (tx == "ll_art")
                   " [PROVISIONAL: sparse n=8; tie artifact, not structural]"
                 else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
              tx, w$winner_number[1], w$reason[1], sparse_flag))
}

cat("\n=== 06_SEMs_rec_pasture_final.R complete ===\n")
