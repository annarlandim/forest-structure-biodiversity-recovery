###############################################################
## 06_SEMs_rec_cacao_final.R                                 ##
## Consolidated analysis record — rec cacao (no OG)          ##
## dataset_code "recC"  n=17 plots                           ##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  06_SEMs_rec_cacao.R                            ##
##   Pipeline:  06_sem_pipeline.R                            ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  06_SEMs_rec_cacao.R                            ##
##   Pipeline:  06_sem_pipeline_rr.R                         ##
##                                                            ##
## NOTES                                                      ##
##   • Models on disk — do NOT re-fit.                       ##
##   • readRDS() calls load Stage 1 winners from             ##
##     Output/Models_06/.                                     ##
##   • LOO tables from Output/model_selection_06/.           ##
##   • No Stage 2 in step 06 — Stage 1 selection only.       ##
##                                                            ##
## SUBSTANTIVE FINDING                                        ##
##   ants (Section B, raw_rich): M3 DECISIVE                  ##
##     RegTime predicts ant raw richness directly in          ##
##     rec_cacao, bypassing structural predictors. LOO ratios:##
##     M3 vs M2: 2.077/0.774 = 2.68×;                        ##
##     M3 vs M1: 3.771/0.960 = 3.93×;                        ##
##     M3 vs M4: 7.811/3.429 = 2.28×. All clear 2×.         ##
##     Dataset-specific: M2 tie in rec_combined and rec_P.    ##
##     The cacao regeneration gradient may drive a more       ##
##     direct RegTime-richness signal for ants than in        ##
##     mixed or pasture regeneration contexts.                ##
##                                                            ##
##   ALL OTHER TAXA (both sections): tie-rule winners.        ##
##   Do not interpret as structural findings.                 ##
##                                                            ##
## POWER-LIMITED TAXA (strongly provisional):                 ##
##   bact   n=9                                              ##
##   frogs  n=9                                              ##
##   ll_art n=8  [M4 both sections; power, not structure]    ##
##   sdlngs n=9                                              ##
##                                                            ##
## REC_P POWER CAVEAT (carry forward):                        ##
##   rec_C is similarly power-limited at n=17.               ##
##   Tie-rule winners in Section A reflect parsimony under   ##
##   thin data. The ants M3 decisive finding in Section B    ##
##   is the exception that validates the selection framework.##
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
# Verbatim from 06_SEMs_rec_cacao.R                                  #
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

recC_treatments <- c("cacao regeneration early", "cacao regeneration late")

data_recC_raw <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data06, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
    left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
    filter(Treatment2 %in% recC_treatments)
}, resp_data, names(resp_data))

data_recC <- lapply(data_recC_raw, function(df) {
  df %>% mutate(
    R_RegTime_s        = scale(R_RegTime)[, 1],
    Rec_CMeanIndex1_s  = scale(Rec_CMeanIndex1)[, 1],
    Rec_CDeltaIndex1_s = scale(Rec_CDeltaIndex1)[, 1],
    abundance_s        = scale(abundance)[, 1]
  )
})

cat("data_recC n per taxon (sorted):\n")
print(sort(sapply(data_recC, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn, family = gaussian()
# Dataset code: "recC"   Predictors: Rec_CMeanIndex1_s / Rec_CDeltaIndex1_s
# ------------------------------------------------------------------

# ---- A1. Abundance families and shape priors ----
# From fresh diagnostics on rec_cacao (see 06_SEMs_rec_cacao.R header).
# ZINB: g_birds (11 zeros, 64.7%)
# NB (ZI-safety): sbtl (1 zero), f_birds (1 zero), g_mmls (2 zeros)
# Poisson for abundance: none (all overdispersed in cacao)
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
  ants     = "gamma(2, 0.0277)",  # phi_all=72.2
  bats     = "gamma(2, 0.7692)",  # phi_all=2.6
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 1.2500)",  # phi_all=1.6
  dbtl     = "gamma(2, 0.9524)",  # phi_all=2.1
  sbtl     = "gamma(2, 1.6667)",  # phi_all=1.2  (NB, ZI-safety)
  frogs    = "gamma(2, 0.1802)",  # phi_all=11.1
  f_birds  = "gamma(2, 0.9524)",  # phi_all=2.1  (NB, ZI-safety)
  g_birds  = "gamma(2, 2.5000)",  # phi_nz=0.8   (ZINB)
  g_mmls   = "gamma(2, 4.0000)",  # phi_all=0.5  (NB, 2-zero ZI-safety)
  ll_art   = "gamma(2, 2.5000)",  # phi_all=0.8
  moths    = "gamma(2, 2.2222)",  # phi_all=0.9
  noc_insc = "gamma(2, 0.3279)",  # phi_all=6.1  (NB, ZI-safety)
  sdlngs   = "gamma(2, 0.2632)"   # phi_all=7.6
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_rec_cacao.R
# All runs: cores=2, chains=4, iter=2000

# for (tx in names(abun_families_A)) {
#   run_sem_pipeline_06(
#     taxon_name   = tx,
#     dat          = data_recC[[tx]],
#     dataset_code = "recC",
#     abun_family  = abun_families_A[[tx]],
#     shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
#                      abun_shape_priors_A[[tx]]
#                    else "gamma(1, 1)",
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- A3. Stage 1 winners ----
# ALL 14 TAXA: tie. No decisive winners in Section A.
# Power-limited at n=17; consistent with rec_P pattern.
#
# Notable: bats M2 — consistent across rec_combined (M3 decisive), rec_P (M2 tie),
#   and rec_C (M2 tie). RegTime-direct signal for bats detectable only at n=33.
# ll_art M4: n=8; tie-rule parsimony. Same as all other rec datasets.

winners_A <- list(
  ants     = "4",   # tie -> M4
  bats     = "2",   # tie -> M2  (consistent with rec_combined M3 direction)
  bact     = "1",   # tie -> M1       [PROVISIONAL: sparse n=9]
  bees     = "1",   # tie -> M1
  dbtl     = "4",   # tie -> M4
  sbtl     = "2",   # tie -> M2
  frogs    = "4",   # tie -> M4       [PROVISIONAL: sparse n=9]
  f_birds  = "2",   # tie -> M2
  g_birds  = "4",   # tie -> M4
  g_mmls   = "2",   # tie -> M2
  ll_art   = "4",   # tie -> M4       [PROVISIONAL: sparse n=8; power, not structure]
  moths    = "4",   # tie -> M4
  noc_insc = "4",   # tie -> M4
  sdlngs   = "2"    # tie -> M2       [PROVISIONAL: sparse n=9]
)

fits_A_winner <- lapply(names(winners_A), function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_recC_", winners_A[[tx]], ".rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_recC"), basename(path)))
  readRDS(path)
})
names(fits_A_winner) <- names(winners_A)

loo_A_s1 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection_06/", tx, "_recC_stage1_loo.csv")))
})
names(loo_A_s1) <- names(winners_A)

cat("\n=== Section A: Stage 1 winners (rr_rich_mn, rec_cacao) ===\n")
cat("    [ALL TIES — power-limited at n=17]\n")
for (tx in names(winners_A)) {
  w <- read.csv(here(paste0("Output/model_selection_06/", tx, "_recC_stage1_winner.csv")))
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
# ZI threshold ≥6 zeros: g_birds (11 zeros) → ZIP
# Poisson: bats (V/M=0.71, underdispersed), dbtl (V/M=0.68), frogs (V/M=0.61)
# g_mmls: NB (2 zeros, ZI-safety); f_birds: NB (1 zero, ZI-safety)

rich_families_B <- list(
  ants     = negbinomial(),
  bats     = poisson(),
  bact     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = poisson(),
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
  ants     = "gamma(2, 0.0277)",  # phi=72.2
  bats     = NULL,                # Poisson (underdispersed V/M=0.71)
  bact     = "gamma(2, 0.8333)",  # phi=2.4
  bees     = "gamma(2, 0.1227)",  # phi=16.3
  dbtl     = NULL,                # Poisson (underdispersed V/M=0.68)
  sbtl     = "gamma(2, 0.3030)",  # phi=6.6
  frogs    = NULL,                # Poisson (underdispersed V/M=0.61)
  f_birds  = "gamma(2, 0.2667)",  # phi=7.5
  g_birds  = NULL,                # ZIP
  g_mmls   = "gamma(2, 0.0556)",  # phi=36.0  (NB, near-Poisson V/M=1.08)
  ll_art   = "gamma(2, 1.2500)",  # phi=1.6
  moths    = "gamma(2, 1.3333)",  # phi=1.5
  noc_insc = "gamma(2, 0.3125)",  # phi=6.4
  sdlngs   = "gamma(2, 0.0725)"   # phi=27.6
)

# ---- B3. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_rec_cacao.R

# for (tx in names(abun_families_B)) {
#   run_sem_pipeline_rr_06(
#     taxon_name       = tx,
#     dat              = data_recC[[tx]],
#     dataset_code     = "recC",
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
# ants: M3 DECISIVE — the only substantive finding in rec_cacao.
#   LOO ratios (verified): M3 vs M2 = 2.68×; M3 vs M1 = 3.93×; M3 vs M4 = 2.28×.
#   RegTime-direct signal for ant raw richness in the cacao regeneration gradient.
#   Not detected in rec_combined raw_rich (M2 tie) or rec_P raw_rich (M2 tie).
#   This may reflect a cacao-specific interaction: the structural gradient
#   (MeanIndex1/DeltaIndex1) is less informative for ants in cacao contexts,
#   with time since abandonment as the dominant predictor.
#
# All other taxa: ties.
# ll_art M4: same tie-rule parsimony as Section A. Both sections consistent at n=8.

winners_B <- list(
  ants     = "3",   # DECISIVE -> M3  *** SUBSTANTIVE FINDING ***
  bats     = "2",   # tie -> M2
  bact     = "1",   # tie -> M1       [PROVISIONAL: sparse n=9]
  bees     = "2",   # tie -> M2
  dbtl     = "4",   # tie -> M4
  sbtl     = "2",   # tie -> M2
  frogs    = "2",   # tie -> M2       [PROVISIONAL: sparse n=9]
  f_birds  = "2",   # tie -> M2
  g_birds  = "4",   # tie -> M4
  g_mmls   = "2",   # tie -> M2
  ll_art   = "4",   # tie -> M4       [PROVISIONAL: sparse n=8; power, not structure]
  moths    = "4",   # tie -> M4
  noc_insc = "4",   # tie -> M4
  sdlngs   = "2"    # tie -> M2       [PROVISIONAL: sparse n=9]
)

fits_B_winner <- lapply(names(winners_B), function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_recC_rr_", winners_B[[tx]], ".rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_recC_rr"), basename(path)))
  readRDS(path)
})
names(fits_B_winner) <- names(winners_B)

loo_B_s1 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection_06/", tx, "_recC_rr_stage1_loo.csv")))
})
names(loo_B_s1) <- names(winners_B)

cat("\n=== Section B: Stage 1 winners (raw_rich, rec_cacao) ===\n")
for (tx in names(winners_B)) {
  w <- read.csv(here(paste0("Output/model_selection_06/", tx, "_recC_rr_stage1_winner.csv")))
  decisive_flag <- if (w$reason[1] == "decisively best") " *** DECISIVE ***" else ""
  sparse_flag   <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n=9]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=8; power, not structure]"
                   else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s%s\n",
              tx, w$winner_number[1], w$reason[1], decisive_flag, sparse_flag))
}

# ants M3 decisive — detailed LOO ratios for record
cat("\n--- ants_recC_rr Stage 1 LOO (M3 decisive) ---\n")
print(loo_B_s1[["ants"]])

cat("\n=== 06_SEMs_rec_cacao_final.R complete ===\n")
