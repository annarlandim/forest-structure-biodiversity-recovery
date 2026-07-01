###############################################################
## 06_SEMs_rec_pasture.R                                     ##
## Step-06 SEM analysis — Rec pasture only (no OG)          ##
## dataset_code "recP"  n=16 plots                           ##
##                                                           ##
## Predictors: Rec_PMeanIndex1 / Rec_PDeltaIndex1            ##
##                                                           ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
## SECTION B  raw_rich    Per-taxon count family             ##
##                                                           ##
## ZI threshold ≥6 zeros:                                    ##
##   g_birds: 9 zeros → ZINB/ZIP retained                   ##
##   g_mmls:  5 zeros → NB (below threshold; borderline     ##
##            override per user decision 2026-06-01)         ##
##   All other ZI candidates: <6 zeros → NB/Poisson safety  ##
##                                                           ##
## SPARSE TAXA (strongly provisional — flag in all output): ##
##   bact   n=9                                              ##
##   frogs  n=9                                              ##
##   ll_art n=8   [POWER FINDING: M4 tie in rec_combined]   ##
##   sdlngs n=9                                             ##
##                                                           ##
## ll_art note: M4 in rec_combined was a power limitation   ##
## (n=16), not a structural conclusion. n=8 here is worse.  ##
## Treat any ll_art recP result as strongly provisional.     ##
###############################################################

setwd("C:/Users/arebe/Senckenberg Dropbox/Anna Rebello Landim/GitHub/HH_synthesis")
source("renv/activate.R")

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/06_sem_pipeline.R"))
source(here("Scripts/06_sem_pipeline_rr.R"))

# ================================================================== #
# SECTION 0: Data construction                                        #
# ================================================================== #

resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))

# R_RegTime from full data_all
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

cat("data_recP taxa:", paste(sort(names(data_recP)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n")
print(sort(sapply(data_recP, nrow)))

# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Abundance families — from fresh diagnostics on rec_pasture:
#   ants:     NB   (V/M=2.87,   phi=12.5;  0 zeros)
#   bats:     NB   (V/M=17.58,  phi=2.3;   0 zeros)
#   bact:     lognormal
#   bees:     NB   (V/M=56.55,  phi=3.2;   0 zeros)
#   dbtl:     NB   (V/M=16.66,  phi=0.6;   2 zeros — ZI-safety)
#   sbtl:     NB   (V/M=72.10,  phi=1.9;   0 zeros)
#   frogs:    NB   (V/M=16.99,  phi=1.5;   0 zeros)
#   f_birds:  NB   (V/M=47.51,  phi=0.8;   1 zero  — ZI-safety)
#   g_birds:  ZINB (9 zeros, 56.2%; V/M_nz=4.88, phi_nz=1.1)
#   g_mmls:   NB   (5 zeros — below ≥6 threshold; override to NB)
#   ll_art:   NB   (V/M=139.39, phi=0.7;   0 zeros)
#   moths:    NB   (V/M=170.11, phi=1.0;   0 zeros)
#   noc_insc: NB   (V/M=10188,  phi=4.9;   1 zero  — ZI-safety over hurdle_lnorm)
#   sdlngs:   NB   (V/M=55.16,  phi=1.1;   2 zeros — ZI-safety)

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

# Abundance shape priors — V/M diagnostics on rec_pasture
# NB taxa: all-observation V/M; ZINB: non-zero V/M
abun_shape_priors_A <- list(
  ants     = "gamma(2, 0.1600)",  # phi_all=12.5
  bats     = "gamma(2, 0.8696)",  # phi_all=2.3
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 0.6250)",  # phi_all=3.2
  dbtl     = "gamma(2, 3.3333)",  # phi_all=0.6  (NB, all-obs)
  sbtl     = "gamma(2, 1.0526)",  # phi_all=1.9
  frogs    = "gamma(2, 1.3333)",  # phi_all=1.5
  f_birds  = "gamma(2, 2.5000)",  # phi_all=0.8  (NB after ZI-safety)
  g_birds  = "gamma(2, 1.8182)",  # phi_nz=1.1   (ZINB)
  g_mmls   = "gamma(2, 2.0000)",  # phi_all=1.0  (NB, 5-zero override)
  ll_art   = "gamma(2, 2.8571)",  # phi_all=0.7
  moths    = "gamma(2, 2.0000)",  # phi_all=1.0
  noc_insc = "gamma(2, 0.4082)",  # phi_all=4.9  (NB after ZI-safety)
  sdlngs   = "gamma(2, 1.8182)"   # phi_all=1.1  (NB after ZI-safety)
)

taxa_A <- names(abun_families_A)

for (tx in taxa_A) {
  cat(sprintf("\n===== A: %s (rec_pasture, rr_rich_mn) =====\n", tx))
  result <- tryCatch(
    run_sem_pipeline_06(
      taxon_name   = tx,
      dat          = data_recP[[tx]],
      dataset_code = "recP",
      abun_family  = abun_families_A[[tx]],
      shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
                       abun_shape_priors_A[[tx]]
                     else "gamma(1, 1)",
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_recP (rr_rich_mn): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_recP rr_rich_mn FAILED — skipping\n", tx))
}

cat("\n========================================\n")
cat("Section A (rr_rich_mn, rec_pasture) complete.\n")
cat("========================================\n\n")


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Richness families — from fresh diagnostics on rec_pasture raw_rich:
#   ants:     NB   (V/M=2.87,   phi=12.5;  0 zeros)
#   bats:     Poisson (V/M=1.36, phi=24.8; 0 zeros — near-Poisson)
#   bact:     NB   (V/M=922.4,  phi=5.6;   0 zeros)
#   bees:     NB   (V/M=3.55,   phi=10.5;  0 zeros)
#   dbtl:     NB   (V/M=1.95,   phi=3.4;   2 zeros — ZI-safety; V/M>1 → NB)
#   sbtl:     NB   (V/M=1.61,   phi=8.4;   0 zeros)
#   frogs:    Poisson (V/M=1.41, phi=13.8; 0 zeros — near-Poisson)
#   f_birds:  NB   (V/M=2.91,   phi=3.0;   1 zero  — ZI-safety)
#   g_birds:  ZIP  (9 zeros, 56.2%; V/M_nz=0.39 → Poisson non-zeros)
#   g_mmls:   NB   (5 zeros — ≥6 threshold override; V/M_nz=1.62 → ZINB would
#                   have been the proposal, but overridden to NB per user decision)
#   ll_art:   NB   (V/M=7.94,   phi=4.3;   0 zeros)
#   moths:    NB   (V/M=14.90,  phi=3.4;   0 zeros)
#   noc_insc: NB   (V/M=143.1,  phi=3.6;   1 zero  — ZI-safety)
#   sdlngs:   NB   (V/M=6.13,   phi=1.9;   2 zeros — ZI-safety)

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

# Richness shape priors — V/M diagnostics on rec_pasture raw_rich
rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.1600)",  # phi=12.5
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.3571)",  # phi=5.6
  bees     = "gamma(2, 0.1905)",  # phi=10.5
  dbtl     = "gamma(2, 0.5882)",  # phi=3.4  (NB, all-obs)
  sbtl     = "gamma(2, 0.2381)",  # phi=8.4
  frogs    = NULL,                # Poisson
  f_birds  = "gamma(2, 0.6667)",  # phi=3.0  (NB, all-obs)
  g_birds  = NULL,                # ZIP
  g_mmls   = "gamma(2, 1.5385)",  # phi=1.3  (NB, all-obs; 5-zero override)
  ll_art   = "gamma(2, 0.4651)",  # phi=4.3
  moths    = "gamma(2, 0.5882)",  # phi=3.4
  noc_insc = "gamma(2, 0.5556)",  # phi=3.6
  sdlngs   = "gamma(2, 1.0526)"   # phi=1.9
)

taxa_B <- names(rich_families_B)

for (tx in taxa_B) {
  cat(sprintf("\n===== B: %s (rec_pasture, raw_rich) =====\n", tx))
  result <- tryCatch(
    run_sem_pipeline_rr_06(
      taxon_name       = tx,
      dat              = data_recP[[tx]],
      dataset_code     = "recP",
      abun_family      = abun_families_A[[tx]],
      rich_family      = rich_families_B[[tx]],
      abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
                           abun_shape_priors_A[[tx]]
                         else "gamma(1, 1)",
      rich_shape_prior = rich_shape_priors_B[[tx]],
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_recP_rr (raw_rich): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_recP_rr raw_rich FAILED — skipping\n", tx))
}

cat("\n========================================\n")
cat("Section B (raw_rich, rec_pasture) complete.\n")
cat("========================================\n\n")

# ================================================================== #
# SECTION C: Summary                                                  #
# ================================================================== #

cat("\n=== Rec pasture — Section A Stage 1 winners (rr_rich_mn) ===\n")
for (tx in taxa_A) {
  path <- here(paste0("Output/model_selection_06/", tx, "_recP_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=8; power limitation, not structural]"
                   else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}

cat("\n=== Rec pasture — Section B Stage 1 winners (raw_rich) ===\n")
for (tx in taxa_B) {
  path <- here(paste0("Output/model_selection_06/", tx, "_recP_rr_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=8; power limitation, not structural]"
                   else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}

cat("\n=== 06_SEMs_rec_pasture.R complete ===\n")
