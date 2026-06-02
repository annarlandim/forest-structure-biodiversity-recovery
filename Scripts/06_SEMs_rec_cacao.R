###############################################################
## 06_SEMs_rec_cacao.R                                       ##
## Step-06 SEM analysis — Rec cacao only (no OG)            ##
## dataset_code "recC"  n=17 plots                           ##
##                                                           ##
## Predictors: Rec_CMeanIndex1 / Rec_CDeltaIndex1            ##
##                                                           ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
## SECTION B  raw_rich    Per-taxon count family             ##
##                                                           ##
## ZI threshold ≥6 zeros:                                    ##
##   g_birds: 11 zeros (64.7%) → ZINB/ZIP retained          ##
##   All other ZI candidates: <6 zeros → NB/Poisson safety  ##
##                                                           ##
## SPARSE TAXA (strongly provisional — flag in all output): ##
##   bact   n=9                                              ##
##   frogs  n=9                                              ##
##   ll_art n=8                                              ##
##   sdlngs n=9                                              ##
##                                                           ##
## REC_P POWER CAVEAT (carry forward):                       ##
##   rec_P produced no decisive winners (all ties, n=16).    ##
##   rec_P results are power-limited consistency checks,     ##
##   not structural findings. M4 wins in sparse taxa         ##
##   (bact, frogs, sdlngs at n=9; ll_art at n=8) reflect    ##
##   parsimony under thin data, not evidence of structure.   ##
##   bats M3 (rec_combined, decisive) + M2 (rec_P, tie) =   ##
##   consistent: RegTime-direct signal for bats, detectable  ##
##   only at n≥33. Non-rejection at lower power, not         ##
##   contradiction.                                          ##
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

cat("data_recC taxa:", paste(sort(names(data_recC)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n")
print(sort(sapply(data_recC, nrow)))

# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Abundance families — from fresh diagnostics on rec_cacao:
#   ants:     NB   (V/M=1.32,   phi=72.2;  0 zeros; near-Poisson but NB)
#   bats:     NB   (V/M=20.41,  phi=2.6;   0 zeros)
#   bact:     lognormal
#   bees:     NB   (V/M=102.27, phi=1.6;   0 zeros)
#   dbtl:     NB   (V/M=8.42,   phi=2.1;   0 zeros)
#   sbtl:     NB   (V/M=158.52, phi=1.2;   1 zero  — ZI-safety)
#   frogs:    NB   (V/M=3.53,   phi=11.1;  0 zeros)
#   f_birds:  NB   (V/M=16.70,  phi=2.1;   1 zero  — ZI-safety, was ZINB step-05)
#   g_birds:  ZINB (11 zeros, 64.7%; V/M_nz=8.60, phi_nz=0.8)
#   g_mmls:   NB   (2 zeros — below ≥6 threshold; ZI-safety; was ZINB step-05)
#   ll_art:   NB   (V/M=183.19, phi=0.8;   0 zeros)
#   moths:    NB   (V/M=134.53, phi=0.9;   1 zero  — ZI-safety)
#   noc_insc: NB   (V/M=7897,   phi=6.1;   1 zero  — ZI-safety over hurdle_lnorm)
#   sdlngs:   NB   (V/M=13.00,  phi=7.6;   0 zeros)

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

# Abundance shape priors — V/M diagnostics on rec_cacao
# NB taxa: all-observation phi; ZINB: non-zero phi
abun_shape_priors_A <- list(
  ants     = "gamma(2, 0.0277)",  # phi_all=72.2
  bats     = "gamma(2, 0.7692)",  # phi_all=2.6
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 1.2500)",  # phi_all=1.6
  dbtl     = "gamma(2, 0.9524)",  # phi_all=2.1
  sbtl     = "gamma(2, 1.6667)",  # phi_all=1.2
  frogs    = "gamma(2, 0.1802)",  # phi_all=11.1
  f_birds  = "gamma(2, 0.9524)",  # phi_all=2.1  (NB after ZI-safety)
  g_birds  = "gamma(2, 2.5000)",  # phi_nz=0.8   (ZINB)
  g_mmls   = "gamma(2, 4.0000)",  # phi_all=0.5  (NB, 2-zero ZI-safety)
  ll_art   = "gamma(2, 2.5000)",  # phi_all=0.8
  moths    = "gamma(2, 2.2222)",  # phi_all=0.9
  noc_insc = "gamma(2, 0.3279)",  # phi_all=6.1  (NB after ZI-safety)
  sdlngs   = "gamma(2, 0.2632)"   # phi_all=7.6
)

taxa_A <- names(abun_families_A)

for (tx in taxa_A) {
  cat(sprintf("\n===== A: %s (rec_cacao, rr_rich_mn) =====\n", tx))
  result <- tryCatch(
    run_sem_pipeline_06(
      taxon_name   = tx,
      dat          = data_recC[[tx]],
      dataset_code = "recC",
      abun_family  = abun_families_A[[tx]],
      shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
                       abun_shape_priors_A[[tx]]
                     else "gamma(1, 1)",
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_recC (rr_rich_mn): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_recC rr_rich_mn FAILED — skipping\n", tx))
}

cat("\n========================================\n")
cat("Section A (rr_rich_mn, rec_cacao) complete.\n")
cat("========================================\n\n")


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Richness families — from fresh diagnostics on rec_cacao raw_rich:
#   ants:     NB   (V/M=1.32,   phi=72.2;  0 zeros)
#   bats:     Poisson (V/M=0.71; underdispersed — consistent w/ step-05 cacao)
#   bact:     NB   (V/M=1766.9, phi=2.4;   0 zeros)
#   bees:     NB   (V/M=2.58,   phi=16.3;  0 zeros)
#   dbtl:     Poisson (V/M=0.68; underdispersed)
#   sbtl:     NB   (V/M=1.89,   phi=6.6;   1 zero  — ZI-safety)
#   frogs:    Poisson (V/M=0.61; underdispersed)
#   f_birds:  NB   (V/M=1.90,   phi=7.5;   1 zero  — ZI-safety)
#   g_birds:  ZIP  (11 zeros, 64.7%; V/M_nz=0.20 → Poisson non-zeros)
#   g_mmls:   NB   (2 zeros — ≥6 threshold override; V/M≈1; ZI-safety → NB)
#   ll_art:   NB   (V/M=23.06,  phi=1.6;   0 zeros)
#   moths:    NB   (V/M=23.11,  phi=1.5;   1 zero)
#   noc_insc: NB   (V/M=72.37,  phi=6.4;   1 zero  — ZI-safety)
#   sdlngs:   NB   (V/M=1.50,   phi=27.6;  0 zeros)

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

# Richness shape priors — V/M diagnostics on rec_cacao raw_rich
# Poisson / ZIP: NULL; NB: all-observation phi
rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.0277)",  # phi=72.2
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.8333)",  # phi=2.4
  bees     = "gamma(2, 0.1227)",  # phi=16.3
  dbtl     = NULL,                # Poisson
  sbtl     = "gamma(2, 0.3030)",  # phi=6.6
  frogs    = NULL,                # Poisson
  f_birds  = "gamma(2, 0.2667)",  # phi=7.5
  g_birds  = NULL,                # ZIP
  g_mmls   = "gamma(2, 0.0556)",  # phi=36.0  (NB, all-obs; V/M=1.08 near-Poisson)
  ll_art   = "gamma(2, 1.2500)",  # phi=1.6
  moths    = "gamma(2, 1.3333)",  # phi=1.5
  noc_insc = "gamma(2, 0.3125)",  # phi=6.4
  sdlngs   = "gamma(2, 0.0725)"   # phi=27.6
)

taxa_B <- names(rich_families_B)

for (tx in taxa_B) {
  cat(sprintf("\n===== B: %s (rec_cacao, raw_rich) =====\n", tx))
  result <- tryCatch(
    run_sem_pipeline_rr_06(
      taxon_name       = tx,
      dat              = data_recC[[tx]],
      dataset_code     = "recC",
      abun_family      = abun_families_A[[tx]],
      rich_family      = rich_families_B[[tx]],
      abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
                           abun_shape_priors_A[[tx]]
                         else "gamma(1, 1)",
      rich_shape_prior = rich_shape_priors_B[[tx]],
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_recC_rr (raw_rich): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_recC_rr raw_rich FAILED — skipping\n", tx))
}

cat("\n========================================\n")
cat("Section B (raw_rich, rec_cacao) complete.\n")
cat("========================================\n\n")

# ================================================================== #
# SECTION C: Summary                                                  #
# ================================================================== #

cat("\n=== Rec cacao — Section A Stage 1 winners (rr_rich_mn) ===\n")
for (tx in taxa_A) {
  path <- here(paste0("Output/model_selection_06/", tx, "_recC_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n=9]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=8; power limitation, not structural]"
                   else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}

cat("\n=== Rec cacao — Section B Stage 1 winners (raw_rich) ===\n")
for (tx in taxa_B) {
  path <- here(paste0("Output/model_selection_06/", tx, "_recC_rr_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n=9]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=8; power limitation, not structural]"
                   else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}

cat("\n=== 06_SEMs_rec_cacao.R complete ===\n")
