###############################################################
## 06_SEMs_rec_combined.R                                    ##
## Step-06 SEM analysis — Rec combined (no OG)               ##
## dataset_code "rec"  n=33 plots (16 pasture-rec +          ##
##                                  17 cacao-rec)            ##
##                                                           ##
## Excludes OG plots — rec-only PCA predictors:              ##
##   Rec_MeanIndex1 / Rec_DeltaIndex1                         ##
##                                                           ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
## SECTION B  raw_rich    Per-taxon count family             ##
##                                                           ##
## ZI threshold: ≥6 zeros required for ZINB/ZIP.             ##
##   f_birds, sdlngs, noc_insc, dbtl, sbtl, moths: ZI-safety
##   → NB (fewer than 6 zeros at n=33).                      ##
##   g_birds (20 zeros), g_mmls (7 zeros): ZINB retained.    ##
##                                                           ##
## Sparse taxa (strongly provisional — flag in all output):  ##
##   bact  n=18, frogs n=18, ll_art n=16, sdlngs n=18        ##
##   Expect wide posteriors and imprecise LOO comparisons.   ##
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

# R_RegTime from full data_all (dense_rank preserves relative ordering)
data_all_rt <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime    = if_else(RegTime == 55, 120, RegTime),
           R_RegTime  = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))

rec_treatments <- c("pasture regeneration early", "pasture regeneration late",
                    "cacao regeneration early",   "cacao regeneration late")

data_rec_raw <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data06, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
    left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
    filter(Treatment2 %in% rec_treatments)
}, resp_data, names(resp_data))

data_rec <- lapply(data_rec_raw, function(df) {
  df %>% mutate(
    R_RegTime_s       = scale(R_RegTime)[, 1],
    Rec_MeanIndex1_s  = scale(Rec_MeanIndex1)[, 1],
    Rec_DeltaIndex1_s = scale(Rec_DeltaIndex1)[, 1],
    abundance_s       = scale(abundance)[, 1]
  )
})

cat("data_rec taxa:", paste(sort(names(data_rec)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n")
print(sort(sapply(data_rec, nrow)))

# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn ~ ..., family = gaussian()
# dataset_code: "rec"
# Predictors: Rec_MeanIndex1_s / Rec_DeltaIndex1_s
#
# SPARSE TAXA (strongly provisional, n small):
#   bact n=18, frogs n=18, ll_art n=16, sdlngs n=18
#
# Abundance families (Section A):
#   ants:     NB       (V/M=2.01,   phi=23.0)
#   bats:     NB       (V/M=19.47,  phi=2.4)
#   bact:     lognormal
#   bees:     NB       (V/M=76.95,  phi=2.2)
#   dbtl:     NB       (V/M=11.77,  phi=1.2;  2 zeros — ZI-safety)
#   sbtl:     NB       (V/M=122.31, phi=1.3;  1 zero)
#   frogs:    NB       (V/M=9.30,   phi=3.1)
#   f_birds:  NB       (V/M=31.53,  phi=1.1;  2 zeros — ZI-safety, was ZINB step-05)
#   g_birds:  ZINB     (20 zeros, 60.6%; V/M_nz=6.35, phi_nz=0.9)
#   g_mmls:   ZINB     (7 zeros, 21.2%; V/M_nz=27.03, phi_nz=0.5)
#   ll_art:   NB       (V/M=161.84, phi=0.8)
#   moths:    NB       (V/M=155.76, phi=0.9;  1 zero)
#   noc_insc: NB       (V/M=8764,   phi=5.6;  2 zeros — ZI-safety, was hurdle_lnorm)
#   sdlngs:   NB       (V/M=31.23,  phi=2.5;  2 zeros — ZI-safety, was ZINB step-05 pasture)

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
  g_mmls   = zero_inflated_negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  noc_insc = negbinomial(),
  sdlngs   = negbinomial()
)

# Abundance shape priors — from V/M diagnostics on rec_combined
# Formula: phi_hat = mean / (V/M - 1); prior = gamma(2, 2/phi_hat)
# NB taxa: use all-observation V/M (zeros included)
# ZINB taxa: use non-zero V/M (phi_nz)
abun_shape_priors_A <- list(
  ants     = "gamma(2, 0.0870)",  # phi_all=23.0
  bats     = "gamma(2, 0.8333)",  # phi_all=2.4
  bact     = NULL,                # lognormal — no shape
  bees     = "gamma(2, 0.9091)",  # phi_all=2.2
  dbtl     = "gamma(2, 1.6667)",  # phi_all=1.2  (NB, all-obs)
  sbtl     = "gamma(2, 1.5385)",  # phi_all=1.3
  frogs    = "gamma(2, 0.6452)",  # phi_all=3.1
  f_birds  = "gamma(2, 1.8182)",  # phi_all=1.1  (NB after ZI-safety)
  g_birds  = "gamma(2, 2.2222)",  # phi_nz=0.9   (ZINB, non-zero V/M)
  g_mmls   = "gamma(2, 4.0000)",  # phi_nz=0.5   (ZINB, non-zero V/M)
  ll_art   = "gamma(2, 2.5000)",  # phi_all=0.8
  moths    = "gamma(2, 2.2222)",  # phi_all=0.9
  noc_insc = "gamma(2, 0.3571)",  # phi_all=5.6  (NB after ZI-safety)
  sdlngs   = "gamma(2, 0.8000)"   # phi_all=2.5  (NB after ZI-safety)
)

# ---- A1. Fitting ----
# cores=2 to reduce AppControl DLL collision risk on Windows

taxa_A <- names(abun_families_A)

for (tx in taxa_A) {
  cat(sprintf("\n===== A: %s (rec_combined, rr_rich_mn) =====\n", tx))
  result <- tryCatch(
    run_sem_pipeline_06(
      taxon_name   = tx,
      dat          = data_rec[[tx]],
      dataset_code = "rec",
      abun_family  = abun_families_A[[tx]],
      shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
                       abun_shape_priors_A[[tx]]
                     else "gamma(1, 1)",   # unused for lognormal, but required arg
      cores  = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_rec (rr_rich_mn): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_rec rr_rich_mn FAILED — skipping to next taxon\n", tx))
}

cat("\n========================================\n")
cat("Section A (rr_rich_mn, rec_combined) complete.\n")
cat("========================================\n\n")


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# dataset_code: "rec"
# Predictors: Rec_MeanIndex1_s / Rec_DeltaIndex1_s
#
# Abundance families: same as Section A (abun_families_A)
# Abundance shape priors: same as Section A (abun_shape_priors_A)
#
# Richness families (from fresh diagnostics, ZI threshold ≥6 zeros):
#   ants:     NB    (V/M=2.01,   phi=23.0;  0 zeros)
#   bats:     Poisson (V/M=1.06, phi=165.7; 0 zeros — near-Poisson)
#   bact:     NB    (V/M=1277.9, phi=3.6;   0 zeros)
#   bees:     NB    (V/M=2.97,   phi=13.4;  0 zeros)
#   dbtl:     NB    (V/M=1.36,   phi=12.0;  2 zeros — ZI-safety)
#   sbtl:     NB    (V/M=1.74,   phi=7.5;   1 zero)
#   frogs:    Poisson (V/M=1.03, phi=218.5; 0 zeros — near-Poisson)
#   f_birds:  NB    (V/M=2.31,   phi=4.8;   2 zeros — ZI-safety)
#   g_birds:  ZIP   (20 zeros, 60.6%; V/M_nz=0.30 → Poisson non-zeros)
#   g_mmls:   ZIP   (7 zeros, 21.2%;  V/M_nz=1.01 → Poisson non-zeros)
#   ll_art:   NB    (V/M=15.30,  phi=2.3;   0 zeros)
#   moths:    NB    (V/M=18.93,  phi=2.2;   1 zero)
#   noc_insc: NB    (V/M=106.76, phi=4.6;   2 zeros — ZI-safety)
#   sdlngs:   NB    (V/M=3.58,   phi=4.6;   2 zeros — ZI-safety)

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
  g_mmls   = zero_inflated_poisson(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  noc_insc = negbinomial(),
  sdlngs   = negbinomial()
)

# Richness shape priors — from V/M diagnostics on rec_combined raw_rich
# Poisson / ZIP: NULL (no NB shape)
# NB taxa: all-observation V/M (zeros included, since using NB not ZINB)
rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.0870)",  # phi=23.0
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.5556)",  # phi=3.6
  bees     = "gamma(2, 0.1493)",  # phi=13.4
  dbtl     = "gamma(2, 0.1667)",  # phi=12.0  (NB, all-obs incl. zeros)
  sbtl     = "gamma(2, 0.2667)",  # phi=7.5
  frogs    = NULL,                # Poisson
  f_birds  = "gamma(2, 0.4167)",  # phi=4.8   (NB, all-obs)
  g_birds  = NULL,                # ZIP — no shape
  g_mmls   = NULL,                # ZIP — no shape
  ll_art   = "gamma(2, 0.8696)",  # phi=2.3
  moths    = "gamma(2, 0.9091)",  # phi=2.2
  noc_insc = "gamma(2, 0.4348)",  # phi=4.6
  sdlngs   = "gamma(2, 0.4348)"   # phi=4.6
)

# ---- B1. Fitting ----

taxa_B <- names(rich_families_B)

for (tx in taxa_B) {
  cat(sprintf("\n===== B: %s (rec_combined, raw_rich) =====\n", tx))
  result <- tryCatch(
    run_sem_pipeline_rr_06(
      taxon_name       = tx,
      dat              = data_rec[[tx]],
      dataset_code     = "rec",
      abun_family      = abun_families_A[[tx]],
      rich_family      = rich_families_B[[tx]],
      abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
                           abun_shape_priors_A[[tx]]
                         else "gamma(1, 1)",
      rich_shape_prior = rich_shape_priors_B[[tx]],
      cores  = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_rec_rr (raw_rich): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_rec_rr raw_rich FAILED — skipping to next taxon\n", tx))
}

cat("\n========================================\n")
cat("Section B (raw_rich, rec_combined) complete.\n")
cat("========================================\n\n")

# ================================================================== #
# SECTION C: Summary — load winners, print stage1 tables             #
# ================================================================== #

cat("\n=== Rec combined — Section A Stage 1 winners (rr_rich_mn) ===\n")
for (tx in taxa_A) {
  path <- here(paste0("Output/model_selection_06/", tx, "_rec_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs"))
                     " [PROVISIONAL: sparse n]" else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE (fit may have failed)\n", tx))
  }
}

cat("\n=== Rec combined — Section B Stage 1 winners (raw_rich) ===\n")
for (tx in taxa_B) {
  path <- here(paste0("Output/model_selection_06/", tx, "_rec_rr_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs"))
                     " [PROVISIONAL: sparse n]" else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE (fit may have failed)\n", tx))
  }
}

cat("\n=== 06_SEMs_rec_combined.R complete ===\n")
