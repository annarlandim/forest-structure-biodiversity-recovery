###############################################################
## 06_SEMs_og_only.R                                         ##
## Step-06 SEM analysis — OG only                            ##
## dataset_code "og"  n=17 plots (8 sparse taxa)             ##
##                                                           ##
## Predictors: OG_MeanIndex1 / OG_DeltaIndex1                ##
## Only M4 fitted (no RegTime variation in OG plots)         ##
##                                                           ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
## SECTION B  raw_rich    Per-taxon count family             ##
##                                                           ##
## ZI threshold ≥6 zeros:                                    ##
##   g_birds: 6 zeros (35.3%) → ZINB abundance / ZIP rich   ##
##   All other ZI candidates: <6 zeros → NB/Poisson          ##
##                                                           ##
## SPARSE TAXA (strongly provisional — flag in all output):  ##
##   bact   n=8                                              ##
##   frogs  n=8                                              ##
##   ll_art n=8                                              ##
##   sdlngs n=8                                              ##
##                                                           ##
## noc_insc abundance: lognormal (V/M=8864, 0 zeros)         ##
## ants abundance: Poisson (V/M=1.22, near-Poisson)          ##
###############################################################

setwd("C:/Users/arebe/Senckenberg Dropbox/Anna Rebello Landim/GitHub/HH_synthesis")
source("renv/activate.R")

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/06_sem_pipeline_og.R"))

# ================================================================== #
# SECTION 0: Data construction                                        #
# ================================================================== #

resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))

# R_RegTime from full data_all (for joining — not used in M4 models)
data_all_rt <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime   = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))

data_og_raw <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data06, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
    left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
    filter(Treatment2 %in% c("old-growth forest"))
}, resp_data, names(resp_data))

data_og <- lapply(data_og_raw, function(df) {
  df %>% mutate(
    OG_MeanIndex1_s  = scale(OG_MeanIndex1)[, 1],
    OG_DeltaIndex1_s = scale(OG_DeltaIndex1)[, 1],
    abundance_s      = scale(abundance)[, 1]
  )
})

cat("data_og taxa:", paste(sort(names(data_og)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n")
print(sort(sapply(data_og, nrow)))

# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Only M4 fitted — no RegTime in OG
#
# Abundance families — from OG diagnostics:
#   ants:     Poisson  (V/M=1.22,    near-Poisson; 0 zeros)
#   bats:     NB       (V/M=17.54,   phi=2.3;   0 zeros)
#   bact:     lognormal
#   bees:     NB       (V/M=51.14,   phi=6.7;   0 zeros)
#   dbtl:     NB       (V/M=11.08,   phi=1.8;   0 zeros)
#   sbtl:     NB       (V/M=217.94,  phi=1.2;   0 zeros)
#   frogs:    NB       (V/M=1.60,    phi=65.0;  0 zeros)
#   f_birds:  NB       (V/M=16.80,   phi=1.3;   1 zero — ZI-safety)
#   g_birds:  ZINB     (6 zeros, 35.3%; V/M_nz=1.11, phi_nz=24.8)
#   g_mmls:   NB       (V/M=11.45,   phi=1.4;   2 zeros — ZI-safety)
#   ll_art:   NB       (V/M=17.21,   phi=3.8;   0 zeros)
#   moths:    NB       (V/M=58.71,   phi=4.5;   0 zeros)
#   noc_insc: lognormal (V/M=8864,   phi=5.2;   0 zeros)
#   sdlngs:   NB       (V/M=40.50,   phi=3.2;   0 zeros)

abun_families_A <- list(
  ants     = poisson(),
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
  noc_insc = lognormal(),
  sdlngs   = negbinomial()
)

# Abundance shape priors — V/M diagnostics on og_only
# Poisson / lognormal: NULL; NB: all-obs phi; ZINB: phi_nz
abun_shape_priors_A <- list(
  ants     = NULL,                # Poisson
  bats     = "gamma(2, 0.8696)",  # phi_all=2.3
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 0.2985)",  # phi_all=6.7
  dbtl     = "gamma(2, 1.1111)",  # phi_all=1.8
  sbtl     = "gamma(2, 1.6667)",  # phi_all=1.2
  frogs    = "gamma(2, 0.0308)",  # phi_all=65.0
  f_birds  = "gamma(2, 1.5385)",  # phi_all=1.3  (NB, ZI-safety)
  g_birds  = "gamma(2, 0.0806)",  # phi_nz=24.8  (ZINB)
  g_mmls   = "gamma(2, 1.4286)",  # phi_all=1.4  (NB, ZI-safety)
  ll_art   = "gamma(2, 0.5263)",  # phi_all=3.8
  moths    = "gamma(2, 0.4444)",  # phi_all=4.5
  noc_insc = NULL,                # lognormal
  sdlngs   = "gamma(2, 0.6250)"   # phi_all=3.2
)

taxa_A <- names(abun_families_A)

for (tx in taxa_A) {
  cat(sprintf("\n===== A: %s (og_only, rr_rich_mn) =====\n", tx))
  result <- tryCatch(
    run_sem_og(
      taxon_name       = tx,
      dat              = data_og[[tx]],
      abun_family      = abun_families_A[[tx]],
      abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
                           abun_shape_priors_A[[tx]]
                         else "gamma(1, 1)",
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_og (rr_rich_mn): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_og rr_rich_mn FAILED — skipping\n", tx))
}

cat("\n========================================\n")
cat("Section A (rr_rich_mn, og_only) complete.\n")
cat("========================================\n\n")


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Richness families — from OG diagnostics:
#   ants:     Poisson  (V/M=1.22,   near-Poisson; 0 zeros)
#   bats:     Poisson  (V/M=1.45,   near-Poisson; 0 zeros)
#   bact:     NB       (V/M=1017.9, phi=5.0;   0 zeros)
#   bees:     NB       (V/M=1.21,   phi=157.1; 0 zeros — user decision NB)
#   dbtl:     Poisson  (V/M=0.63,   underdispersed)
#   sbtl:     NB       (V/M=1.93,   phi=8.1;   0 zeros)
#   frogs:    Poisson  (V/M=0.40,   underdispersed)
#   f_birds:  NB       (V/M=1.97,   phi=3.9;   1 zero — ZI-safety)
#   g_birds:  ZIP      (6 zeros, 35.3%; V/M_nz=0.31 → Poisson non-zeros)
#   g_mmls:   NB       (V/M=1.64,   phi=6.1;   2 zeros — ZI-safety)
#   ll_art:   NB       (V/M=5.89,   phi=5.5;   0 zeros)
#   moths:    NB       (V/M=4.61,   phi=16.9;  0 zeros)
#   noc_insc: NB       (V/M=27.52,  phi=17.1;  0 zeros)
#   sdlngs:   Poisson  (V/M=1.19,   near-Poisson; 0 zeros)

rich_families_B <- list(
  ants     = poisson(),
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
  sdlngs   = poisson()
)

# Richness shape priors — V/M diagnostics on og_only raw_rich
# Poisson / ZIP: NULL; NB: all-obs phi
rich_shape_priors_B <- list(
  ants     = NULL,                # Poisson
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.4000)",  # phi=5.0
  bees     = "gamma(2, 0.0127)",  # phi=157.1 (NB, near-Poisson V/M=1.21)
  dbtl     = NULL,                # Poisson
  sbtl     = "gamma(2, 0.2469)",  # phi=8.1
  frogs    = NULL,                # Poisson
  f_birds  = "gamma(2, 0.5128)",  # phi=3.9  (NB, all-obs)
  g_birds  = NULL,                # ZIP
  g_mmls   = "gamma(2, 0.3279)",  # phi=6.1  (NB, all-obs)
  ll_art   = "gamma(2, 0.3636)",  # phi=5.5
  moths    = "gamma(2, 0.1183)",  # phi=16.9
  noc_insc = "gamma(2, 0.1170)",  # phi=17.1
  sdlngs   = NULL                 # Poisson
)

taxa_B <- names(rich_families_B)

for (tx in taxa_B) {
  cat(sprintf("\n===== B: %s (og_only, raw_rich) =====\n", tx))
  result <- tryCatch(
    run_sem_og_rr(
      taxon_name       = tx,
      dat              = data_og[[tx]],
      abun_family      = abun_families_A[[tx]],
      rich_family      = rich_families_B[[tx]],
      abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
                           abun_shape_priors_A[[tx]]
                         else "gamma(1, 1)",
      rich_shape_prior = rich_shape_priors_B[[tx]],
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_og_rr (raw_rich): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_og_rr raw_rich FAILED — skipping\n", tx))
}

cat("\n========================================\n")
cat("Section B (raw_rich, og_only) complete.\n")
cat("========================================\n\n")

# ================================================================== #
# SECTION C: Summary                                                  #
# ================================================================== #

cat("\n=== OG only — Section A winners (rr_rich_mn) ===\n")
for (tx in taxa_A) {
  path <- here(paste0("Output/model_selection_06/", tx, "_og_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs"))
                     " [PROVISIONAL: sparse n=8]" else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}

cat("\n=== OG only — Section B winners (raw_rich) ===\n")
for (tx in taxa_B) {
  path <- here(paste0("Output/model_selection_06/", tx, "_og_rr_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs"))
                     " [PROVISIONAL: sparse n=8]" else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}

cat("\n=== 06_SEMs_og_only.R complete ===\n")
