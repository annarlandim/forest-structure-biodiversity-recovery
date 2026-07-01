###############################################################
## 06_SEMs_og_final.R                                        ##
## Consolidated analysis record — old-growth (OG) only       ##
## dataset_code "og"  n=17 plots (8 sparse taxa)             ##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  06_SEMs_og_only.R + 06_SEMs_og_sectionA_rerun.R##
##   Pipeline:  06_sem_pipeline_og.R                         ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  06_SEMs_og_only.R                              ##
##   Pipeline:  06_sem_pipeline_og.R                         ##
##                                                            ##
## DESIGN NOTE                                                ##
##   OG plots share a single land-use type (old-growth       ##
##   forest) with no meaningful RegTime variation. Only M4   ##
##   (structure_only) was fitted per taxon:                  ##
##     OG_MeanIndex1  ~ 1  (intercept-only upstream)         ##
##     OG_DeltaIndex1 ~ 1                                    ##
##     abundance      ~ OG_MeanIndex1_s + OG_DeltaIndex1_s   ##
##     richness       ~ OG_MeanIndex1_s + OG_DeltaIndex1_s   ##
##                      + abundance_s                        ##
##                                                            ##
##   There is NO Stage 1 LOO comparison and NO model         ##
##   selection — M4 is the only structural model applicable  ##
##   to OG. These fits are DESCRIPTIVE, not selective: they  ##
##   estimate structural gradient effects on biodiversity    ##
##   within OG, not a best-fitting causal path.              ##
##   Do not apply the tie/decisive framework here.           ##
##                                                            ##
## SPARSE TAXA (strongly provisional — n=8):                 ##
##   bact, frogs, ll_art, sdlngs                             ##
##   Wide posteriors; coefficients are indicative only.      ##
##                                                            ##
## Section A technical note:                                 ##
##   Initial fit (06_SEMs_og_only.R) failed for all Section A##
##   taxa due to wrong brms resp tag ("rr_rich_mn" instead   ##
##   of "rrrichmn"). Fixed in 06_SEMs_og_sectionA_rerun.R.  ##
##   All Section A models on disk are from the rerun.        ##
##   Section B models are from the original 06_SEMs_og_only.R##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/06_sem_pipeline_og.R"))

# ================================================================== #
# SECTION 0: Data construction                                        #
# Verbatim from 06_SEMs_og_only.R                                    #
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

cat("data_og n per taxon (sorted):\n")
print(sort(sapply(data_og, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Only M4 fitted — intercept-only structural submodels, abundance and
# rarefied richness regressed on OG_MeanIndex1_s + OG_DeltaIndex1_s.
# ------------------------------------------------------------------

# ---- A1. Abundance families and shape priors ----
# From OG diagnostics (06_diag_og.R).
# Poisson: ants (V/M=1.22, near-Poisson); no shape prior
# lognormal: bact, noc_insc (0 zeros, very high V/M)
# ZINB: g_birds (6 zeros, 35.3% — exactly at ≥6 threshold; phi_nz=24.8)
# NB (ZI-safety): f_birds (1 zero), g_mmls (2 zeros)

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

abun_shape_priors_A <- list(
  ants     = NULL,                # Poisson
  bats     = "gamma(2, 0.8696)",  # phi_all=2.3
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 0.2985)",  # phi_all=6.7
  dbtl     = "gamma(2, 1.1111)",  # phi_all=1.8
  sbtl     = "gamma(2, 1.6667)",  # phi_all=1.2
  frogs    = "gamma(2, 0.0308)",  # phi_all=65.0  (slight overdispersion, n=8)
  f_birds  = "gamma(2, 1.5385)",  # phi_all=1.3   (NB, ZI-safety)
  g_birds  = "gamma(2, 0.0806)",  # phi_nz=24.8   (ZINB)
  g_mmls   = "gamma(2, 1.4286)",  # phi_all=1.4   (NB, ZI-safety)
  ll_art   = "gamma(2, 0.5263)",  # phi_all=3.8
  moths    = "gamma(2, 0.4444)",  # phi_all=4.5
  noc_insc = NULL,                # lognormal
  sdlngs   = "gamma(2, 0.6250)"   # phi_all=3.2
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_og_sectionA_rerun.R  (rerun after resp-tag bug fix)
# All runs: cores=2, chains=4, iter=2000

# for (tx in names(abun_families_A)) {
#   run_sem_og(
#     taxon_name       = tx,
#     dat              = data_og[[tx]],
#     abun_family      = abun_families_A[[tx]],
#     abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
#                          abun_shape_priors_A[[tx]]
#                        else "gamma(1, 1)",
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- A3. Load M4 fits and summarise ----
# M4 is the only model fitted. No LOO comparison; no model selection.
# These are descriptive estimates of structural gradient effects within OG.

taxa_A <- names(abun_families_A)

fits_A <- lapply(taxa_A, function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_og_4.rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_og"), basename(path)))
  readRDS(path)
})
names(fits_A) <- taxa_A

cat("\n=== Section A: OG M4 fixed effects (rr_rich_mn) ===\n")
cat("    [M4 ONLY — descriptive; no model selection applied]\n\n")
for (tx in taxa_A) {
  sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs"))
                   " [PROVISIONAL: sparse n=8]" else ""
  cat(sprintf("--- %s%s ---\n", tx, sparse_flag))
  fe <- tryCatch(fixef(fits_A[[tx]]), error = function(e) NULL)
  if (!is.null(fe)) print(round(fe, 3))

  r2 <- tryCatch(
    read.csv(here(paste0("Output/model_selection_06/", tx, "_og_bayes_r2.csv"))),
    error = function(e) NULL
  )
  if (!is.null(r2)) {
    cat("  Bayes R2:\n")
    print(r2[, c("response","Estimate","Q2.5","Q97.5")])
  }
  cat("\n")
}


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #

# ---- B1. Abundance families: same as Section A ----
abun_families_B     <- abun_families_A
abun_shape_priors_B <- abun_shape_priors_A

# ---- B2. Richness families ----
# ZI threshold ≥6 zeros: g_birds (6 zeros) → ZIP
# Poisson: ants (V/M=1.22), bats (V/M=1.45), dbtl (V/M=0.63 underdispersed),
#          frogs (V/M=0.40 underdispersed), sdlngs (V/M=1.19)
# NB: bees (NB per user decision despite near-Poisson V/M=1.21),
#     g_mmls (2 zeros, ZI-safety)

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

rich_shape_priors_B <- list(
  ants     = NULL,                # Poisson
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.4000)",  # phi=5.0
  bees     = "gamma(2, 0.0127)",  # phi=157.1  (NB per user decision)
  dbtl     = NULL,                # Poisson (underdispersed)
  sbtl     = "gamma(2, 0.2469)",  # phi=8.1
  frogs    = NULL,                # Poisson (underdispersed)
  f_birds  = "gamma(2, 0.5128)",  # phi=3.9
  g_birds  = NULL,                # ZIP
  g_mmls   = "gamma(2, 0.3279)",  # phi=6.1
  ll_art   = "gamma(2, 0.3636)",  # phi=5.5
  moths    = "gamma(2, 0.1183)",  # phi=16.9
  noc_insc = "gamma(2, 0.1170)",  # phi=17.1
  sdlngs   = NULL                 # Poisson
)

# ---- B3. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_og_only.R
# All runs: cores=2, chains=4, iter=2000

# for (tx in names(abun_families_B)) {
#   run_sem_og_rr(
#     taxon_name       = tx,
#     dat              = data_og[[tx]],
#     abun_family      = abun_families_B[[tx]],
#     rich_family      = rich_families_B[[tx]],
#     abun_shape_prior = if (!is.null(abun_shape_priors_B[[tx]]))
#                          abun_shape_priors_B[[tx]]
#                        else "gamma(1, 1)",
#     rich_shape_prior = rich_shape_priors_B[[tx]],
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- B4. Load M4 fits and summarise ----

taxa_B <- names(abun_families_B)

fits_B <- lapply(taxa_B, function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_og_rr_4.rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_og_rr"), basename(path)))
  readRDS(path)
})
names(fits_B) <- taxa_B

cat("\n=== Section B: OG M4 fixed effects (raw_rich) ===\n")
cat("    [M4 ONLY — descriptive; no model selection applied]\n\n")
for (tx in taxa_B) {
  sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs"))
                   " [PROVISIONAL: sparse n=8]" else ""
  cat(sprintf("--- %s%s ---\n", tx, sparse_flag))
  fe <- tryCatch(fixef(fits_B[[tx]]), error = function(e) NULL)
  if (!is.null(fe)) print(round(fe, 3))

  r2 <- tryCatch(
    read.csv(here(paste0("Output/model_selection_06/", tx, "_og_rr_bayes_r2.csv"))),
    error = function(e) NULL
  )
  if (!is.null(r2)) {
    cat("  Bayes R2:\n")
    print(r2[, c("response","Estimate","Q2.5","Q97.5")])
  }
  cat("\n")
}

cat("\n=== 06_SEMs_og_final.R complete ===\n")
