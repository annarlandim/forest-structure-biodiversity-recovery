###############################################################
## 06_SEMs_rec_combined_final.R                              ##
## Consolidated analysis record — rec combined (no OG)       ##
## dataset_code "rec"  n=33 plots                            ##
## (16 pasture-rec + 17 cacao-rec)                           ##
##                                                            ##
## SECTION A  rr_rich_mn  Gaussian richness (rarefied)       ##
##   Source:  06_SEMs_rec_combined.R                         ##
##   Pipeline:  06_sem_pipeline.R                            ##
##   Rich family:  gaussian() throughout                     ##
##                                                            ##
## SECTION B  raw_rich  Per-taxon count richness             ##
##   Source:  06_SEMs_rec_combined.R                         ##
##   Pipeline:  06_sem_pipeline_rr.R                         ##
##                                                            ##
## NOTES                                                      ##
##   • Models on disk — do NOT re-fit.                       ##
##   • readRDS() calls below load the Stage 1 winner for     ##
##     each taxon from Output/Models_06/.                    ##
##   • LOO tables read from Output/model_selection_06/.      ##
##   • No Stage 2 in step 06 — Stage 1 selection only.       ##
##                                                            ##
## SUBSTANTIVE FINDINGS                                       ##
##   bats (Section A, rr_rich_mn): M3 DECISIVE               ##
##     RegTime predicts bat rarefied richness directly,       ##
##     bypassing structural predictors. LOO ratios:           ##
##     M3 vs M1: 3.87/1.65 = 2.35×; vs M2: 4.25/2.09 = 2.03×;
##     vs M4: 13.51/3.56 = 3.79×.                            ##
##     Signal is robust at n=33. No analogous finding in     ##
##     Section B (bats raw_rich = M2 tie).                   ##
##                                                            ##
##   ALL OTHER TAXA: tie-rule winners only. The tie rule     ##
##   selects the simplest model retaining both structural     ##
##   pathways (M4 < M2 < M1) when no model is decisively     ##
##   best. These winners reflect PARSIMONY, not evidence of  ##
##   structure. Do not interpret as structural findings.      ##
##                                                            ##
## POWER-LIMITED TAXA (strongly provisional):                 ##
##   bact   n=18                                              ##
##   frogs  n=18                                              ##
##   ll_art n=16  [tie-rule winner M4 in both sections;       ##
##                 power limitation, not structural finding]  ##
##   sdlngs n=18                                              ##
##   All four: expect wide posteriors and imprecise LOO.     ##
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
# Verbatim from 06_SEMs_rec_combined.R                               #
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

cat("data_rec n per taxon (sorted):\n")
print(sort(sapply(data_rec, nrow)))


# ================================================================== #
# SECTION A: rr_rich_mn (Gaussian, rarefied richness)                #
# ================================================================== #
#
# Response: rr_rich_mn, family = gaussian()
# Dataset code: "rec"   Predictors: Rec_MeanIndex1_s / Rec_DeltaIndex1_s
#
# Model structures (06_sem_pipeline.R):
#   M1 partial:        abundance ~ R_RegTime_s + mean_s + delta_s
#                      rr_rich_mn ~ R_RegTime_s + mean_s + delta_s + abundance_s
#   M2 full_mediation: abundance ~ mean_s + delta_s
#                      rr_rich_mn ~ mean_s + delta_s + abundance_s
#   M3 direct:         abundance ~ R_RegTime_s
#                      rr_rich_mn ~ R_RegTime_s + abundance_s
#   M4 structure_only: abundance ~ mean_s + delta_s  (upstream: ~1)
#                      rr_rich_mn ~ mean_s + delta_s + abundance_s
# ------------------------------------------------------------------

# ---- A1. Abundance families and shape priors ----
# Fresh diagnostics on rec_combined (see 06_SEMs_rec_combined.R header).
# ZINB: g_birds (20 zeros, 60.6%), g_mmls (7 zeros, 21.2%)
# NB (ZI-safety): dbtl (2 zeros), sbtl (1 zero), f_birds (2 zeros),
#                 noc_insc (2 zeros — over hurdle_lnorm), sdlngs (2 zeros)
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
  g_mmls   = zero_inflated_negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  noc_insc = negbinomial(),
  sdlngs   = negbinomial()
)

abun_shape_priors_A <- list(
  ants     = "gamma(2, 0.0870)",  # phi_all=23.0
  bats     = "gamma(2, 0.8333)",  # phi_all=2.4
  bact     = NULL,                # lognormal
  bees     = "gamma(2, 0.9091)",  # phi_all=2.2
  dbtl     = "gamma(2, 1.6667)",  # phi_all=1.2  (NB, ZI-safety)
  sbtl     = "gamma(2, 1.5385)",  # phi_all=1.3
  frogs    = "gamma(2, 0.6452)",  # phi_all=3.1
  f_birds  = "gamma(2, 1.8182)",  # phi_all=1.1  (NB, ZI-safety)
  g_birds  = "gamma(2, 2.2222)",  # phi_nz=0.9   (ZINB)
  g_mmls   = "gamma(2, 4.0000)",  # phi_nz=0.5   (ZINB)
  ll_art   = "gamma(2, 2.5000)",  # phi_all=0.8
  moths    = "gamma(2, 2.2222)",  # phi_all=0.9
  noc_insc = "gamma(2, 0.3571)",  # phi_all=5.6  (NB, ZI-safety)
  sdlngs   = "gamma(2, 0.8000)"   # phi_all=2.5  (NB, ZI-safety)
)

# ---- A2. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_rec_combined.R
# All runs: cores=2, chains=4, iter=2000

# for (tx in names(abun_families_A)) {
#   run_sem_pipeline_06(
#     taxon_name   = tx,
#     dat          = data_rec[[tx]],
#     dataset_code = "rec",
#     abun_family  = abun_families_A[[tx]],
#     shape_prior  = if (!is.null(abun_shape_priors_A[[tx]]))
#                      abun_shape_priors_A[[tx]]
#                    else "gamma(1, 1)",
#     cores = 2L, chains = 4L, iter = 2000L
#   )
# }

# ---- A3. Stage 1 winners ----
# All taxa: tie -> simplest model with both structural pathways
# EXCEPTION: bats = M3 DECISIVE (substantive finding — verified)
#   LOO ratios: M3 vs M1 = 2.35×; M3 vs M2 = 2.03×; M3 vs M4 = 3.79×
#   RegTime directly predicts bat rarefied richness in rec_combined.
#   Signal not detected in rec_P (M2 tie, n=16) or rec_C (M2 tie, n=17) —
#   consistent with power limitation at smaller n.
#
# POWER-LIMITED RESULTS (n small, tie-rule parsimony only):
#   ll_art M4: n=16; M4 is simplest retaining both pathways.
#              Treat as power finding, NOT evidence of structure absence.
#   bact   M2: n=18; provisional.
#   frogs  M2: n=18; provisional.
#   sdlngs M2: n=18; provisional.

winners_A <- list(
  ants     = "2",   # tie -> M2
  bats     = "3",   # DECISIVE -> M3  *** SUBSTANTIVE FINDING ***
  bact     = "2",   # tie -> M2       [PROVISIONAL: sparse n=18]
  bees     = "1",   # tie -> M1
  dbtl     = "2",   # tie -> M2
  sbtl     = "2",   # tie -> M2
  frogs    = "2",   # tie -> M2       [PROVISIONAL: sparse n=18]
  f_birds  = "2",   # tie -> M2
  g_birds  = "2",   # tie -> M2
  g_mmls   = "2",   # tie -> M2
  ll_art   = "4",   # tie -> M4       [PROVISIONAL: sparse n=16; power, not structure]
  moths    = "2",   # tie -> M2
  noc_insc = "2",   # tie -> M2
  sdlngs   = "2"    # tie -> M2       [PROVISIONAL: sparse n=18]
)

fits_A_winner <- lapply(names(winners_A), function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_rec_", winners_A[[tx]], ".rds"))
  cat(sprintf("  Loading %-12s <- %s\n", paste0(tx, "_rec"), basename(path)))
  readRDS(path)
})
names(fits_A_winner) <- names(winners_A)

# ---- A4. LOO comparison tables ----
loo_A_s1 <- lapply(names(winners_A), function(tx) {
  read.csv(here(paste0("Output/model_selection_06/", tx, "_rec_stage1_loo.csv")))
})
names(loo_A_s1) <- names(winners_A)

cat("\n=== Section A: Stage 1 winners (rr_rich_mn, rec_combined) ===\n")
for (tx in names(winners_A)) {
  w <- read.csv(here(paste0("Output/model_selection_06/", tx, "_rec_stage1_winner.csv")))
  decisive_flag <- if (w$reason[1] == "decisively best") " *** DECISIVE ***" else ""
  sparse_flag   <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n=18]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=16; power, not structure]"
                   else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s%s\n",
              tx, w$winner_number[1], w$reason[1], decisive_flag, sparse_flag))
}

# Bats M3 decisive — detailed LOO ratios for record
cat("\n--- bats_rec Stage 1 LOO (M3 decisive) ---\n")
print(loo_A_s1[["bats"]])


# ================================================================== #
# SECTION B: raw_rich (per-taxon count families)                     #
# ================================================================== #
#
# Response: raw_rich, per-taxon non-Gaussian family
# Dataset code: "rec"   Predictors: Rec_MeanIndex1_s / Rec_DeltaIndex1_s
# ------------------------------------------------------------------

# ---- B1. Abundance families: same as Section A ----
abun_families_B <- abun_families_A
abun_shape_priors_B <- abun_shape_priors_A

# ---- B2. Richness families ----
# ZI threshold ≥6 zeros: g_birds (20 zeros) → ZIP; g_mmls (7 zeros) → ZIP
# All other ZI candidates: <6 zeros → NB/Poisson
# Poisson: bats (V/M=1.06, near-Poisson), frogs (V/M=1.03, near-Poisson)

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

rich_shape_priors_B <- list(
  ants     = "gamma(2, 0.0870)",  # phi=23.0
  bats     = NULL,                # Poisson
  bact     = "gamma(2, 0.5556)",  # phi=3.6
  bees     = "gamma(2, 0.1493)",  # phi=13.4
  dbtl     = "gamma(2, 0.1667)",  # phi=12.0
  sbtl     = "gamma(2, 0.2667)",  # phi=7.5
  frogs    = NULL,                # Poisson
  f_birds  = "gamma(2, 0.4167)",  # phi=4.8
  g_birds  = NULL,                # ZIP
  g_mmls   = NULL,                # ZIP
  ll_art   = "gamma(2, 0.8696)",  # phi=2.3
  moths    = "gamma(2, 0.9091)",  # phi=2.2
  noc_insc = "gamma(2, 0.4348)",  # phi=4.6
  sdlngs   = "gamma(2, 0.4348)"   # phi=4.6
)

# ---- B3. Fitting (completed — COMMENTED OUT; models on disk) ----
# Source: 06_SEMs_rec_combined.R

# for (tx in names(abun_families_B)) {
#   run_sem_pipeline_rr_06(
#     taxon_name       = tx,
#     dat              = data_rec[[tx]],
#     dataset_code     = "rec",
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
# All taxa: tie -> simplest model with both structural pathways
# No M3 decisive findings in Section B (compare: bats Section A = M3 decisive).
# bats raw_rich winner = M2 (tie): RegTime-direct signal detected ONLY for
#   rarefied richness, not raw richness. Consistent with a genuine but modest
#   effect that the rarefied metric captures more cleanly.
#
# POWER-LIMITED RESULTS (same caveats as Section A apply):
#   ll_art M4: n=16; power finding only.
#   bact, frogs, sdlngs: n=18; provisional.

winners_B <- list(
  ants     = "2",   # tie -> M2
  bats     = "2",   # tie -> M2  (no M3 in Section B; contrast with Section A M3 decisive)
  bact     = "2",   # tie -> M2       [PROVISIONAL: sparse n=18]
  bees     = "1",   # tie -> M1
  dbtl     = "2",   # tie -> M2
  sbtl     = "2",   # tie -> M2
  frogs    = "2",   # tie -> M2       [PROVISIONAL: sparse n=18]
  f_birds  = "2",   # tie -> M2
  g_birds  = "2",   # tie -> M2
  g_mmls   = "2",   # tie -> M2
  ll_art   = "4",   # tie -> M4       [PROVISIONAL: sparse n=16; power, not structure]
  moths    = "2",   # tie -> M2
  noc_insc = "2",   # tie -> M2
  sdlngs   = "2"    # tie -> M2       [PROVISIONAL: sparse n=18]
)

fits_B_winner <- lapply(names(winners_B), function(tx) {
  path <- here(paste0("Output/Models_06/", tx, "_rec_rr_", winners_B[[tx]], ".rds"))
  cat(sprintf("  Loading %-16s <- %s\n", paste0(tx, "_rec_rr"), basename(path)))
  readRDS(path)
})
names(fits_B_winner) <- names(winners_B)

# ---- B5. LOO comparison tables ----
loo_B_s1 <- lapply(names(winners_B), function(tx) {
  read.csv(here(paste0("Output/model_selection_06/", tx, "_rec_rr_stage1_loo.csv")))
})
names(loo_B_s1) <- names(winners_B)

cat("\n=== Section B: Stage 1 winners (raw_rich, rec_combined) ===\n")
for (tx in names(winners_B)) {
  w <- read.csv(here(paste0("Output/model_selection_06/", tx, "_rec_rr_stage1_winner.csv")))
  decisive_flag <- if (w$reason[1] == "decisively best") " *** DECISIVE ***" else ""
  sparse_flag   <- if (tx %in% c("bact","frogs","sdlngs"))
                     " [PROVISIONAL: sparse n=18]"
                   else if (tx == "ll_art")
                     " [PROVISIONAL: sparse n=16; power, not structure]"
                   else ""
  cat(sprintf("  %-12s  winner=M%s  reason: %s%s%s\n",
              tx, w$winner_number[1], w$reason[1], decisive_flag, sparse_flag))
}

cat("\n=== 06_SEMs_rec_combined_final.R complete ===\n")




### New_

###############################################################
## 06_allmodels_summaries_r2.R
##
## Step-06 ALL-MODELS report (same idea as the data_all v2 script,
## generalised to the four step-06 slices).
##
## For each slice x section x taxon, reports EVERY model that
## exists on disk (M1-M4 for rec/recP/recC; M4 only for OG):
##   - summary()    for each model              (from the fits)
##   - loo_compare  the saved Stage-1 table      (read from disk)
##   - bayes_R2     for each model               (recomputed per fit)
##
## Why bayes_R2 is recomputed: the pipeline saved bayes_R2(winner)
## only, to <prefix>_bayes_r2.csv. Since all models are loaded here
## for the summaries anyway, R2 is taken from each fit. The LOO table
## IS the saved 4-model comparison, so it is read, not recomputed.
##
## Nothing is refit. Stage 2 (_5/_6) does not exist in step 06.
## Memory-safe: one fit in memory at a time, then rm() + gc().
##
## File-name conventions (from the *_final.R scripts):
##   Section A  rr_rich_mn (rarefied) -> <tx>_<code>_<m>.rds
##              loo: <tx>_<code>_stage1_loo.csv
##              win: <tx>_<code>_stage1_winner.csv
##   Section B  raw_rich              -> <tx>_<code>_rr_<m>.rds
##              loo: <tx>_<code>_rr_stage1_loo.csv
##              win: <tx>_<code>_rr_stage1_winner.csv
##   codes: rec_combined=rec, rec_pasture=recP, rec_cacao=recC,
##          og=og  (M4 only; no Stage-1 LOO selection by design)
###############################################################

suppressPackageStartupMessages({ library(brms); library(here) })

mods <- here("Output/Models_06")
ms   <- here("Output/model_selection_06")
out  <- here("Output/model_selection_06")          # combined CSV target
sumdir <- file.path(out, "allmodels_summaries")
dir.create(sumdir, showWarnings = FALSE, recursive = TRUE)

# ---- toggles ----
PRINT_SUMMARIES <- TRUE   # also echo each summary() to the console
WRITE_SUMMARIES <- TRUE   # write each summary() to a .txt under allmodels_summaries/

# ---- WHICH SUBSETS / SECTIONS TO RUN ----
# Run one subset at a time to keep the console short.
# RUN_SLICES: any of the codes "rec","recP","recC","og" — one, several, or "all".
# RUN_SECTIONS: "A" (rr_rich_mn), "B" (raw_rich), or "all".
RUN_SLICES   <- "rec"     # e.g. "rec"  |  c("rec","recC")  |  "all"
RUN_SECTIONS <- "all"     # "A" | "B" | "all"

# Tee the full console report to a .txt too, so the early output isn't lost
# to scrollback. Written to Output/model_selection_06/allmodels_report_<run>.txt
TEE_CONSOLE_TO_FILE <- TRUE

taxa_all <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
              "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")

# slice_label | code | has_selection (FALSE = OG: M4 only, no stage1_loo)
slices <- list(
  list(label = "rec_combined", code = "rec",  has_selection = TRUE),
  list(label = "rec_pasture",  code = "recP", has_selection = TRUE),
  list(label = "rec_cacao",    code = "recC", has_selection = TRUE),
  list(label = "og",           code = "og",   has_selection = FALSE)
)

# section_label | response | file infix
sections <- list(
  list(label = "A", response = "rr_rich_mn", infix = ""),
  list(label = "B", response = "raw_rich",   infix = "rr")
)

# ---- apply the RUN_SLICES / RUN_SECTIONS selection ----
if (!identical(RUN_SLICES, "all"))
  slices <- Filter(function(s) s$code %in% RUN_SLICES, slices)
if (!identical(RUN_SECTIONS, "all"))
  sections <- Filter(function(s) s$label %in% RUN_SECTIONS, sections)
if (!length(slices))
  stop("RUN_SLICES matched no subsets — use codes rec / recP / recC / og, or 'all'.")
if (!length(sections))
  stop("RUN_SECTIONS matched no sections — use 'A', 'B', or 'all'.")

# tag for output filenames so a partial run never clobbers a full-run CSV
run_tag <- paste(vapply(slices, `[[`, "", "code"), collapse = "-")
if (!identical(RUN_SECTIONS, "all")) run_tag <- paste0(run_tag, "_", RUN_SECTIONS)

# open the console tee (split = both file and console)
if (TEE_CONSOLE_TO_FILE) {
  report_path <- file.path(out, paste0("allmodels_report_", run_tag, ".txt"))
  sink(report_path, split = TRUE)
  # if the script errors mid-run, call sink() once at the prompt to reset output
}

# ------------------------------------------------------------------ #
# Helpers                                                             #
# ------------------------------------------------------------------ #

# prefix stem on disk, e.g. ants_rec  or  ants_rec_rr
stem_of <- function(tx, code, infix)
  paste(c(tx, code, if (nzchar(infix)) infix else NULL), collapse = "_")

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
      hit <- regmatches(v, regexpr("[0-9]+$", v))   # "bats_rec_2" -> "2"
      if (length(hit)) return(hit)
    }
  }
  NA_character_
}

# which model numbers actually exist on disk for this stem
models_present <- function(stem) {
  hits <- list.files(mods, pattern = paste0("^", stem, "_[0-9]+\\.rds$"))
  if (!length(hits)) return(integer(0))
  nums <- as.integer(sub(paste0("^", stem, "_([0-9]+)\\.rds$"), "\\1", hits))
  sort(nums)
}

# print a saved loo_compare table
print_loo <- function(stem, label, has_selection) {
  cat("\n-- loo_compare (saved Stage-1 table): ", label, " --\n", sep = "")
  if (!has_selection) {
    cat("  [ OG: M4 only — no Stage-1 LOO selection by design ]\n"); return(invisible())
  }
  path <- file.path(ms, paste0(stem, "_stage1_loo.csv"))
  if (file.exists(path)) print(read.csv(path, stringsAsFactors = FALSE), row.names = FALSE)
  else cat("  [ ", basename(path), " not found ]\n", sep = "")
}

# tidy bayes_R2 -> long data.frame (one row per response component)
tidy_r2 <- function(fit, tx, slice_label, section_label, response, m, winner_int) {
  r2 <- tryCatch(bayes_R2(fit), error = function(e) NULL)
  if (is.null(r2)) return(data.frame(
    taxon = tx, slice = slice_label, section = section_label, response = response,
    model = paste0("M", m), is_winner = !is.na(winner_int) && m == winner_int,
    response_component = NA_character_, R2_estimate = NA_real_,
    R2_est_error = NA_real_, R2_Q2.5 = NA_real_, R2_Q97.5 = NA_real_,
    r2_note = "bayes_R2 failed", stringsAsFactors = FALSE, row.names = NULL))
  df <- as.data.frame(r2)
  data.frame(
    taxon = tx, slice = slice_label, section = section_label, response = response,
    model = paste0("M", m), is_winner = !is.na(winner_int) && m == winner_int,
    response_component = rownames(df),
    R2_estimate  = round(df[["Estimate"]],  4),
    R2_est_error = round(df[["Est.Error"]], 4),
    R2_Q2.5      = round(df[["Q2.5"]],  4),
    R2_Q97.5     = round(df[["Q97.5"]], 4),
    r2_note      = NA_character_,
    stringsAsFactors = FALSE, row.names = NULL
  )
}

# ------------------------------------------------------------------ #
# Main loop                                                           #
# ------------------------------------------------------------------ #

r2_rows <- list()

for (sl in slices) {
  for (sec in sections) {
    
    cat("\n\n##############################################################\n")
    cat("##  ALL-MODELS REPORT — ", sl$label, " — section ", sec$label,
        " (", sec$response, ")\n", sep = "")
    cat("##############################################################\n")
    
    for (tx in taxa_all) {
      stem   <- stem_of(tx, sl$code, sec$infix)
      winner <- read_winner(file.path(ms, paste0(stem, "_stage1_winner.csv")))
      winner_int <- suppressWarnings(as.integer(winner))
      
      present <- models_present(stem)
      if (!length(present)) next   # this taxon not fitted for this slice/section
      
      cat("\n================ ", tx, " | ", sl$label, " | ", sec$response,
          " | winner = ", ifelse(is.na(winner), "?", paste0("M", winner)),
          " ================\n", sep = "")
      
      print_loo(stem, paste(tx, sl$label, sec$label), sl$has_selection)
      
      for (m in present) {
        f <- file.path(mods, paste0(stem, "_", m, ".rds"))
        fit <- tryCatch(readRDS(f), error = function(e) NULL)
        if (is.null(fit)) { cat("\n  [ M", m, ": load failed ]\n", sep = ""); next }
        
        hdr <- sprintf("%s | %s | %s | Model M%d%s",
                       tx, sl$label, sec$response, m,
                       if (!is.na(winner_int) && m == winner_int) "  (winner)" else "")
        
        if (PRINT_SUMMARIES) {
          cat("\n----- ", hdr, " -----\n", sep = "")
          print(summary(fit))
        }
        if (WRITE_SUMMARIES) {
          txt <- file.path(sumdir, paste0(stem, "_M", m, "_summary.txt"))
          capture.output({
            cat(hdr, "\n\n"); print(summary(fit))
            cat("\n--- bayes_R2 ---\n")
            print(tryCatch(bayes_R2(fit), error = function(e) conditionMessage(e)))
          }, file = txt)
        }
        
        r2 <- tidy_r2(fit, tx, sl$label, sec$label, sec$response, m, winner_int)
        if (PRINT_SUMMARIES && !is.null(r2)) {
          cat("\n  bayes_R2 (M", m, "):\n", sep = "")
          print(r2[, c("response_component", "R2_estimate", "R2_Q2.5", "R2_Q97.5")],
                row.names = FALSE)
        }
        r2_rows[[length(r2_rows) + 1]] <- r2
        
        rm(fit); gc(verbose = FALSE)
      }
    }
  }
}

# ------------------------------------------------------------------ #
# Combined R2 tables                                                  #
# ------------------------------------------------------------------ #

r2_all <- if (length(r2_rows)) do.call(rbind, r2_rows) else NULL

cat("\n\n=========== bayes_R2 — ALL models, ALL slices/sections (long) ===========\n")
if (!is.null(r2_all)) print(r2_all, row.names = FALSE) else cat("  (no R2 rows)\n")

if (!is.null(r2_all)) {
  compact <- r2_all[grepl("rich|abund", r2_all$response_component, ignore.case = TRUE),
                    c("taxon","slice","section","model","is_winner",
                      "response_component","R2_estimate")]
  cat("\n=========== compact: richness & abundance R2 per model ===========\n")
  print(compact, row.names = FALSE)
  
  csv_path <- file.path(out, paste0("step06_allmodels_bayes_r2_", run_tag, ".csv"))
  write.csv(r2_all, csv_path, row.names = FALSE)
  cat("\nWritten: ", csv_path, "\n", sep = "")
}

if (WRITE_SUMMARIES)
  cat("Summaries written under: ", sumdir, "\n", sep = "")
cat("\nDone (", run_tag, ").\n", sep = "")

if (TEE_CONSOLE_TO_FILE) {
  cat("Full console report saved to: ", report_path, "\n", sep = "")
  sink()
}
