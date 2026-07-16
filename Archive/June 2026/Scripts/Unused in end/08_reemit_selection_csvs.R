###############################################################
## Re-emit all data_all selection CSVs in consistent format  ##
## NO re-fitting: reads existing CSVs and rewrites them      ##
##                                                           ##
## Target schema for every taxon, every file type:          ##
##  stage1_loo : model,elpd_diff,se_diff,...                 ##
##  stage1_winner: winner,winner_number,reason,              ##
##                 top_elpd_model,top_elpd_has_both_pathways,##
##                 stage2_base_differs_from_top,             ##
##                 elpd_diff_vs_next,se_diff_vs_next         ##
##  stage2_loo : model,elpd_diff,se_diff,...                 ##
##  bayes_r2   : response,Estimate,Est.Error,Q2.5,Q97.5     ##
##                                                           ##
## Two naming eras in existing files:                        ##
##  (a) ants prototype  → "ants_fit_a_s_N" or               ##
##                         "ants_fit_a_s_N_M"                ##
##  (b) run_sem_pipeline → "fit_N" (stage1) or              ##
##                          "{pfx}_N[_M]" (stage2, winner)  ##
##                                                           ##
## Output normalises to "{pfx}_N[_M]" everywhere.           ##
###############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(here)
})

sel_dir <- here("Output/model_selection")

# ================================================================== #
# HELPER FUNCTIONS                                                     #
# ================================================================== #

# Read a write.csv-with-row.names file; rename the unnamed first
# column to the supplied name; optionally recode model name values.
read_rownm_csv <- function(filepath, first_col = "model", recode_fn = NULL) {
  df <- read.csv(filepath, check.names = FALSE, stringsAsFactors = FALSE)
  names(df)[1] <- first_col
  if (!is.null(recode_fn)) df[[first_col]] <- recode_fn(df[[first_col]])
  df
}

# Already-correct format (row.names = FALSE, named first col)
read_clean_csv <- function(filepath) {
  read.csv(filepath, check.names = FALSE, stringsAsFactors = FALSE)
}

# Write in the single canonical format
write_canon <- function(df, filepath) {
  write.csv(df, filepath, row.names = FALSE)
  cat("  wrote:", basename(filepath), "\n")
}

# ------------------------------------------------------------------ #
# Name-standardisation functions                                       #
# ------------------------------------------------------------------ #

# (a) ants prototype names  →  "ants_a_N[_M]"
# "ants_fit_a_s_2" → suffix after final "s_" = "2"
# "ants_fit_a_s_2_5" → suffix after "ants_fit_a_s_" = "2_5"
recode_ants <- function(x) {
  suffix <- sub("^ants_fit_a_s_", "", x)        # "1","2","2_5","2_6"
  paste0("ants_a_", suffix)
}

# (b) pipeline stage1 names  →  "{pfx}_N"
# "fit_1" → strip "fit_" → "1"; prepend pfx
recode_fit_prefix <- function(x, pfx) {
  suffix <- sub("^fit_", "", x, fixed = FALSE)  # "1","2","3","4"
  paste0(pfx, "_", suffix)
}

# ------------------------------------------------------------------ #
# Extract top-elpd model number from a stage1_loo data frame          #
# (after the model column has already been standardised)              #
# ------------------------------------------------------------------ #
top_model_num <- function(s1_df, pfx) {
  # Row with elpd_diff == 0 is the best model
  top_name <- s1_df$model[s1_df$elpd_diff == 0][1]
  sub(paste0("^", pfx, "_"), "", top_name, fixed = FALSE)
}

# ================================================================== #
# PER-TAXON PROCESSING                                                 #
# ================================================================== #

# Taxon list and era classification
taxa <- c("ants", "bats",
          "bees", "dbtl", "sbtl", "frogs", "ll_art", "moths",
          "bact", "f_birds", "g_birds", "g_mmls", "sdlngs", "noc_insc")
both_paths_valid <- c("1", "2", "4")   # models retaining both structural pathways

for (tx in taxa) {
  pfx <- paste0(tx, "_a")
  cat(sprintf("\n--- %s ---\n", pfx))

  # ---- 1. stage1_loo --------------------------------------------------
  f1 <- file.path(sel_dir, paste0(pfx, "_stage1_loo.csv"))

  if (tx == "ants") {
    # Prototype era: unnamed first col with ants_fit_a_s_N names
    s1_df <- read_rownm_csv(f1, "model", recode_fn = recode_ants)
  } else {
    # Pipeline era: unnamed first col with fit_N names
    s1_df <- read_rownm_csv(f1, "model",
                             recode_fn = function(x) recode_fit_prefix(x, pfx))
  }
  write_canon(s1_df, f1)

  # ---- 2. stage1_winner -----------------------------------------------
  fw <- file.path(sel_dir, paste0(pfx, "_stage1_winner.csv"))
  w_df <- read_clean_csv(fw)   # winner was written row.names=FALSE

  if (!"top_elpd_model" %in% names(w_df)) {
    # Old schema: ants or bats (missing the 3 discrepancy columns)
    top_num  <- top_model_num(s1_df, pfx)
    top_has  <- top_num %in% both_paths_valid
    win_num  <- as.character(w_df$winner_number[1])

    # Also fix the winner field for ants (was "ants_fit_a_s_2")
    if (tx == "ants") {
      w_df$winner <- paste0(pfx, "_", sub(".*_", "", w_df$winner))
    }

    w_df <- data.frame(
      winner        = w_df$winner,
      winner_number = w_df$winner_number,
      reason        = w_df$reason,
      top_elpd_model             = top_num,
      top_elpd_has_both_pathways = top_has,
      stage2_base_differs_from_top = (win_num != top_num),
      elpd_diff_vs_next = w_df$elpd_diff_vs_next,
      se_diff_vs_next   = w_df$se_diff_vs_next,
      stringsAsFactors  = FALSE
    )
  }
  write_canon(w_df, fw)

  # ---- 3. stage2_loo --------------------------------------------------
  f2 <- file.path(sel_dir, paste0(pfx, "_stage2_loo.csv"))

  if (tx == "ants") {
    s2_df <- read_rownm_csv(f2, "model", recode_fn = recode_ants)
  } else {
    # Stage2 names are already full pfx-based ("bats_a_2", "bees_a_1_5", …)
    # Only need to move the row-names column to a named "model" column.
    s2_df <- read_rownm_csv(f2, "model", recode_fn = NULL)
  }
  write_canon(s2_df, f2)

  # ---- 4. bayes_r2 ----------------------------------------------------
  fr <- file.path(sel_dir, paste0(pfx, "_bayes_r2.csv"))
  r2_df <- read_rownm_csv(fr, "response", recode_fn = NULL)
  write_canon(r2_df, fr)
}

# ================================================================== #
# VERIFICATION                                                         #
# ================================================================== #
cat("\n\n=== Verification ===\n")

expected_cols <- list(
  stage1_loo    = c("model","elpd_diff","se_diff","elpd_loo","se_elpd_loo",
                    "p_loo","se_p_loo","looic","se_looic"),
  stage1_winner = c("winner","winner_number","reason",
                    "top_elpd_model","top_elpd_has_both_pathways",
                    "stage2_base_differs_from_top",
                    "elpd_diff_vs_next","se_diff_vs_next"),
  stage2_loo    = c("model","elpd_diff","se_diff","elpd_loo","se_elpd_loo",
                    "p_loo","se_p_loo","looic","se_looic"),
  bayes_r2      = c("response","Estimate","Est.Error","Q2.5","Q97.5")
)

all_ok <- TRUE
for (tx in taxa) {
  pfx <- paste0(tx, "_a")
  for (suffix in c("stage1_loo", "stage1_winner", "stage2_loo", "bayes_r2")) {
    f <- file.path(sel_dir, paste0(pfx, "_", suffix, ".csv"))
    if (!file.exists(f)) {
      cat(sprintf("  MISSING: %s\n", basename(f))); all_ok <- FALSE; next
    }
    df <- tryCatch(
      read.csv(f, stringsAsFactors = FALSE),
      error = function(e) { cat(sprintf("  READ ERROR %s: %s\n", basename(f),
                                         conditionMessage(e))); NULL }
    )
    if (is.null(df)) { all_ok <- FALSE; next }

    exp_cols <- expected_cols[[suffix]]
    missing_c  <- setdiff(exp_cols, names(df))
    extra_c    <- setdiff(names(df), exp_cols)

    if (suffix %in% c("stage1_loo", "stage2_loo")) {
      # Extra columns (like X, X.1) are the main problem to catch
      bad <- length(extra_c) > 0 && any(grepl("^X", extra_c))
    } else {
      bad <- length(missing_c) > 0
    }
    if (bad || length(missing_c) > 0) {
      cat(sprintf("  SCHEMA MISMATCH %s: missing=[%s] extra=[%s]\n",
                  basename(f),
                  paste(missing_c, collapse=","),
                  paste(extra_c,   collapse=",")))
      all_ok <- FALSE
    }
  }
}

if (all_ok) {
  cat("All 56 CSVs readable with consistent schema.\n")
} else {
  cat("Some CSVs have issues — see above.\n")
}

cat("\n=== 08_reemit_selection_csvs.R DONE ===\n")
