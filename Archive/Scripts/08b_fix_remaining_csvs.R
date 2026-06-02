###############################################################
## Targeted fix for CSVs missed / corrupted by 08_reemit    ##
## --------------------------------------------------------- ##
## Problems found:                                           ##
##  frogs_a_bayes_r2    — was semicolon; re-emit corrupted   ##
##  sdlngs_a_bayes_r2   — same                               ##
##  noc_insc_a_stage1_winner — still semicolon (re-emit      ##
##                             errored before reaching it)   ##
##  noc_insc_a_stage2_loo   — still old unnamed-col format   ##
##  noc_insc_a_bayes_r2     — still old unnamed-col format   ##
##                                                           ##
## Strategy:                                                 ##
##  - R² files with corrupted content → reload winner model  ##
##    from disk, recompute bayes_R2()                        ##
##  - noc_insc winner → re-read with sep=";", clean, write   ##
##  - noc_insc stage2/R² still in old format → simple rename ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(here)
})

sel_dir   <- here("Output/model_selection")
model_dir <- here("Output/Models")

# ------------------------------------------------------------------ #
# Helper: write a bayes_R2 CSV from a loaded model                    #
# ------------------------------------------------------------------ #
write_r2 <- function(fit, pfx) {
  r2_df <- as.data.frame(bayes_R2(fit))
  out   <- cbind(response = rownames(r2_df), r2_df)
  path  <- file.path(sel_dir, paste0(pfx, "_bayes_r2.csv"))
  write.csv(out, path, row.names = FALSE)
  cat("  wrote:", basename(path), "\n")
}

# ------------------------------------------------------------------ #
# 1. frogs_a_bayes_r2 — reload winner model and recompute R²          #
# ------------------------------------------------------------------ #
cat("\n[frogs_a] recomputing bayes_R2 from winner model...\n")
fw <- read.csv(file.path(sel_dir, "frogs_a_stage1_winner.csv"),
               stringsAsFactors = FALSE)
frogs_winner <- as.character(fw$winner_number[1])
cat("  winner model:", frogs_winner, "\n")
frogs_fit <- readRDS(file.path(model_dir, paste0("frogs_a_", frogs_winner, ".rds")))
write_r2(frogs_fit, "frogs_a")

# ------------------------------------------------------------------ #
# 2. sdlngs_a_bayes_r2 — reload winner model and recompute R²         #
# ------------------------------------------------------------------ #
cat("\n[sdlngs_a] recomputing bayes_R2 from winner model...\n")
sw <- read.csv(file.path(sel_dir, "sdlngs_a_stage1_winner.csv"),
               stringsAsFactors = FALSE)
sdlngs_winner <- as.character(sw$winner_number[1])
cat("  winner model:", sdlngs_winner, "\n")
sdlngs_fit <- readRDS(file.path(model_dir, paste0("sdlngs_a_", sdlngs_winner, ".rds")))
write_r2(sdlngs_fit, "sdlngs_a")

# ------------------------------------------------------------------ #
# 3. noc_insc_a_stage1_winner — still semicolon-delimited             #
# ------------------------------------------------------------------ #
cat("\n[noc_insc_a] fixing stage1_winner (semicolon -> comma)...\n")
nw_path <- file.path(sel_dir, "noc_insc_a_stage1_winner.csv")
nw_raw  <- read.csv(nw_path, sep = ";", stringsAsFactors = FALSE)

# Remove trailing empty rows (all NA or empty)
nw_clean <- nw_raw[!is.na(nw_raw$winner) & nw_raw$winner != "", ]

# Drop any trailing empty columns (named "" or V9 / V10 etc.)
keep_cols <- c("winner", "winner_number", "reason",
               "top_elpd_model", "top_elpd_has_both_pathways",
               "stage2_base_differs_from_top",
               "elpd_diff_vs_next", "se_diff_vs_next")
nw_clean <- nw_clean[, intersect(keep_cols, names(nw_clean)), drop = FALSE]

write.csv(nw_clean, nw_path, row.names = FALSE)
cat("  wrote:", basename(nw_path), "\n")
cat("  content:\n"); print(nw_clean)

# ------------------------------------------------------------------ #
# 4. noc_insc_a_stage2_loo — old unnamed-column format                #
# ------------------------------------------------------------------ #
cat("\n[noc_insc_a] fixing stage2_loo (add model column)...\n")
s2_path <- file.path(sel_dir, "noc_insc_a_stage2_loo.csv")
s2_df   <- read.csv(s2_path, check.names = FALSE, stringsAsFactors = FALSE)
names(s2_df)[1] <- "model"
write.csv(s2_df, s2_path, row.names = FALSE)
cat("  wrote:", basename(s2_path), "\n")

# ------------------------------------------------------------------ #
# 5. noc_insc_a_bayes_r2 — reload winner model and recompute R²       #
#    (old unnamed-col format; recompute to be safe & consistent)      #
# ------------------------------------------------------------------ #
cat("\n[noc_insc_a] recomputing bayes_R2 from winner model...\n")
noc_winner <- as.character(nw_clean$winner_number[1])
cat("  winner model:", noc_winner, "\n")
noc_fit <- readRDS(file.path(model_dir, paste0("noc_insc_a_", noc_winner, ".rds")))
write_r2(noc_fit, "noc_insc_a")

# ================================================================== #
# Final verification pass on the five fixed files                     #
# ================================================================== #
cat("\n\n=== Verification of fixed files ===\n")

check_files <- c(
  "frogs_a_bayes_r2.csv", "sdlngs_a_bayes_r2.csv",
  "noc_insc_a_stage1_winner.csv", "noc_insc_a_stage2_loo.csv",
  "noc_insc_a_bayes_r2.csv"
)

expected_first_col <- c(
  "frogs_a_bayes_r2.csv"         = "response",
  "sdlngs_a_bayes_r2.csv"        = "response",
  "noc_insc_a_stage1_winner.csv" = "winner",
  "noc_insc_a_stage2_loo.csv"    = "model",
  "noc_insc_a_bayes_r2.csv"      = "response"
)

for (f in check_files) {
  path <- file.path(sel_dir, f)
  df   <- tryCatch(
    read.csv(path, stringsAsFactors = FALSE),
    error = function(e) { cat(sprintf("  READ ERROR %s: %s\n", f, conditionMessage(e))); NULL }
  )
  if (is.null(df)) next
  exp_col <- expected_first_col[f]
  first_c <- names(df)[1]
  semi_in_vals <- any(sapply(df, function(col) any(grepl(";", as.character(col), fixed=TRUE))))
  status <- if (first_c == exp_col && !semi_in_vals && nrow(df) >= 1) "OK" else "PROBLEM"
  cat(sprintf("  %-40s %s  (first_col='%s', nrow=%d, semi_in_vals=%s)\n",
              f, status, first_c, nrow(df), semi_in_vals))
}

cat("\n=== 08b_fix_remaining_csvs.R DONE ===\n")
