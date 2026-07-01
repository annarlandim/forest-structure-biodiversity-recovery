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
  
  csv_path <- file.path(out, "step06_allmodels_bayes_r2.csv")
  write.csv(r2_all, csv_path, row.names = FALSE)
  cat("\nWritten: ", csv_path, "\n", sep = "")
}

if (WRITE_SUMMARIES)
  cat("Summaries written under: ", sumdir, "\n", sep = "")
cat("\nDone.\n")