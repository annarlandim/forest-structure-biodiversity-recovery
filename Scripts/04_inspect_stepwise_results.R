###############################################################################
## Scripts/04_inspect_stepwise_results.R
##
## Interactive helpers for inspecting the selected SEM per
## taxon × dataset × richness-measure × RegTime-flag combination.
##
## Usage at the R console:
##   source(here::here("Scripts/04_inspect_stepwise_results.R"))
##   tags_completed                              # what's available
##   show_selected("bees", "p", "rar", "nort")   # full summary + R²
##   m <- load_selected("bees", "p", "rar", "nort")
###############################################################################

## ── Master log: latest row per taxon × section ──────────────────────────────
## run_summary.csv accumulates across runs — errored rows from the first run
## sit above the completed rows from the resumed run. Keep only the latest
## entry per tag so failures get overridden by their later successes.

run_summary <- read.csv(
  here("Output/model_selection_stepwise/run_summary.csv"),
  stringsAsFactors = FALSE
)

tags_completed <- run_summary %>%
  mutate(timestamp = as.POSIXct(timestamp)) %>%
  group_by(taxon, ds, rich, rt) %>%
  slice_max(timestamp, n = 1) %>%
  ungroup() %>%
  filter(status == "completed") %>%
  select(taxon, ds, rich, rt, selected_step) %>%
  arrange(ds, rich, rt, taxon)

## NOTE: dbtl_a_rar_nort (Section 1 verification) is intentionally absent here
## because its older guard code bypassed append_summary(). Its RDS files and
## result CSVs are intact under the usual paths — load it directly:
##   readRDS(here("Output/Models_stepwise/dbtl_a_rar_nort_step3.rds"))

## ── Resolve the path to a selected model ────────────────────────────────────

selected_model_path <- function(taxon, ds, rich, rt) {
  i <- which(tags_completed$taxon == taxon &
               tags_completed$ds    == ds    &
               tags_completed$rich  == rich  &
               tags_completed$rt    == rt)
  if (length(i) == 0) {
    stop(sprintf("No completed entry for %s_%s_%s_%s", taxon, ds, rich, rt))
  }
  here("Output/Models_stepwise",
       sprintf("%s_%s_%s_%s_step%d.rds",
               taxon, ds, rich, rt, tags_completed$selected_step[i]))
}

## ── Load the selected brmsfit ───────────────────────────────────────────────

load_selected <- function(taxon, ds, rich, rt) {
  readRDS(selected_model_path(taxon, ds, rich, rt))
}

## ── Print full summary + R² for one selected model ──────────────────────────

show_selected <- function(taxon, ds, rich, rt) {
  m <- load_selected(taxon, ds, rich, rt)
  cat(sprintf("\n=== %s_%s_%s_%s  (selected at step %d) ===\n",
              taxon, ds, rich, rt,
              tags_completed$selected_step[
                tags_completed$taxon == taxon &
                  tags_completed$ds    == ds    &
                  tags_completed$rich  == rich  &
                  tags_completed$rt    == rt]))
  print(summary(m))
  cat("\nBayes R²:\n")
  print(bayes_R2(m))
  invisible(m)
}

tags_completed

ants_c_raw_nort <- show_selected("ants", "c", "raw", "nort")
ants_c_raw_nort_2 <- readRDS("Output/Models_stepwise/ants_c_raw_nort_step1.rds")
ants_c_raw_nort <- add_criterion(ants_c_raw_nort, "loo")
ants_c_raw_nort_2 <- add_criterion(ants_c_raw_nort_2, "loo")
loo_compare(ants_c_raw_nort, ants_c_raw_nort_2)
summary(ants_c_raw_nort_2)

bact_c_raw_nort <- show_selected("bact", "c", "raw", "nort")
bats_c_raw_nort <- show_selected("bats", "c", "raw", "nort")
bees_c_raw_nort <- show_selected("bees", "c", "raw", "nort")
dbtl_c_raw_nort <- show_selected("dbtl", "c", "raw", "nort")
sbtl_c_raw_nort <- show_selected("sbtl", "c", "raw", "nort")
frogs_c_raw_nort <- show_selected("frogs", "c", "raw", "nort")
fbirds_c_raw_nort <- show_selected("f_birds", "c", "raw", "nort")
gbirds_c_raw_nort <- show_selected("g_birds", "c", "raw", "nort")
gmmls_c_raw_nort <- show_selected("g_mmls", "c", "raw", "nort")
moths_c_raw_nort <- show_selected("moths", "c", "raw", "nort")
llart_c_raw_nort <- show_selected("ll_art", "c", "raw", "nort")
nocin_c_raw_nort <- show_selected("noc_insc", "c", "raw", "nort")
sdlngs_c_raw_nort <- show_selected("sdlngs", "c", "raw", "nort")

# Checking which ones ended with "significantly worse" which might have stopped before they should:

log_lines <- readLines(here("Output/stepwise_run.log"))
log_lines[grep("STOP \\(significantly worse\\)", log_lines)]

log_lines2 <- readLines(here("Output/stepwise_run2.log"))
log_lines2[grep("STOP \\(significantly worse\\)", log_lines2)]


## For every taxon×section where the loop terminated via LOO-stop (i.e.
## the buggy `lc_print_stop` could have fired in the wrong direction),
## load the selected step and the rejected next step, run loo_compare with
## named models, and classify the STOP as:
##
##   "correct"  — rejected (simpler) model was meaningfully WORSE; revert OK
##   "bug"      — rejected (simpler) model was meaningfully BETTER; revert WRONG
##   "tied"     — models indistinguishable; revert kept the more complex one
##                (defensible but not parsimony-optimal)
##   "clean"    — no rejected step file; loop ended via all-paths-protected
##
## Writes Output/model_selection_stepwise/stop_diagnosis.csv

run_summary <- read.csv(
  here("Output/model_selection_stepwise/run_summary.csv"),
  stringsAsFactors = FALSE
)

## Latest completed entry per tag
completed <- run_summary %>%
  mutate(timestamp = as.POSIXct(timestamp)) %>%
  group_by(taxon, ds, rich, rt) %>%
  slice_max(timestamp, n = 1) %>%
  ungroup() %>%
  filter(status == "completed") %>%
  arrange(ds, rich, rt, taxon)

## ── Per-tag diagnosis ────────────────────────────────────────────────────────
diagnose_one <- function(taxon, ds, rich, rt, selected_step) {
  tag       <- paste(taxon, ds, rich, rt, sep = "_")
  prev_path <- here("Output/Models_stepwise",
                    sprintf("%s_step%d.rds", tag, selected_step))
  next_path <- here("Output/Models_stepwise",
                    sprintf("%s_step%d.rds", tag, selected_step + 1L))
  
  if (!file.exists(next_path)) {
    cat(sprintf("[clean]   %s — no rejected step file\n", tag))
    return(data.frame(
      tag = tag, selected_step = selected_step,
      classification = "clean", elpd_diff = NA, se_diff = NA,
      stringsAsFactors = FALSE
    ))
  }
  
  prev_fit <- readRDS(prev_path)
  new_fit  <- readRDS(next_path)
  
  ## Attach LOO if missing
  if (is.null(prev_fit$criteria$loo))
    prev_fit <- add_criterion(prev_fit, "loo", moment_match = TRUE)
  if (is.null(new_fit$criteria$loo))
    new_fit  <- add_criterion(new_fit, "loo", moment_match = TRUE)
  
  ## Pass as named list so rownames are interpretable
  lc <- loo_compare(list(prev = loo(prev_fit), new = loo(new_fit)))
  
  row1     <- rownames(lc)[1]   # better
  row2     <- rownames(lc)[2]   # worse
  d        <- abs(lc[2, "elpd_diff"])
  se       <- lc[2, "se_diff"]
  meaningful <- d > 2 * se
  
  classification <- if (!meaningful) {
    "tied"
  } else if (row1 == "new") {
    "bug"           # simpler model was better — buggy revert
  } else {
    "correct"       # simpler model was worse — correct revert
  }
  
  cat(sprintf("[%s] %s  better=%s, |d|=%.2f, 2se=%.2f\n",
              classification, tag, row1, d, 2 * se))
  
  data.frame(
    tag = tag, selected_step = selected_step,
    classification = classification,
    better_model = row1,
    elpd_diff = d, se_diff = se,
    stringsAsFactors = FALSE
  )
}

## ── Run diagnostic across all completed tags ─────────────────────────────────
out <- lapply(seq_len(nrow(completed)), function(i) {
  r <- completed[i, ]
  diagnose_one(r$taxon, r$ds, r$rich, r$rt, r$selected_step)
})
out <- bind_rows(out)

cat("\n=== Summary ===\n")
print(table(out$classification))

out_path <- here("Output/model_selection_stepwise/stop_diagnosis.csv")
write.csv(out, out_path, row.names = FALSE)
cat(sprintf("\nSaved: %s\n", out_path))