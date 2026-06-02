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
