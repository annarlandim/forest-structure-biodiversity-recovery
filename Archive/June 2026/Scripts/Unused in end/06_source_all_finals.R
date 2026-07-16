## Temporary: source all step-05 and step-06 consolidated scripts to confirm
## nothing breaks after step-06 archive cleanup (2026-06-04).
## Run once, then this script itself will be archived or deleted.

setwd("C:/Users/arebe/Senckenberg Dropbox/Anna Rebello Landim/GitHub/HH_synthesis")
source("renv/activate.R")
suppressPackageStartupMessages({ library(brms); library(dplyr); library(here) })

run_final <- function(path) {
  cat(sprintf("\n================================================================\n"))
  cat(sprintf("Sourcing: %s\n", basename(path)))
  cat(sprintf("================================================================\n"))
  tryCatch(
    source(path),
    error   = function(e) cat(sprintf("  ERROR: %s\n", conditionMessage(e))),
    warning = function(w) { cat(sprintf("  WARNING: %s\n", conditionMessage(w))); invokeRestart("muffleWarning") }
  )
  cat(sprintf("--- %s complete ---\n", basename(path)))
}

scripts <- c(
  here("Scripts/05_SEMs_data_all_final.R"),
  here("Scripts/05_SEMs_pasture_final.R"),
  here("Scripts/05_SEMs_cacao_final.R"),
  here("Scripts/05_verify_consolidation.R"),
  here("Scripts/06_SEMs_rec_combined_final.R"),
  here("Scripts/06_SEMs_rec_pasture_final.R"),
  here("Scripts/06_SEMs_rec_cacao_final.R"),
  here("Scripts/06_SEMs_og_final.R"),
  here("Scripts/06_verify_consolidation_06.R")
)

for (s in scripts) run_final(s)

cat("\n================================================================\n")
cat("All nine final scripts sourced — check above for any ERROR lines.\n")
cat("================================================================\n")
