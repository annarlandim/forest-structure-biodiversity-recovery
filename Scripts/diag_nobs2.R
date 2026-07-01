suppressPackageStartupMessages({ library(brms); library(here) })

get_nobs <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  tryCatch(nobs(readRDS(path)), error = function(e) NA_integer_)
}

## ── 1. Missing saturated nobs for subset "c": f_birds, g_birds, g_mmls ──────
cat("=== Saturated nobs — subset c, missing taxa ===\n")
for (tx in c("f_birds","g_birds","g_mmls")) {
  for (sec in c("A","B")) {
    if (sec == "A" && tx == "g_birds") next   # sec_a_skip
    infix <- if (sec == "B") "_rr" else ""
    f <- here(paste0("Output/Models/", tx, "_c", infix, "_1.rds"))
    n <- get_nobs(f)
    cat(sprintf("  %-10s SecA/B=%s  nobs=%s\n", tx,
                sec, if (is.na(n)) "MISSING" else n))
  }
}

## ── 2. Restricted nobs for ALL subset "c" cells already fitted ────────────────
cat("\n=== Restricted nobs — subset c (all fitted files) ===\n")
rest_files <- list.files(here("Output/Models/restricted"),
                         pattern = "_c(_rr)?_R\\.rds$", full.names = TRUE)
for (f in sort(rest_files)) {
  n <- get_nobs(f)
  cat(sprintf("  %-35s  nobs=%s\n", basename(f), if (is.na(n)) "ERROR" else n))
}

## ── 3. recC saturated and restricted nobs ────────────────────────────────────
cat("\n=== recC — saturated vs restricted nobs ===\n")
all_taxa <- c("ants","bact","bats","bees","dbtl","f_birds","frogs",
              "g_birds","g_mmls","ll_art","moths","noc_insc","sbtl","sdlngs")
sec_a_skip <- c("ants","g_birds")
for (tx in all_taxa) {
  for (sec in c("A","B")) {
    if (sec == "A" && tx %in% sec_a_skip) next
    infix <- if (sec == "B") "_rr" else ""
    sat_f  <- here(paste0("Output/Models_06/",        tx, "_recC", infix, "_1.rds"))
    rest_f <- here(paste0("Output/Models/restricted/", tx, "_recC", infix, "_R.rds"))
    n_sat  <- get_nobs(sat_f)
    n_rest <- get_nobs(rest_f)
    match  <- !is.na(n_sat) && !is.na(n_rest) && n_sat == n_rest
    cat(sprintf("  %-10s sec%s  sat=%s  rest=%s  match=%s\n",
                tx, sec,
                if (is.na(n_sat)) "?" else n_sat,
                if (is.na(n_rest)) "not_fitted" else n_rest,
                if (is.na(n_sat)||is.na(n_rest)) "?" else match))
  }
}
