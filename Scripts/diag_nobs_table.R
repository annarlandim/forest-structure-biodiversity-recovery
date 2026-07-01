suppressPackageStartupMessages({ library(brms); library(here) })

get_nobs <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  tryCatch(nobs(readRDS(path)), error = function(e) NA_integer_)
}

all_taxa <- c("ants","bact","bats","bees","dbtl","f_birds","frogs",
              "g_birds","g_mmls","ll_art","moths","noc_insc","sbtl","sdlngs")
sec_a_skip <- c("ants","g_birds")   # no Section A for these two

rows <- list()

## ── subset "c" (step05 cacao) ────────────────────────────────────────────────
for (tx in all_taxa) {
  for (sec in c("A","B")) {
    if (sec == "A" && tx %in% sec_a_skip) next
    infix <- if (sec == "B") "_rr" else ""
    sat_f  <- here(paste0("Output/Models/",           tx, "_c", infix, "_1.rds"))
    rest_f <- here(paste0("Output/Models/restricted/", tx, "_c", infix, "_R.rds"))
    n_sat  <- get_nobs(sat_f)
    n_rest <- get_nobs(rest_f)
    rows[[length(rows)+1]] <- data.frame(
      taxon=tx, subset="c", section=sec,
      sat_nobs=n_sat, rest_nobs=n_rest,
      sat_exists=file.exists(sat_f), rest_exists=file.exists(rest_f),
      match=identical(n_sat, n_rest),
      stringsAsFactors=FALSE)
  }
}

## ── subset "recC" (step06 cacao regen) ───────────────────────────────────────
for (tx in all_taxa) {
  for (sec in c("A","B")) {
    if (sec == "A" && tx %in% sec_a_skip) next
    infix <- if (sec == "B") "_rr" else ""
    sat_f  <- here(paste0("Output/Models_06/",        tx, "_recC", infix, "_1.rds"))
    rest_f <- here(paste0("Output/Models/restricted/", tx, "_recC", infix, "_R.rds"))
    n_sat  <- get_nobs(sat_f)
    n_rest <- get_nobs(rest_f)
    rows[[length(rows)+1]] <- data.frame(
      taxon=tx, subset="recC", section=sec,
      sat_nobs=n_sat, rest_nobs=n_rest,
      sat_exists=file.exists(sat_f), rest_exists=file.exists(rest_f),
      match=identical(n_sat, n_rest),
      stringsAsFactors=FALSE)
  }
}

tbl <- do.call(rbind, rows)

## Print full table
cat("\n=== NOBS AUDIT: cacao cells (subset c and recC) ===\n\n")
cat(sprintf("%-10s %-6s %-7s  %-8s %-9s  %-6s  %s\n",
            "taxon","subset","section","sat_nobs","rest_nobs","match","needs_refit"))
cat(strrep("-", 65), "\n")
for (k in seq_len(nrow(tbl))) {
  r <- tbl[k,]
  needs <- if (!r$sat_exists) "NO_SAT" else if (!r$rest_exists) "not_yet_fitted" else if (!r$match) "YES" else "no"
  cat(sprintf("%-10s %-6s %-7s  %-8s %-9s  %-6s  %s\n",
              r$taxon, r$subset, r$section,
              if (is.na(r$sat_nobs)) "MISSING" else r$sat_nobs,
              if (is.na(r$rest_nobs)) "MISSING" else r$rest_nobs,
              r$match, needs))
}

cat("\n--- Summary ---\n")
cat("Cells needing refit (sat_nobs != rest_nobs):",
    sum(!tbl$match & tbl$sat_exists & tbl$rest_exists), "\n")
cat("Cells not yet fitted:", sum(tbl$sat_exists & !tbl$rest_exists), "\n")
cat("Cells with matched nobs (LOO valid):  ",
    sum(tbl$match & tbl$sat_exists & tbl$rest_exists), "\n")
