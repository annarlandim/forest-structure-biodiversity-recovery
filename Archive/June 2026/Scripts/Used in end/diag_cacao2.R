suppressPackageStartupMessages({library(brms); library(here)})

taxa_c <- c("bact","bats","bees","dbtl","f_birds","frogs","g_mmls","ll_art","moths","noc_insc","sdlngs","sbtl","ants","g_birds")

for (tx in taxa_c) {
  f1  <- here(paste0("Output/Models/", tx, "_c_1.rds"))
  frr <- here(paste0("Output/Models/", tx, "_c_rr_1.rds"))
  n1  <- if (file.exists(f1))  nobs(readRDS(f1))  else NA
  nrr <- if (file.exists(frr)) nobs(readRDS(frr)) else NA
  cat(sprintf("%-12s  SecA=%s  SecB=%s\n", tx,
              if (is.na(n1)) "MISSING" else n1,
              if (is.na(nrr)) "MISSING" else nrr))
}
