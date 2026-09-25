##########################################################################
## Old-growth pipeline -- Step 2c: pareto-k diagnostics across all fitted
## models (8 taxa x 2 equations = 16 models). Full pass, not just spot
## checks -- at n=17, an unmistakable-looking effect can still be driven by
## one or two high-leverage points, as several taxa in the earlier (now
## superseded) pass demonstrated.
##########################################################################

suppressPackageStartupMessages({library(dplyr); library(brms); library(loo); library(purrr); library(tibble)})

ckpt_dir <- "Output/OldGrowth/Step1_results/checkpoints"
og_data  <- readRDS("Output/OldGrowth/Step1_results/og_data.rds")

taxa_in <- c("ants", "bats", "bees", "dbtl", "sbtl", "f_birds", "g_mmls", "moths")
rich_mediator_log <- c("g_mmls", "moths")
rich_family <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")

abund_ckpt <- setNames(paste0("abund_", taxa_in, "_negbinomial.rds"), taxa_in)
abund_ckpt["moths"] <- "abund_moths_negbinomial_regprior.rds"  # see 01_family_form_calibration.R
rich_ckpt <- setNames(
  ifelse(taxa_in %in% rich_mediator_log,
         paste0("rich_", taxa_in, "_logmediator.rds"),
         paste0("rich_", taxa_in, "_", rich_family[taxa_in], ".rds")),
  taxa_in
)

check_one <- function(tx, eq, ckpt_file) {
  fit <- readRDS(file.path(ckpt_dir, ckpt_file))
  l <- loo(fit)
  ks <- l$diagnostics$pareto_k
  df <- og_data[[tx]]
  max_k <- max(ks)
  n_ok_bad   <- sum(ks > 0.5 & ks <= 0.7)
  n_bad      <- sum(ks > 0.7 & ks <= 1)
  n_verybad  <- sum(ks > 1)
  cat(sprintf("%-10s %-10s max_k=%.3f  n(0.5-0.7]=%d  n(0.7-1]=%d  n(>1)=%d\n",
              tx, eq, max_k, n_ok_bad, n_bad, n_verybad))
  if (max_k > 0.5) {
    idx <- which(ks > 0.5)
    for (i in idx) {
      cat(sprintf("    -> Plot_ID=%s  pareto_k=%.3f  abundance=%s  raw_rich=%s  Mean=%.3f  Delta=%.3f\n",
                   df$Plot_ID[i], ks[i], df$abundance[i], df$raw_rich[i], df$OG_MeanIndex1[i], df$OG_DeltaIndex1[i]))
    }
  }
  tibble(taxon = tx, equation = eq, max_k = max_k, n_ok_bad = n_ok_bad, n_bad = n_bad, n_verybad = n_verybad,
         flagged_plots = if (max_k > 0.7) paste(df$Plot_ID[ks > 0.7], collapse = ",") else NA_character_)
}

cat("=== PARETO-K DIAGNOSTICS, ALL", 2 * length(taxa_in), "MODELS ===\n\n")
summary_tbl <- map_dfr(taxa_in, function(tx) {
  bind_rows(
    check_one(tx, "abundance", abund_ckpt[[tx]]),
    check_one(tx, "richness",  rich_ckpt[[tx]])
  )
})

cat("\n\n=== SUMMARY TABLE (sorted by max_k desc) ===\n")
print(as.data.frame(summary_tbl %>% arrange(desc(max_k))))

saveRDS(summary_tbl, "Output/OldGrowth/Step2_results/pareto_k_summary.rds")
write.csv(summary_tbl, "Output/OldGrowth/Step2_results/pareto_k_summary.csv", row.names = FALSE)

cat("\n\nModels needing leave-one-out refit (max_k > 0.7):\n")
print(summary_tbl %>% filter(max_k > 0.7) %>% select(taxon, equation, max_k, flagged_plots))
