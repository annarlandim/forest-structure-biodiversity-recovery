###############################################################
## Re-run sdlngs pasture pipeline                            ##
## Previous run errored at Stage 2 Model 2_6 (H2_only)      ##
## due to R worker connection drop — not a fit failure.      ##
## Shape prior: gamma(2, 0.9695) (settled attempt 1 in       ##
## 10_SEMs_pasture.R Section 2).                             ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline.R"))

# ================================================================== #
# DATA CONSTRUCTION (verbatim from 10_SEMs_pasture.R)                 #
# ================================================================== #
resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, DeltaIndex2,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0),
      R_RegTime   = dense_rank(RegTime)
    )
}, resp_data, names(resp_data))

data_pasture <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active cacao",
                               "cacao regeneration early",
                               "cacao regeneration late"))
}, resp_data, names(resp_data))

data_pasture <- lapply(data_pasture, function(df) {
  df %>% mutate(
    R_RegTime_s    = scale(R_RegTime)[, 1],
    PMeanIndex1_s  = scale(PMeanIndex1)[, 1],
    PDeltaIndex1_s = scale(PDeltaIndex1)[, 1],
    abundance_s    = scale(abundance)[, 1]
  )
})

dat <- data_pasture[["sdlngs"]]
cat(sprintf("sdlngs pasture: n=%d, zeros=%d (%.0f%%)\n",
            nrow(dat), sum(dat$abundance == 0),
            100 * mean(dat$abundance == 0)))

# ================================================================== #
# Pareto-k helper                                                      #
# ================================================================== #
pk_report <- function(fit, label) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(label = label, n_warn = NA, n_bad = NA, max_k = NA))
  pk <- loo_obj$diagnostics$pareto_k
  list(label  = label,
       n_ok   = sum(pk < 0.5,             na.rm = TRUE),
       n_warn = sum(pk >= 0.5 & pk < 0.7, na.rm = TRUE),
       n_bad  = sum(pk >= 0.7,             na.rm = TRUE),
       max_k  = round(max(pk, na.rm = TRUE), 3))
}

# ================================================================== #
# FULL PIPELINE                                                         #
# ================================================================== #
cat("\n=== Running sdlngs pasture pipeline ===\n")
cat("family: zero_inflated_negbinomial\n")
cat("shape_prior: gamma(2, 0.9695)  [settled attempt 1]\n\n")

result <- tryCatch(
  run_sem_pipeline(
    taxon_name   = "sdlngs",
    dat          = dat,
    dataset_code = "p",
    abun_family  = zero_inflated_negbinomial(),
    shape_prior  = "gamma(2, 0.9695)",
    cores = 4L, chains = 4L, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** PIPELINE ERROR: %s ***\n", conditionMessage(e)))
    NULL
  }
)

if (is.null(result)) {
  cat("\nsdlngs rerun FAILED.\n")
  quit(status = 1)
}

# ================================================================== #
# INLINE DIAGNOSTICS                                                   #
# ================================================================== #
cat("\n[sdlngs_p] Pareto-k summary:\n")
for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
  pk <- pk_report(result$s1_fits[[nm]], nm)
  cat(sprintf("  Stage1 %-6s: ok=%d  warn(0.5-0.7)=%d  bad(>0.7)=%d  max_k=%s\n",
              nm, pk$n_ok, pk$n_warn, pk$n_bad,
              if (is.na(pk$max_k)) "NA" else sprintf("%.3f", pk$max_k)))
}
for (nm in c("winner","h1","h2")) {
  fit_obj <- result$s2_fits[[nm]]
  if (!is.null(fit_obj)) {
    pk <- pk_report(fit_obj, nm)
    cat(sprintf("  Stage2 %-6s: ok=%d  warn(0.5-0.7)=%d  bad(>0.7)=%d  max_k=%s\n",
                nm, pk$n_ok, pk$n_warn, pk$n_bad,
                if (is.na(pk$max_k)) "NA" else sprintf("%.3f", pk$max_k)))
  }
}

cat(sprintf("\nsdlngs_p | Stage 1 winner: Model %s\n", result$winner))

cat("\nsdlngs_p | Stage 2 loo_compare:\n")
s2_df <- as.data.frame(result$s2_comp)
print(s2_df[, c("elpd_diff","se_diff"), drop = FALSE])

cat("\n=== 10b_sdlngs_pasture_rerun.R DONE ===\n")
