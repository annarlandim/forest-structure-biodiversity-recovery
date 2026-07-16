###############################################################
## Re-run bact cacao pipeline                                ##
## Previous run errored at Stage 2 Model 1_5 (H1_only)      ##
## due to R worker connection drop — not a fit failure.      ##
## Stage 1 winner already confirmed: Model 1 (tie rule).     ##
## Family: lognormal (no shape prior).                        ##
## n = 12  *** PROVISIONAL ***                                ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline.R"))

# ================================================================== #
# DATA CONSTRUCTION (verbatim from 11_SEMs_cacao.R)                   #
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

data_cacao <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, CMeanIndex1, CDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(Treatment2 %in% c("active cacao",
                              "cacao regeneration early",
                              "cacao regeneration late"))
}, resp_data, names(resp_data))

data_cacao <- lapply(data_cacao, function(df) {
  df %>% mutate(
    R_RegTime_s    = scale(R_RegTime)[, 1],
    CMeanIndex1_s  = scale(CMeanIndex1)[, 1],
    CDeltaIndex1_s = scale(CDeltaIndex1)[, 1],
    abundance_s    = scale(abundance)[, 1]
  )
})

dat <- data_cacao[["bact"]]
cat(sprintf("bact cacao: n=%d\n", nrow(dat)))
cat(sprintf("  abundance: mean=%.3f  min=%.3f  max=%.3f\n",
            mean(dat$abundance), min(dat$abundance), max(dat$abundance)))

# ================================================================== #
# Pareto-k helper                                                      #
# ================================================================== #
pk_report <- function(fit, label) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(label = label, n_ok = NA, n_warn = NA, n_bad = NA, max_k = NA))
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
cat("\n=== Running bact cacao pipeline ===\n")
cat("family: lognormal  (no shape prior)\n")
cat("n=12  *** PROVISIONAL — results barely interpretable ***\n\n")

result <- tryCatch(
  run_sem_pipeline(
    taxon_name   = "bact",
    dat          = dat,
    dataset_code = "c",
    abun_family  = lognormal(),
    shape_prior  = NULL,
    cores = 4L, chains = 4L, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** PIPELINE ERROR: %s ***\n", conditionMessage(e)))
    NULL
  }
)

if (is.null(result)) {
  cat("\nbact cacao rerun FAILED.\n")
  quit(status = 1)
}

# ================================================================== #
# CONFIRM STAGE 2 FILES WRITTEN                                        #
# ================================================================== #
cat("\n[bact_c] Stage 2 file check:\n")
s2_files <- c("bact_c_1_5.rds", "bact_c_1_6.rds")
for (f in s2_files) {
  full_path <- here("Output", "Models", f)
  exists    <- file.exists(full_path)
  size_kb   <- if (exists) round(file.size(full_path) / 1024, 1) else NA
  cat(sprintf("  %-22s  %s%s\n", f,
              if (exists) "EXISTS" else "MISSING",
              if (!is.na(size_kb)) sprintf("  (%.1f KB)", size_kb) else ""))
}

# ================================================================== #
# INLINE DIAGNOSTICS                                                   #
# ================================================================== #
cat("\n[bact_c] Pareto-k summary:\n")
for (nm in c("fit_1", "fit_2", "fit_3", "fit_4")) {
  pk <- pk_report(result$s1_fits[[nm]], nm)
  cat(sprintf("  Stage1 %-6s: ok=%s  warn(0.5-0.7)=%s  bad(>0.7)=%s  max_k=%s\n",
              nm,
              if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
              if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
              if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
              if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
}
for (nm in c("winner", "h1", "h2")) {
  fit_obj <- result$s2_fits[[nm]]
  if (!is.null(fit_obj)) {
    pk <- pk_report(fit_obj, nm)
    cat(sprintf("  Stage2 %-6s: ok=%s  warn(0.5-0.7)=%s  bad(>0.7)=%s  max_k=%s\n",
                nm,
                if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
                if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
                if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
                if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
  }
}

cat(sprintf("\nbact_c | Stage 1 winner: Model %s\n", result$winner))

cat("\nbact_c | Stage 2 loo_compare:\n")
s2_df <- as.data.frame(result$s2_comp)
print(s2_df[, c("elpd_diff", "se_diff"), drop = FALSE])

cat("\n=== 13a_bact_cacao_rerun.R DONE ===\n")
