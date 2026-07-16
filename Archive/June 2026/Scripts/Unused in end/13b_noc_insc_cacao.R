###############################################################
## noc_insc cacao — diagnostic rerun                         ##
## Previous crash: Windows AppControl policy blocked Stan    ##
## compiled DLL from loading in parallel worker processes    ##
## (LoadLibrary failure) at Stage 1 Model 1 Chain 2.        ##
##                                                            ##
## Approach 1: redirect Stan Temp folder to project-internal ##
##   stan_tmp/ (out of system Temp where policy applies)      ##
## Approach 2 (fallback): chains=1, cores=1 (no workers)     ##
## Stop after attempt 2 if both fail.                         ##
##                                                            ##
## Family: hurdle_lognormal (no shape prior)                  ##
## n ~ 23  (few plots, but not provisional by n)              ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

# ================================================================== #
# ATTEMPT 1: redirect TMPDIR before loading Stan / brms              #
# ================================================================== #
stan_tmp <- here("stan_tmp")
dir.create(stan_tmp, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(TMPDIR      = stan_tmp)
Sys.setenv(TMP         = stan_tmp)
Sys.setenv(TEMP        = stan_tmp)
cat(sprintf("[noc_insc] Stan Temp redirected to: %s\n", stan_tmp))

# Also point rstan/StanHeaders to the same location if possible
options(mc.cores = 4L)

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

dat <- data_cacao[["noc_insc"]]
cat(sprintf("noc_insc cacao: n=%d  zeros=%d (%.0f%%)\n",
            nrow(dat), sum(dat$abundance == 0),
            100 * mean(dat$abundance == 0)))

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
# hu_abundance diagnostic helper (hurdle_lognormal)                   #
# ================================================================== #
hu_diag <- function(fit, label) {
  sp <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  hu <- tryCatch(
    {
      fe   <- summary(fit)$fixed
      rows <- rownames(fe)[grepl("^hu_", rownames(fe))]
      fe[rows, , drop = FALSE]
    },
    error = function(e) NULL
  )
  cat(sprintf("\n[%s] hu_abundance diagnostics:\n", label))
  if (!is.null(hu) && nrow(hu) > 0) {
    cat(sprintf("  %-35s  Rhat=%.3f  Bulk_ESS=%.0f  Post.mean=%.3f  95%%CI [%.3f, %.3f]\n",
                rownames(hu)[1],
                hu[1, "Rhat"], hu[1, "Bulk_ESS"],
                hu[1, "Estimate"], hu[1, "l-95% CI"], hu[1, "u-95% CI"]))
  } else {
    cat("  hu_ rows not found in fixed effects — check model spec\n")
  }
}

# ================================================================== #
# ATTEMPT 1: standard 4-chain run with redirected TMPDIR              #
# ================================================================== #
cat("\n=== Attempt 1: TMPDIR redirected to stan_tmp/ ===\n")
cat("family: hurdle_lognormal\n\n")

ATTEMPT1_CHAINS <- 4L
ATTEMPT1_CORES  <- 4L

result1 <- tryCatch(
  run_sem_pipeline(
    taxon_name   = "noc_insc",
    dat          = dat,
    dataset_code = "c",
    abun_family  = hurdle_lognormal(),
    shape_prior  = NULL,
    cores = ATTEMPT1_CORES, chains = ATTEMPT1_CHAINS, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** ATTEMPT 1 ERROR: %s ***\n", conditionMessage(e)))
    NULL
  }
)

attempt1_ok <- !is.null(result1)
cat(sprintf("\nAttempt 1 result: %s\n", if (attempt1_ok) "SUCCESS" else "FAILED"))

# ================================================================== #
# ATTEMPT 2 (fallback): single chain / single core                    #
# ================================================================== #
if (!attempt1_ok) {
  cat("\n=== Attempt 2: single-chain (chains=1, cores=1) — no parallel workers ===\n")
  cat("(avoids multi-worker DLL load entirely)\n\n")

  result2 <- tryCatch(
    run_sem_pipeline(
      taxon_name   = "noc_insc",
      dat          = dat,
      dataset_code = "c",
      abun_family  = hurdle_lognormal(),
      shape_prior  = NULL,
      cores = 1L, chains = 1L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("\n*** ATTEMPT 2 ERROR: %s ***\n", conditionMessage(e)))
      NULL
    }
  )

  attempt2_ok <- !is.null(result2)
  cat(sprintf("\nAttempt 2 result: %s\n", if (attempt2_ok) "SUCCESS" else "FAILED"))

  if (!attempt2_ok) {
    cat("\n=== BOTH ATTEMPTS FAILED ===\n")
    cat("noc_insc cacao cannot be run in this environment due to Windows AppControl policy.\n")
    cat("Options: (a) run on a machine without AppLocker restrictions,\n")
    cat("         (b) use pre-compiled Stan model, or\n")
    cat("         (c) note as known Windows-policy limitation.\n")
    cat("\n=== 13b_noc_insc_cacao.R DONE (both attempts failed) ===\n")
    quit(status = 1)
  }

  result <- result2
  cat("\n[noc_insc_c] Fitted with single chain — interpret ESS with caution.\n")

} else {
  result <- result1
  cat("\n[noc_insc_c] Fitted with 4 chains.\n")
}

# ================================================================== #
# CONFIRM STAGE 2 FILES WRITTEN                                        #
# ================================================================== #
cat("\n[noc_insc_c] Stage 2 file check:\n")
winner_id <- result$winner
s2_files  <- c(
  sprintf("noc_insc_c_%s.rds",     winner_id),
  sprintf("noc_insc_c_%s_5.rds",   winner_id),
  sprintf("noc_insc_c_%s_6.rds",   winner_id)
)
for (f in s2_files) {
  full_path <- here("Output", "Models", f)
  exists    <- file.exists(full_path)
  size_kb   <- if (exists) round(file.size(full_path) / 1024, 1) else NA
  cat(sprintf("  %-32s  %s%s\n", f,
              if (exists) "EXISTS" else "MISSING",
              if (!is.na(size_kb)) sprintf("  (%.1f KB)", size_kb) else ""))
}

# ================================================================== #
# INLINE DIAGNOSTICS                                                   #
# ================================================================== #
cat("\n[noc_insc_c] Pareto-k summary:\n")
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

# hu diagnostic on Stage 2 winner
if (!is.null(result$s2_fits$winner)) {
  hu_diag(result$s2_fits$winner, "noc_insc_c Stage2 winner")
}

cat(sprintf("\nnoc_insc_c | Stage 1 winner: Model %s\n", result$winner))

cat("\nnoc_insc_c | Stage 2 loo_compare:\n")
s2_df <- as.data.frame(result$s2_comp)
print(s2_df[, c("elpd_diff", "se_diff"), drop = FALSE])

cat("\n=== 13b_noc_insc_cacao.R DONE ===\n")
