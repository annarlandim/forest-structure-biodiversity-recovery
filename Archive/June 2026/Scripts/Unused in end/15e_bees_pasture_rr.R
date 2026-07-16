###############################################################
## Targeted rerun — bees_p_rr                               ##
## Crashed with "conexão inválida" (R parallel worker drop) ##
## at Model 1 Stage 1 during 16_SEMs_pasture_rr.R.          ##
##                                                            ##
## bees pasture: abundance=negbinomial, richness=negbinomial ##
##   abun_prior: gamma(2, 0.7312)  [16_pasture_rr.log Sec2] ##
##   rich_prior: gamma(2, 0.0828)  [16_pasture_rr.log Sec3] ##
##   Both settled att 1 (Rhat OK, ESS OK).                   ##
##                                                            ##
## Priors are HARDCODED — no re-derivation.                  ##
## dataset_code="p", cores=2L, chains=4L, iter=2000L         ##
## On pipeline error: log and quit(status=1).                ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline_rr.R"))

# ================================================================== #
# DATA CONSTRUCTION — verbatim from 16_SEMs_pasture_rr.R              #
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

dat_bees <- data_pasture[["bees"]]
cat(sprintf("bees pasture n = %d\n", nrow(dat_bees)))

# ================================================================== #
# Hardcoded settled priors from 16_pasture_rr.log                     #
# ================================================================== #
bees_abun_sp <- "gamma(2, 0.7312)"   # Section 2 att1 OK (phi=2.735)
bees_rich_sp <- "gamma(2, 0.0828)"   # Section 3 att1 OK (phi=24.155)

# ================================================================== #
# Pareto-k helper                                                      #
# ================================================================== #
pk_report <- function(fit) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(n_ok=NA, n_warn=NA, n_bad=NA, max_k=NA))
  pk <- loo_obj$diagnostics$pareto_k
  list(n_ok   = sum(pk <  0.5,            na.rm = TRUE),
       n_warn = sum(pk >= 0.5 & pk < 0.7, na.rm = TRUE),
       n_bad  = sum(pk >= 0.7,            na.rm = TRUE),
       max_k  = round(max(pk, na.rm = TRUE), 3))
}

# ================================================================== #
# Run pipeline                                                         #
# ================================================================== #
cat("\n", strrep("=", 60), "\n", sep = "")
cat("RERUN: bees_p_rr\n")
cat(strrep("=", 60), "\n", sep = "")
cat(sprintf("  abun: negbinomial  prior=%s\n", bees_abun_sp))
cat(sprintf("  rich: negbinomial  prior=%s\n\n", bees_rich_sp))

bees_result <- tryCatch(
  run_sem_pipeline_rr(
    taxon_name       = "bees",
    dat              = dat_bees,
    dataset_code     = "p",
    abun_family      = negbinomial(),
    rich_family      = negbinomial(),
    abun_shape_prior = bees_abun_sp,
    rich_shape_prior = bees_rich_sp,
    cores = 2L, chains = 4L, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** PIPELINE ERROR bees_p_rr: %s ***\n", conditionMessage(e)))
    NULL
  }
)

if (is.null(bees_result)) {
  cat("bees_p_rr FAILED.\n")
  quit(status = 1)
}

# ================================================================== #
# Report Stage 1/2 results and Pareto-k                               #
# ================================================================== #
cat("\n[bees_p_rr] Pareto-k summary:\n")
for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
  pk <- pk_report(bees_result$s1_fits[[nm]])
  cat(sprintf("  Stage1 %-6s: ok=%s  warn=%s  bad=%s  max_k=%s\n", nm,
              if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
              if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
              if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
              if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
}
for (nm in c("winner","h1","h2")) {
  fit_obj <- bees_result$s2_fits[[nm]]
  if (!is.null(fit_obj)) {
    pk <- pk_report(fit_obj)
    cat(sprintf("  Stage2 %-6s: ok=%s  warn=%s  bad=%s  max_k=%s\n", nm,
                if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
                if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
                if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
                if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
  }
}
cat(sprintf("bees_p_rr | Stage 1 winner: Model %s\n", bees_result$winner))
cat("bees_p_rr | Stage 1 loo_compare:\n")
print(as.data.frame(bees_result$s1_comp)[, c("elpd_diff","se_diff"), drop=FALSE])
cat("bees_p_rr | Stage 2 loo_compare:\n")
print(as.data.frame(bees_result$s2_comp)[, c("elpd_diff","se_diff"), drop=FALSE])

# File check
rds_files <- list.files(here("Output/Models"), pattern = "bees_p_rr_.*\\.rds$")
cat(sprintf("\nbees_p_rr rds files on disk (%d): %s\n",
            length(rds_files), paste(sort(rds_files), collapse = ", ")))

cat("=== 15e_bees_pasture_rr.R DONE ===\n")
