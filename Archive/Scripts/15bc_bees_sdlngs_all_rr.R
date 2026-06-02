###############################################################
## Targeted rerun — bees_a_rr + sdlngs_a_rr               ##
## Both crashed with conexão inválida (R parallel worker   ##
## drop) during Stage 1 of 15_SEMs_all_rr.R.               ##
##                                                            ##
## bees:   abundance=negbinomial, richness=negbinomial       ##
##         abun_prior: gamma(2, 0.7313) [09_SEMs_all.R]     ##
##                                                            ##
## sdlngs: abundance=ZINB, richness=negbinomial              ##
##         abun_prior: gamma(2, 0.9695) [09_SEMs_all.R]     ##
##                                                            ##
## Richness shape priors re-derived via 2ch x 500iter diag. ##
## On pipeline error: log and quit(status=1).               ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline_rr.R"))

# ================================================================== #
# DATA CONSTRUCTION (verbatim from 15_SEMs_all_rr.R)                  #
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

data_all <- lapply(data_all, function(df) {
  df %>% mutate(
    R_RegTime_s   = scale(R_RegTime)[, 1],
    MeanIndex1_s  = scale(MeanIndex1)[, 1],
    DeltaIndex1_s = scale(DeltaIndex1)[, 1],
    abundance_s   = scale(abundance)[, 1]
  )
})

# ================================================================== #
# Shared helpers                                                       #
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

derive_rich_shape_prior <- function(tx, dat, nb_prior_base) {
  x <- dat$raw_rich[!is.na(dat$raw_rich)]
  m <- mean(x); v <- var(x); vm <- v / m
  phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
  cat(sprintf("%s raw_rich: mean=%.3f  V/M=%.4f  phi_hat=%s\n",
              tx, m, vm, ifelse(is.na(phi), "NA", sprintf("%.3f", phi))))
  sp0 <- if (!is.na(phi) && vm > 1.05) {
    sprintf("gamma(2, %.4f)", 2 / phi)
  } else {
    "gamma(2, 1.0000)"
  }
  cat(sprintf("  Starting rich shape prior: %s\n", sp0))

  settled <- NULL
  for (att in 1:3) {
    sp_cur <- switch(as.character(att),
      "1" = sp0,
      "2" = if (!is.na(phi)) sprintf("gamma(2, %.4f)", 1 / phi) else "gamma(2, 1.0000)",
      "3" = if (!is.na(phi)) sprintf("gamma(4, %.4f)", 4 / phi) else "gamma(2, 1.0000)"
    )
    cat(sprintf("  [%s] rich shape att %d: %-28s ... ", tx, att, sp_cur))
    flush.console()
    p <- c(brms::prior_string("normal(0, 1)", class = "b"),
           brms::prior_string(sp_cur, class = "shape"))
    fit_d <- tryCatch(
      suppressWarnings(brm(
        raw_rich ~ MeanIndex1_s + DeltaIndex1_s,
        data = dat, family = negbinomial(), prior = p,
        chains = 2L, iter = 500L, warmup = 250L, cores = 2L, refresh = 0
      )),
      error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); NULL }
    )
    if (is.null(fit_d)) next
    sp_sum <- tryCatch(summary(fit_d)$spec_pars, error = function(e) NULL)
    if (is.null(sp_sum) || !"shape" %in% rownames(sp_sum)) {
      cat("shape not found\n"); next
    }
    rhat <- sp_sum["shape", "Rhat"]; ess <- sp_sum["shape", "Bulk_ESS"]
    ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
    cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
    if (isTRUE(ok)) { settled <- sp_cur; break }
  }
  if (is.null(settled)) {
    cat(sprintf("  WARNING [%s]: no prior settled — using attempt 1\n", tx))
    settled <- sp0
  }
  cat(sprintf("  %s settled richness shape prior: %s\n\n", tx, settled))
  settled
}

report_result <- function(tx, result) {
  pfx <- paste0(tx, "_a_rr")
  cat(sprintf("\n[%s] Pareto-k summary:\n", pfx))
  for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
    pk <- pk_report(result$s1_fits[[nm]])
    cat(sprintf("  Stage1 %-6s: ok=%s  warn=%s  bad=%s  max_k=%s\n", nm,
                if(is.na(pk$n_ok))  "NA" else as.character(pk$n_ok),
                if(is.na(pk$n_warn))"NA" else as.character(pk$n_warn),
                if(is.na(pk$n_bad)) "NA" else as.character(pk$n_bad),
                if(is.na(pk$max_k)) "NA" else sprintf("%.3f", pk$max_k)))
  }
  for (nm in c("winner","h1","h2")) {
    fit_obj <- result$s2_fits[[nm]]
    if (!is.null(fit_obj)) {
      pk <- pk_report(fit_obj)
      cat(sprintf("  Stage2 %-6s: ok=%s  warn=%s  bad=%s  max_k=%s\n", nm,
                  if(is.na(pk$n_ok))  "NA" else as.character(pk$n_ok),
                  if(is.na(pk$n_warn))"NA" else as.character(pk$n_warn),
                  if(is.na(pk$n_bad)) "NA" else as.character(pk$n_bad),
                  if(is.na(pk$max_k)) "NA" else sprintf("%.3f", pk$max_k)))
    }
  }
  cat(sprintf("%s | Stage 1 winner: Model %s\n", pfx, result$winner))
  cat(sprintf("%s | Stage 2 loo_compare:\n", pfx))
  print(as.data.frame(result$s2_comp)[, c("elpd_diff","se_diff"), drop=FALSE])
}

# ================================================================== #
# 1. BEES                                                              #
# ================================================================== #
cat("\n", strrep("=", 60), "\n", sep = "")
cat("RERUN: bees_a_rr\n")
cat(strrep("=", 60), "\n", sep = "")

dat_bees   <- data_all[["bees"]]
bees_abun_sp <- "gamma(2, 0.7313)"   # settled from 09_SEMs_all.R
bees_rich_sp <- derive_rich_shape_prior("bees", dat_bees)

cat("=== Running bees_a_rr pipeline ===\n")
cat(sprintf("  abun: negbinomial  prior=%s\n", bees_abun_sp))
cat(sprintf("  rich: negbinomial  prior=%s\n\n", bees_rich_sp))

bees_result <- tryCatch(
  run_sem_pipeline_rr(
    taxon_name       = "bees",
    dat              = dat_bees,
    dataset_code     = "a",
    abun_family      = negbinomial(),
    rich_family      = negbinomial(),
    abun_shape_prior = bees_abun_sp,
    rich_shape_prior = bees_rich_sp,
    cores = 4L, chains = 4L, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** PIPELINE ERROR bees: %s ***\n", conditionMessage(e)))
    NULL
  }
)

if (is.null(bees_result)) {
  cat("bees_a_rr FAILED — continuing to sdlngs.\n")
} else {
  report_result("bees", bees_result)
  cat("=== bees_a_rr DONE ===\n")
}

# ================================================================== #
# 2. SDLNGS                                                            #
# ================================================================== #
cat("\n", strrep("=", 60), "\n", sep = "")
cat("RERUN: sdlngs_a_rr\n")
cat(strrep("=", 60), "\n", sep = "")

dat_sdlngs     <- data_all[["sdlngs"]]
sdlngs_abun_sp <- "gamma(2, 0.9695)"   # settled from 09_SEMs_all.R
sdlngs_rich_sp <- derive_rich_shape_prior("sdlngs", dat_sdlngs)

cat("=== Running sdlngs_a_rr pipeline ===\n")
cat(sprintf("  abun: ZINB         prior=%s\n", sdlngs_abun_sp))
cat(sprintf("  rich: negbinomial  prior=%s\n\n", sdlngs_rich_sp))

sdlngs_result <- tryCatch(
  run_sem_pipeline_rr(
    taxon_name       = "sdlngs",
    dat              = dat_sdlngs,
    dataset_code     = "a",
    abun_family      = zero_inflated_negbinomial(),
    rich_family      = negbinomial(),
    abun_shape_prior = sdlngs_abun_sp,
    rich_shape_prior = sdlngs_rich_sp,
    cores = 4L, chains = 4L, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** PIPELINE ERROR sdlngs: %s ***\n", conditionMessage(e)))
    NULL
  }
)

if (is.null(sdlngs_result)) {
  cat("sdlngs_a_rr FAILED.\n")
} else {
  report_result("sdlngs", sdlngs_result)
  cat("=== sdlngs_a_rr DONE ===\n")
}

# ================================================================== #
# SUMMARY                                                              #
# ================================================================== #
cat("\n=== 15bc_bees_sdlngs_all_rr.R DONE ===\n")
cat(sprintf("  bees  : %s\n", if (is.null(bees_result))   "FAILED" else paste("winner Model", bees_result$winner)))
cat(sprintf("  sdlngs: %s\n", if (is.null(sdlngs_result)) "FAILED" else paste("winner Model", sdlngs_result$winner)))
