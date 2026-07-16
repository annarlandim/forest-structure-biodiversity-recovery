###############################################################
## Targeted rerun — bees_a_rr                                ##
## Previous crash: conexão inválida (R parallel worker drop)##
## during Stage 1 fitting.                                   ##
## Family: abundance=negbinomial, richness=negbinomial        ##
## abun_shape_prior: gamma(2, 0.7313) (09_SEMs_all.R)        ##
## rich_shape_prior: re-derived via 2ch x 500iter diagnostic ##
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

dat <- data_all[["bees"]]
cat(sprintf("bees data_all: n=%d  raw_rich zeros=%d (%.0f%%)\n",
            nrow(dat), sum(dat$raw_rich == 0), 100 * mean(dat$raw_rich == 0)))

# ================================================================== #
# RICHNESS SHAPE PRIOR DIAGNOSTIC (2ch x 500iter)                     #
# ================================================================== #
abun_sp <- "gamma(2, 0.7313)"   # settled from 09_SEMs_all.R

x   <- dat$raw_rich[!is.na(dat$raw_rich)]
m   <- mean(x);  v <- var(x);  vm <- v / m
phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
cat(sprintf("bees raw_rich: mean=%.3f  V/M=%.4f  phi_hat=%s\n",
            m, vm, ifelse(is.na(phi), "NA", sprintf("%.3f", phi))))

sp0 <- if (!is.na(phi) && vm > 1.05) {
  sprintf("gamma(2, %.4f)", 2 / phi)
} else {
  "gamma(2, 1.0000)"
}

try_rich_sp <- function(sp_str, attempt) {
  cat(sprintf("  rich shape prior attempt %d: %-28s ... ", attempt, sp_str))
  flush.console()
  p <- c(brms::prior_string("normal(0, 1)", class = "b"),
         brms::prior_string(sp_str, class = "shape"))
  fit <- tryCatch(
    suppressWarnings(brm(
      raw_rich ~ MeanIndex1_s + DeltaIndex1_s,
      data = dat, family = negbinomial(), prior = p,
      chains = 2L, iter = 500L, warmup = 250L, cores = 2L, refresh = 0
    )),
    error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(fit)) return(list(ok = FALSE, prior = sp_str))
  sp_sum <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sp_sum) || !"shape" %in% rownames(sp_sum)) {
    cat("shape not found\n"); return(list(ok = NA, prior = sp_str))
  }
  rhat <- sp_sum["shape", "Rhat"]; ess <- sp_sum["shape", "Bulk_ESS"]
  ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
  cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
  list(ok = ok, prior = sp_str)
}

rich_sp <- NULL
for (att in 1:3) {
  sp_cur <- switch(as.character(att),
    "1" = sp0,
    "2" = if (!is.na(phi)) sprintf("gamma(2, %.4f)", 1 / phi) else "gamma(2, 1.0000)",
    "3" = if (!is.na(phi)) sprintf("gamma(4, %.4f)", 4 / phi) else "gamma(2, 1.0000)"
  )
  res <- try_rich_sp(sp_cur, att)
  if (isTRUE(res$ok)) { rich_sp <- res$prior; break }
}
if (is.null(rich_sp)) {
  cat("WARNING: no prior settled after 3 attempts — using attempt 1\n")
  rich_sp <- sp0
}
cat(sprintf("bees settled richness shape prior: %s\n\n", rich_sp))

# ================================================================== #
# FULL PIPELINE                                                         #
# ================================================================== #
cat("=== Running bees_a_rr pipeline ===\n")
cat(sprintf("  abun_family      : negbinomial\n"))
cat(sprintf("  rich_family      : negbinomial\n"))
cat(sprintf("  abun_shape_prior : %s\n", abun_sp))
cat(sprintf("  rich_shape_prior : %s\n\n", rich_sp))

result <- tryCatch(
  run_sem_pipeline_rr(
    taxon_name       = "bees",
    dat              = dat,
    dataset_code     = "a",
    abun_family      = negbinomial(),
    rich_family      = negbinomial(),
    abun_shape_prior = abun_sp,
    rich_shape_prior = rich_sp,
    cores = 4L, chains = 4L, iter = 2000L
  ),
  error = function(e) {
    cat(sprintf("\n*** PIPELINE ERROR: %s ***\n", conditionMessage(e)))
    NULL
  }
)

if (is.null(result)) {
  cat("bees_a_rr rerun FAILED.\n")
  quit(status = 1)
}

# ================================================================== #
# DIAGNOSTICS                                                          #
# ================================================================== #
pk_report <- function(fit, label) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(n_ok=NA, n_warn=NA, n_bad=NA, max_k=NA))
  pk <- loo_obj$diagnostics$pareto_k
  list(n_ok   = sum(pk <  0.5,            na.rm = TRUE),
       n_warn = sum(pk >= 0.5 & pk < 0.7, na.rm = TRUE),
       n_bad  = sum(pk >= 0.7,            na.rm = TRUE),
       max_k  = round(max(pk, na.rm = TRUE), 3))
}

cat("\n[bees_a_rr] Pareto-k summary:\n")
for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
  pk <- pk_report(result$s1_fits[[nm]], nm)
  cat(sprintf("  Stage1 %-6s: ok=%s  warn(0.5-0.7)=%s  bad(>0.7)=%s  max_k=%s\n",
              nm,
              if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
              if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
              if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
              if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
}
for (nm in c("winner","h1","h2")) {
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

cat(sprintf("\nbees_a_rr | Stage 1 winner: Model %s\n", result$winner))
cat("bees_a_rr | Stage 2 loo_compare:\n")
s2_df <- as.data.frame(result$s2_comp)
print(s2_df[, c("elpd_diff", "se_diff"), drop = FALSE])

cat("\n=== 15b_bees_all_rr.R DONE ===\n")
