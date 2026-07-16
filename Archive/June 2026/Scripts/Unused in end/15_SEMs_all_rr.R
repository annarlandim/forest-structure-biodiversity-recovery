###############################################################
## Stage-1/2 LOO SEM — ALL taxa, data_all, raw_rich         ##
## Response: raw_rich (integer count) with per-taxon family  ##
## Abundance families unchanged from 09_SEMs_all.R          ##
##                                                            ##
## Confirmed richness families (approved after              ##
## 14_rawrich_families_all.R diagnostics):                   ##
##   negbinomial: ants, bats, bees, dbtl, sbtl, frogs,      ##
##                ll_art, moths, bact, f_birds, sdlngs,      ##
##                noc_insc                                    ##
##   zero_inflated_poisson: g_birds, g_mmls                  ##
##                                                            ##
## All outputs _rr-suffixed; existing rarefied-richness      ##
## files (no suffix) are NOT overwritten.                    ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline_rr.R"))

# ================================================================== #
# DATA CONSTRUCTION (verbatim from 09_SEMs_all.R)                     #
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

cat("data_all taxa:", paste(sort(names(data_all)), collapse = ", "), "\n")
cat("n per taxon:\n")
print(sort(sapply(data_all, nrow)))

# ================================================================== #
# CONFIRMED FAMILY ASSIGNMENTS                                         #
# ================================================================== #

# Abundance families (unchanged from 09_SEMs_all.R)
abun_families <- list(
  ants     = poisson(),
  bats     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  bact     = lognormal(),
  f_birds  = zero_inflated_negbinomial(),
  g_birds  = zero_inflated_negbinomial(),
  g_mmls   = zero_inflated_negbinomial(),
  sdlngs   = zero_inflated_negbinomial(),
  noc_insc = hurdle_lognormal()
)

# Richness families (approved 2025-05-27)
rich_families <- list(
  ants     = negbinomial(),
  bats     = negbinomial(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  bact     = negbinomial(),
  f_birds  = negbinomial(),
  g_birds  = zero_inflated_poisson(),
  g_mmls   = zero_inflated_poisson(),
  sdlngs   = negbinomial(),
  noc_insc = negbinomial()
)

all_taxa       <- names(abun_families)
nb_rich_taxa   <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
                    "bact","f_birds","sdlngs","noc_insc")
zip_rich_taxa  <- c("g_birds","g_mmls")
sparse_taxa    <- c("frogs","ll_art","bact","sdlngs","g_birds")

cat("\nConfirmed richness families:\n")
for (tx in nb_rich_taxa)  cat(sprintf("  %-12s negbinomial\n", tx))
for (tx in zip_rich_taxa) cat(sprintf("  %-12s zero_inflated_poisson\n", tx))

# ================================================================== #
# SECTION 1: V/M diagnostics for richness shape priors               #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 1: raw_rich V/M diagnostics (data_all)\n")
cat("===================================================\n")

vm_stats <- function(x) {
  x   <- x[!is.na(x)];  m <- mean(x);  v <- var(x)
  vm  <- v / m
  phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
  list(n = length(x), mean = round(m, 3), vm = round(vm, 4),
       phi_hat = if (is.na(phi)) NA_real_ else round(phi, 3))
}

rich_vm_info <- list()
cat("\nNB richness taxa:\n")
for (tx in nb_rich_taxa) {
  s    <- vm_stats(data_all[[tx]]$raw_rich)
  prov <- if (tx %in% sparse_taxa) "  *** SPARSE ***" else ""
  cat(sprintf("  %-10s n=%d  mean=%.3f  V/M=%.4f  phi_hat=%s%s\n",
              tx, s$n, s$mean, s$vm,
              ifelse(is.na(s$phi_hat), "NA", sprintf("%.3f", s$phi_hat)), prov))
  rich_vm_info[[tx]] <- s
}
cat("\nZIP richness taxa (no shape prior needed):\n")
for (tx in zip_rich_taxa) {
  s    <- vm_stats(data_all[[tx]]$raw_rich)
  prov <- if (tx %in% sparse_taxa) "  *** SPARSE ***" else ""
  cat(sprintf("  %-10s n=%d  mean=%.3f  V/M=%.4f  zeros=%d (%.0f%%)%s\n",
              tx, s$n, s$mean, s$vm,
              sum(data_all[[tx]]$raw_rich == 0),
              100 * mean(data_all[[tx]]$raw_rich == 0), prov))
}

# Derive starting shape priors for NB richness
rich_shape_priors <- list()
cat("\nStarting richness shape priors:\n")
for (tx in nb_rich_taxa) {
  s  <- rich_vm_info[[tx]]
  if (is.na(s$phi_hat) || s$vm <= 1.05) {
    rich_shape_priors[[tx]] <- "gamma(2, 1.0000)"
    cat(sprintf("  %-10s  V/M=%.4f  phi=NA/low -> fallback gamma(2, 1.0000)\n", tx, s$vm))
  } else {
    sp <- sprintf("gamma(2, %.4f)", 2 / s$phi_hat)
    rich_shape_priors[[tx]] <- sp
    cat(sprintf("  %-10s  phi=%.3f -> %s\n", tx, s$phi_hat, sp))
  }
}

# ================================================================== #
# SECTION 2: Richness shape prior diagnostics (2ch x 500iter)        #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 2: Richness shape-prior diagnostics\n")
cat("===================================================\n")

try_rich_shape_prior <- function(tx, dat, sp_str, attempt = 1) {
  cat(sprintf("  [%-10s] attempt %d  prior: %-28s ... ", tx, attempt, sp_str))
  flush.console()
  p <- c(brms::prior_string("normal(0, 1)", class = "b"),
         brms::prior_string(sp_str, class = "shape"))
  fit <- tryCatch(
    suppressWarnings(brm(
      raw_rich ~ MeanIndex1_s + DeltaIndex1_s,
      data = dat, family = negbinomial(), prior = p,
      chains = 2L, iter = 500L, warmup = 250L, cores = 2L, refresh = 0
    )),
    error = function(e) { cat("FIT ERROR:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(fit)) return(list(ok = FALSE, rhat = NA, ess = NA, prior = sp_str))
  sp_sum <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sp_sum) || !"shape" %in% rownames(sp_sum)) {
    cat("shape not in spec_pars\n"); return(list(ok = NA, rhat = NA, ess = NA, prior = sp_str))
  }
  rhat <- sp_sum["shape", "Rhat"]; ess <- sp_sum["shape", "Bulk_ESS"]
  ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
  cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
  list(ok = ok, rhat = rhat, ess = ess, prior = sp_str)
}

adjusted_rich_prior <- function(phi_hat, attempt) {
  switch(as.character(attempt),
    "2" = sprintf("gamma(2, %.4f)", 1 / phi_hat),
    "3" = sprintf("gamma(4, %.4f)", 4 / phi_hat),
    sprintf("gamma(2, %.4f)", 2 / phi_hat))
}

settled_rich_priors <- list()

cat("\n-- NB richness taxa --\n")
for (tx in nb_rich_taxa) {
  sp0 <- rich_shape_priors[[tx]]
  phi <- rich_vm_info[[tx]]$phi_hat
  res <- try_rich_shape_prior(tx, data_all[[tx]], sp0, attempt = 1)
  if (isTRUE(res$ok)) {
    settled_rich_priors[[tx]] <- res$prior
  } else {
    for (att in 2:3) {
      sp_new <- if (!is.na(phi)) adjusted_rich_prior(phi, att) else "gamma(2, 1.0000)"
      res    <- try_rich_shape_prior(tx, data_all[[tx]], sp_new, attempt = att)
      if (isTRUE(res$ok)) { settled_rich_priors[[tx]] <- res$prior; break }
    }
    if (is.null(settled_rich_priors[[tx]])) {
      cat(sprintf("  [%-10s] WARNING: no prior settled after 3 attempts — using attempt 1\n", tx))
      settled_rich_priors[[tx]] <- sp0
    }
  }
}

cat("\nSettled richness shape priors:\n")
for (tx in nb_rich_taxa)
  cat(sprintf("  %-10s : %s\n", tx, settled_rich_priors[[tx]]))

# ================================================================== #
# SECTION 3: Full pipeline — all taxa                                  #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 3: Full raw-richness pipeline (data_all)\n")
cat("===================================================\n")

pk_report <- function(fit, label) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(n_ok=NA, n_warn=NA, n_bad=NA, max_k=NA))
  pk <- loo_obj$diagnostics$pareto_k
  list(n_ok   = sum(pk <  0.5,            na.rm=TRUE),
       n_warn = sum(pk >= 0.5 & pk < 0.7, na.rm=TRUE),
       n_bad  = sum(pk >= 0.7,            na.rm=TRUE),
       max_k  = round(max(pk, na.rm=TRUE), 3))
}

run_safe <- function(tx) {
  prov <- tx %in% sparse_taxa
  cat(sprintf("\n==================================================\n"))
  cat(sprintf("  TAXON: %-12s | abun: %-28s | rich: %-25s%s\n",
              tx,
              abun_families[[tx]]$family,
              rich_families[[tx]]$family,
              if (prov) "  *** PROVISIONAL (sparse) ***" else ""))
  cat(sprintf("==================================================\n"))

  r_sp <- if (tx %in% nb_rich_taxa) settled_rich_priors[[tx]] else NULL

  result <- tryCatch(
    run_sem_pipeline_rr(
      taxon_name       = tx,
      dat              = data_all[[tx]],
      dataset_code     = "a",
      abun_family      = abun_families[[tx]],
      rich_family      = rich_families[[tx]],
      abun_shape_prior = if (abun_families[[tx]]$family %in%
                               c("negbinomial","zero_inflated_negbinomial"))
                           abun_vm_priors[[tx]] else "gamma(1,1)",
      rich_shape_prior = r_sp,
      cores = 4L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("\n*** PIPELINE ERROR for %s: %s ***\n", tx, conditionMessage(e)))
      NULL
    }
  )

  if (!is.null(result)) {
    pfx <- paste0(tx, "_a_rr")
    cat(sprintf("\n[%s] Pareto-k summary:\n", pfx))
    for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
      pk <- pk_report(result$s1_fits[[nm]], nm)
      cat(sprintf("  Stage1 %-6s: ok=%s  warn(0.5-0.7)=%s  bad(>0.7)=%s  max_k=%s\n",
                  nm,
                  if(is.na(pk$n_ok)) "NA" else as.character(pk$n_ok),
                  if(is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
                  if(is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
                  if(is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
    }
    for (nm in c("winner","h1","h2")) {
      fit_obj <- result$s2_fits[[nm]]
      if (!is.null(fit_obj)) {
        pk <- pk_report(fit_obj, nm)
        cat(sprintf("  Stage2 %-6s: ok=%s  warn(0.5-0.7)=%s  bad(>0.7)=%s  max_k=%s\n",
                    nm,
                    if(is.na(pk$n_ok)) "NA" else as.character(pk$n_ok),
                    if(is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
                    if(is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
                    if(is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
      }
    }
    cat(sprintf("%s_a_rr | Stage 1 winner: Model %s\n", tx, result$winner))
    cat(sprintf("%s_a_rr | Stage 2 loo_compare:\n", tx))
    s2 <- as.data.frame(result$s2_comp)
    print(s2[, c("elpd_diff","se_diff"), drop=FALSE])
  }

  invisible(result)
}

# Abundance shape priors from 09_SEMs_all.R Section 2
# (settled attempt 1 values — used here unchanged)
abun_vm_priors <- list(
  bats     = "gamma(2, 1.0040)",
  bees     = "gamma(2, 0.7313)",
  dbtl     = "gamma(2, 2.2883)",
  sbtl     = "gamma(2, 2.0768)",
  frogs    = "gamma(2, 0.7055)",
  ll_art   = "gamma(2, 5.3763)",
  moths    = "gamma(2, 1.0438)",
  f_birds  = "gamma(2, 2.3121)",
  g_birds  = "gamma(2, 1.1744)",
  g_mmls   = "gamma(2, 1.7953)",
  sdlngs   = "gamma(2, 0.9695)"
)

results_all_rr <- list()
for (tx in all_taxa) {
  results_all_rr[[tx]] <- run_safe(tx)
}

# ================================================================== #
# SECTION 4: Summary                                                   #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 4: Summary — data_all raw_rich\n")
cat("===================================================\n")

cat("\n-- Completion --\n")
done_taxa    <- names(Filter(Negate(is.null), results_all_rr))
errored_taxa <- names(Filter(is.null, results_all_rr))
cat(sprintf("  Completed : %d / %d  (%s)\n",
            length(done_taxa), length(all_taxa), paste(done_taxa, collapse=", ")))
if (length(errored_taxa) > 0)
  cat(sprintf("  Errored   : %s\n", paste(errored_taxa, collapse=", ")))

cat("\n-- Stage 1 winners --\n")
cat(sprintf("  %-12s  %-8s  %s\n", "taxon", "winner", "reason"))
for (tx in done_taxa) {
  r <- results_all_rr[[tx]]
  cat(sprintf("  %-12s  Model %s  %s%s\n", tx, r$winner,
              if (r$winner == as.character(which(rownames(as.data.frame(r$s1_comp))[1] ==
                paste0(tx, "_a_rr_", c("1","2","3","4"))))) "top" else "tie",
              if (tx %in% sparse_taxa) "  *** PROVISIONAL ***" else ""))
}

cat("\n  Raw model files on disk:\n")
cat(sprintf("  %d _rr files in Output/Models/\n",
            length(list.files(here("Output/Models"), pattern = "_rr_"))))

cat("\n=== 15_SEMs_all_rr.R DONE ===\n")
