###############################################################
## Targeted rerun — 17b_SEMs_cacao_rr.R                     ##
## Replaces 17_SEMs_cacao_rr.R after run crashed at         ##
## noc_insc Section 3 (Windows sleep kill during sampling). ##
##                                                            ##
## Sections 2 and 3 (Stan shape-prior diagnostics) are      ##
## SKIPPED. All priors are hardcoded:                        ##
##   - Abundance priors (14 taxa): from completed Section 2  ##
##     of run that crashed — all diagnostic-verified.       ##
##   - Richness priors (9 NB/ZINB taxa): 6 diagnostic-       ##
##     verified (Section 3 completed before crash), 3        ##
##     analytically-computed from V/M formula only           ##
##     (noc_insc, sdlngs, f_birds).                          ##
##                                                            ##
## Fallback rule for the 3 analytic-only richness priors:    ##
##   If shape ESS < 100 or Rhat > 1.05 in pipeline fits,    ##
##   note in the log for manual retry with gamma(2, 2).      ##
##                                                            ##
## Families identical to 17_SEMs_cacao_rr.R (14 taxa,       ##
## noc_insc included, sdlngs richness ZINB->NB deviation).  ##
## cores=2L, chains=4L, iter=2000L. dataset_code="c".       ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline_rr.R"))

# ================================================================== #
# DATA CONSTRUCTION (verbatim from 17_SEMs_cacao_rr.R)                #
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

# noc_insc INCLUDED: integer count abundance (NB), 1 zero -> ZI-safety -> NB for both responses
taxa        <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art",
                 "moths","bact","noc_insc","f_birds","g_birds","g_mmls","sdlngs")
sparse_taxa <- c("frogs","ll_art","bact","sdlngs","g_birds")

cat("Cacao n per taxon (14 taxa, incl. noc_insc):\n")
print(sort(sapply(data_cacao[taxa], nrow)))

# ================================================================== #
# SECTION 1: Raw_rich diagnostics + richness family decisions         #
# (data only — no Stan)                                               #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 1: raw_rich diagnostics + richness family decisions\n")
cat(strrep("=", 55), "\n", sep = "")

hist_rich_cacao <- c(
  ants     = "negbinomial",
  bats     = "poisson",       # cacao V/M=0.67 (mild underdispersion, n=23); Pearson chi2(22)=14.8 p~0.12 -> not significant; Poisson retained for cross-dataset consistency
  bees     = "negbinomial",
  dbtl     = "poisson",
  sbtl     = "negbinomial",
  frogs    = "poisson",
  ll_art   = "negbinomial",
  moths    = "negbinomial",
  bact     = "negbinomial",   # OTU count; must stay NB regardless of heuristic
  noc_insc = "negbinomial",   # integer count data (n=23, 1 zero -> ZI-safety -> NB); no hurdle_lognormal
  f_birds  = "zero_inflated_negbinomial",
  g_birds  = "zero_inflated_poisson",
  g_mmls   = "zero_inflated_poisson",
  sdlngs   = "zero_inflated_negbinomial"
)

vm_stats_full <- function(x) {
  x <- x[!is.na(x)]
  m <- mean(x); v <- var(x); vm <- v / m
  phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
  list(n = length(x), mean = round(m, 3), vm = round(vm, 4),
       phi_hat   = if (is.na(phi)) NA_real_ else round(phi, 3),
       n_zero    = sum(x == 0),
       zero_frac = round(mean(x == 0), 3))
}

decide_rich_family <- function(tx) {
  hist <- hist_rich_cacao[tx]
  d    <- vm_stats_full(data_cacao[[tx]]$raw_rich)
  zi_families <- c("zero_inflated_negbinomial", "zero_inflated_poisson")
  if (hist %in% zi_families) {
    if (d$n_zero <= 1) {
      plain <- if (hist == "zero_inflated_negbinomial") "negbinomial" else "poisson"
      return(list(family = plain, deviated = TRUE,
                  reason = sprintf("pasture_default=%s, %d zero(s) in cacao -> ZI unidentifiable -> %s",
                                   hist, d$n_zero, plain)))
    }
  }
  list(family = hist, deviated = FALSE, reason = "pasture historical default")
}

diag_list    <- setNames(lapply(taxa, function(tx) vm_stats_full(data_cacao[[tx]]$raw_rich)), taxa)
rich_decisions <- setNames(lapply(taxa, decide_rich_family), taxa)

cat(sprintf("\n  %-10s  %5s  %5s  %5s  %6s  %7s  %7s\n",
            "taxon", "n", "zeros", "zero%", "mean", "V/M", "phi_hat"))
cat(strrep("-", 60), "\n")
for (tx in taxa) {
  d    <- diag_list[[tx]]
  prov <- if (tx %in% sparse_taxa) " [PROVISIONAL]" else ""
  cat(sprintf("  %-10s  %5d  %5d  %4.0f%%  %6.2f  %7.4f  %-8s%s\n",
              tx, d$n, d$n_zero, d$zero_frac * 100, d$mean, d$vm,
              if (is.na(d$phi_hat)) "NA" else sprintf("%.3f", d$phi_hat), prov))
}

cat("\n  Richness family decisions (cacao):\n")
cat(sprintf("  %-10s  %-35s  %s\n", "taxon", "family", "notes"))
cat(strrep("-", 85), "\n")
for (tx in taxa) {
  rd   <- rich_decisions[[tx]]
  flag <- if (rd$deviated) "  *** DEVIATION ***" else ""
  cat(sprintf("  %-10s  %-35s  %s%s\n", tx, rd$family, rd$reason, flag))
}

family_obj <- function(nm) {
  switch(nm,
    "negbinomial"               = negbinomial(),
    "poisson"                   = poisson(),
    "zero_inflated_poisson"     = zero_inflated_poisson(),
    "zero_inflated_negbinomial" = zero_inflated_negbinomial(),
    "lognormal"                 = lognormal(),
    stop("Unknown family: ", nm))
}

rich_families <- setNames(
  lapply(taxa, function(tx) family_obj(rich_decisions[[tx]]$family)), taxa)

# Abundance families
abun_nb_taxa   <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths","noc_insc","sdlngs")
abun_zinb_taxa <- c("f_birds","g_birds","g_mmls")
abun_ln_taxa   <- c("bact")

abun_families <- c(
  setNames(rep(list(negbinomial()),               length(abun_nb_taxa)),   abun_nb_taxa),
  setNames(rep(list(zero_inflated_negbinomial()), length(abun_zinb_taxa)), abun_zinb_taxa),
  setNames(rep(list(lognormal()),                 length(abun_ln_taxa)),   abun_ln_taxa)
)

# ================================================================== #
# SECTION 2: Abundance shape priors — HARDCODED (all diag-verified)  #
# All 14 priors from completed Section 2 of prior run (16:11 crash). #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 2: Abundance priors — HARDCODED (diagnostic-verified)\n")
cat(strrep("=", 55), "\n", sep = "")

settled_abun_priors <- list(
  ants     = "gamma(2, 0.0599)",   # diagnostic-verified  att1 OK
  bats     = "gamma(2, 0.8244)",   # diagnostic-verified  att1 OK
  bees     = "gamma(2, 1.3057)",   # diagnostic-verified  att1 OK
  dbtl     = "gamma(2, 1.4439)",   # diagnostic-verified  att1 OK
  sbtl     = "gamma(2, 2.4018)",   # diagnostic-verified  att1 OK
  frogs    = "gamma(2, 0.4718)",   # diagnostic-verified  att1 OK
  ll_art   = "gamma(2, 2.0167)",   # diagnostic-verified  att1 OK
  moths    = "gamma(2, 2.0941)",   # diagnostic-verified  att1 OK
  bact     = "gamma(1, 1)",        # lognormal abundance — dummy (sigma ~ exponential(1) used instead)
  noc_insc = "gamma(2, 0.3015)",   # diagnostic-verified  att1 OK
  f_birds  = "gamma(2, 0.7792)",   # diagnostic-verified  att1 OK  [ZINB abun, nz V/M used]
  g_birds  = "gamma(2, 1.5476)",   # diagnostic-verified  att1 OK  [ZINB abun, nz V/M used]
  g_mmls   = "gamma(2, 3.4030)",   # diagnostic-verified  att1 OK  [ZINB abun, nz V/M used]
  sdlngs   = "gamma(2, 0.8603)"    # diagnostic-verified  att1 OK
)

cat("  Abundance shape priors (all diagnostic-verified):\n")
for (tx in taxa)
  cat(sprintf("    %-10s : %s\n", tx, settled_abun_priors[[tx]]))

# ================================================================== #
# SECTION 3: Richness shape priors — HARDCODED (mixed provenance)    #
# 6 diagnostic-verified (completed before crash);                     #
# 3 analytically-computed from V/M only (noc_insc, sdlngs, f_birds). #
# Analytic formula: phi = mean/(V/M - 1); prior = gamma(2, 2/phi).  #
# For ZINB (f_birds): phi computed from non-zero raw_rich values.    #
# Fallback: if pipeline shape ESS < 100 or Rhat > 1.05 for an       #
# analytic-only prior, note and retry manually with gamma(2, 2).     #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 3: Richness priors — HARDCODED (mixed provenance)\n")
cat(strrep("=", 55), "\n", sep = "")

settled_rich_priors <- list(
  ants     = "gamma(2, 0.0599)",   # diagnostic-verified  att1 Rhat=1.008 ESS=451
  bees     = "gamma(2, 0.0994)",   # diagnostic-verified  att1 Rhat=1.011 ESS=397
  sbtl     = "gamma(2, 0.4360)",   # diagnostic-verified  att1 Rhat=0.998 ESS=440
  ll_art   = "gamma(2, 0.9886)",   # diagnostic-verified  att1 Rhat=1.002 ESS=312
  moths    = "gamma(2, 1.0702)",   # diagnostic-verified  att1 Rhat=1.003 ESS=427
  bact     = "gamma(2, 0.7254)",   # diagnostic-verified  att1 Rhat=1.001 ESS=286
  noc_insc = "gamma(2, 0.2402)",   # ANALYTIC-ONLY: phi=8.325 from full data V/M=55.77; fallback gamma(2,2) if ESS<100 or Rhat>1.05
  sdlngs   = "gamma(2, 0.4884)",   # ANALYTIC-ONLY: phi=4.095 from full data V/M=3.686; fallback gamma(2,2) if ESS<100 or Rhat>1.05
  f_birds  = "gamma(2, 0.2262)",   # ANALYTIC-ONLY: phi=8.840 from non-zero raw_rich V/M=1.765 (ZINB); fallback gamma(2,2) if ESS<100 or Rhat>1.05
  # Poisson/ZIP richness taxa: no shape prior
  bats     = NULL,   # poisson richness
  dbtl     = NULL,   # poisson richness
  frogs    = NULL,   # poisson richness
  g_birds  = NULL,   # ZIP richness (no NB shape)
  g_mmls   = NULL    # ZIP richness (no NB shape)
)

cat("  Richness shape priors:\n")
for (tx in taxa) {
  sp <- settled_rich_priors[[tx]]
  analytic_flag <- if (tx %in% c("noc_insc","sdlngs","f_birds")) "  [ANALYTIC-ONLY]" else ""
  cat(sprintf("    %-10s : %-28s%s\n", tx,
              if (is.null(sp)) "NULL (poisson/ZIP)" else sp,
              analytic_flag))
}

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
# SECTION 4: Full pipeline — 14 cacao taxa (incl. noc_insc)          #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 4: Full raw-richness pipeline (cacao, 14 taxa)\n")
cat(strrep("=", 55), "\n", sep = "")

pipeline_results <- list()
pipeline_errors  <- list()

run_safe <- function(tx) {
  prov <- if (tx %in% sparse_taxa) "  *** PROVISIONAL (sparse) ***" else ""
  analytic_note <- if (tx %in% c("noc_insc","sdlngs","f_birds"))
    "  [ANALYTIC richness prior — check shape ESS/Rhat]" else ""
  cat(sprintf("\n%s\n", strrep("=", 55)))
  cat(sprintf("  TAXON: %-10s | abun: %-25s | rich: %-25s%s%s\n",
              tx, abun_families[[tx]]$family, rich_families[[tx]]$family,
              prov, analytic_note))
  cat(sprintf("%s\n", strrep("=", 55)))

  result <- tryCatch(
    run_sem_pipeline_rr(
      taxon_name       = tx,
      dat              = data_cacao[[tx]],
      dataset_code     = "c",
      abun_family      = abun_families[[tx]],
      rich_family      = rich_families[[tx]],
      abun_shape_prior = settled_abun_priors[[tx]],
      rich_shape_prior = settled_rich_priors[[tx]],
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("\n*** PIPELINE ERROR for %s: %s ***\n", tx, conditionMessage(e)))
      pipeline_errors[[tx]] <<- conditionMessage(e)
      NULL
    }
  )

  if (!is.null(result)) {
    pfx <- paste0(tx, "_c_rr")
    cat(sprintf("\n  [%s] Pareto-k summary:\n", pfx))
    for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
      pk <- pk_report(result$s1_fits[[nm]])
      cat(sprintf("    Stage1 %-6s: ok=%s  warn=%s  bad=%s  max_k=%s\n", nm,
                  if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
                  if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
                  if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
                  if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
    }
    for (nm in c("winner","h1","h2")) {
      fit_obj <- result$s2_fits[[nm]]
      if (!is.null(fit_obj)) {
        pk <- pk_report(fit_obj)
        cat(sprintf("    Stage2 %-6s: ok=%s  warn=%s  bad=%s  max_k=%s\n", nm,
                    if (is.na(pk$n_ok))   "NA" else as.character(pk$n_ok),
                    if (is.na(pk$n_warn)) "NA" else as.character(pk$n_warn),
                    if (is.na(pk$n_bad))  "NA" else as.character(pk$n_bad),
                    if (is.na(pk$max_k))  "NA" else sprintf("%.3f", pk$max_k)))
      }
    }
    cat(sprintf("  %s | Stage 1 winner: Model %s\n", pfx, result$winner))
    cat(sprintf("  %s | Stage 1 loo_compare:\n", pfx))
    s1 <- as.data.frame(result$s1_comp)
    print(s1[, c("elpd_diff", "se_diff"), drop = FALSE])
    cat(sprintf("  %s | Stage 2 loo_compare:\n", pfx))
    s2 <- as.data.frame(result$s2_comp)
    print(s2[, c("elpd_diff", "se_diff"), drop = FALSE])
    pipeline_results[[tx]] <<- list(winner = result$winner)
  }

  invisible(NULL)
}

for (tx in taxa) run_safe(tx)

# ================================================================== #
# SECTION 5: Summary                                                   #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 5: Summary — cacao raw_rich (17b targeted rerun)\n")
cat(strrep("=", 55), "\n", sep = "")

cat("\n  Richness families used:\n")
for (tx in taxa) {
  rd   <- rich_decisions[[tx]]
  flag <- if (rd$deviated) sprintf("  [DEVIATION: %s]", rd$reason) else ""
  cat(sprintf("    %-10s : %-35s%s\n", tx, rd$family, flag))
}

cat("\n  Analytic-only richness priors (check shape ESS/Rhat in pipeline fits):\n")
cat("    noc_insc : gamma(2, 0.2402)  phi=8.325  V/M=55.77  n=23\n")
cat("    sdlngs   : gamma(2, 0.4884)  phi=4.095  V/M=3.686   n=12\n")
cat("    f_birds  : gamma(2, 0.2262)  phi=8.840  nz-V/M=1.765 nz-n=17 (ZINB)\n")
cat("    Fallback if ESS<100 or Rhat>1.05: retry manually with gamma(2, 2)\n")

cat("\n  Stage 1 winners (from CSV):\n")
wfiles <- sort(list.files(here("Output/model_selection"),
                           pattern = "_c_rr_stage1_winner\\.csv$",
                           full.names = TRUE))
for (f in wfiles) {
  w <- tryCatch(read.csv(f), error = function(e) NULL)
  if (!is.null(w))
    cat(sprintf("    %-45s  winner=%-3s  top=%-3s  elpd_diff=%.2f (se=%.2f)\n",
                basename(f), w$winner_number[1],
                w$top_elpd_model[1],
                w$elpd_diff_vs_next[1], w$se_diff_vs_next[1]))
}

cat("\n  Errors:\n")
if (length(pipeline_errors) == 0) {
  cat("    None.\n")
} else {
  for (tx in names(pipeline_errors))
    cat(sprintf("    %-10s : %s\n", tx, pipeline_errors[[tx]]))
}

done  <- names(pipeline_results)
erred <- names(pipeline_errors)
cat(sprintf("\n  Completed : %d / %d  (%s)\n",
            length(done), length(taxa), paste(done, collapse = ", ")))
if (length(erred) > 0)
  cat(sprintf("  Errored   : %s\n", paste(erred, collapse = ", ")))

cat("\n  Cacao _c_rr_ files on disk: ")
cat(length(list.files(here("Output/Models"), pattern = "_c_rr_")), "\n")

cat("\n=== 17b_SEMs_cacao_rr.R DONE ===\n")
