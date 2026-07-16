###############################################################
## Stage-1/2 LOO SEM — cacao taxa, raw_rich response        ##
## Runs fully unattended — no manual approval step.         ##
## noc_insc INCLUDED — abundance is integer count data (NB); ##
##   1 abundance zero + 1 richness zero -> ZI-safety -> NB.  ##
##   No hurdle_lognormal involved; no DLL risk. 14 taxa.     ##
##                                                            ##
## Richness families: pasture historical defaults with       ##
## ZI-safety override if cacao data has 0 or 1 zero.        ##
##                                                            ##
## Pasture richness defaults used as cacao starting point:  ##
##   poisson    : bats, dbtl, frogs                          ##
##   negbinomial: ants, bact, bees, noc_insc, sbtl, ll_art  ##
##                moths                                       ##
##   ZINB       : f_birds, sdlngs                            ##
##   ZIP        : g_birds, g_mmls                            ##
##                                                            ##
## Override rule: if cacao raw_rich has 0 or 1 zero for a   ##
## ZI-family taxon -> fall back to NB or poisson.            ##
##   sdlngs richness ZINB->NB (0 zeros in cacao).            ##
## All deviations documented; no silent family swaps.        ##
##                                                            ##
## Abundance families (NB unless noted):                     ##
##   bact   : lognormal (continuous OTU measure)             ##
##   f_birds, g_birds, g_mmls: ZINB                          ##
##   sdlngs : NB (0 abundance zeros in cacao)                ##
##   bats   : poisson-richness V/M=0.67 (mild underdispersion##
##     in cacao, n=23); Pearson chi2(22)=14.8, p~0.12 ->    ##
##     not significant; Poisson retained for consistency.    ##
##                                                            ##
## Sparse (n < 20, results PROVISIONAL):                     ##
##   ll_art (n~11), bact (n~12), sdlngs (n~12), frogs (n~15)##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline_rr.R"))

# ================================================================== #
# DATA CONSTRUCTION (from 11_SEMs_cacao.R)                            #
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
taxa         <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art",
                  "moths","bact","noc_insc","f_birds","g_birds","g_mmls","sdlngs")
sparse_taxa  <- c("frogs","ll_art","bact","sdlngs","g_birds")

cat("Cacao n per taxon (14 taxa, incl. noc_insc):\n")
print(sort(sapply(data_cacao[taxa], nrow)))

# ================================================================== #
# SECTION 1: raw_rich diagnostics + richness family decisions         #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 1: raw_rich diagnostics + richness family decisions\n")
cat(strrep("=", 55), "\n", sep = "")

# Pasture historical richness families — used as defaults for cacao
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

vm_stats_nz <- function(x) {
  x <- x[x > 0 & !is.na(x)]
  if (length(x) < 2) return(list(n=length(x), mean=NA, vm=NA, phi_hat=NA))
  m <- mean(x); v <- var(x); vm <- v / m
  phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
  list(n = length(x), mean = round(m, 3), vm = round(vm, 4),
       phi_hat = if (is.na(phi)) NA_real_ else round(phi, 3))
}

diag_list <- setNames(lapply(taxa, function(tx) {
  vm_stats_full(data_cacao[[tx]]$raw_rich)
}), taxa)

cat(sprintf("\n  %-10s  %5s  %5s  %5s  %6s  %6s  %8s\n",
            "taxon", "n", "zeros", "zero%", "mean", "V/M", "phi_hat"))
cat(strrep("-", 65), "\n")
for (tx in taxa) {
  d    <- diag_list[[tx]]
  prov <- if (tx %in% sparse_taxa) " [PROVISIONAL]" else ""
  cat(sprintf("  %-10s  %5d  %5d  %4.0f%%  %6.2f  %6.2f  %-8s%s\n",
              tx, d$n, d$n_zero, d$zero_frac * 100, d$mean, d$vm,
              if (is.na(d$phi_hat)) "NA" else sprintf("%.3f", d$phi_hat),
              prov))
}

# Family decision: pasture default, override if ZI unidentifiable
decide_rich_family <- function(tx) {
  hist <- hist_rich_cacao[tx]
  d    <- diag_list[[tx]]
  zi_families <- c("zero_inflated_negbinomial", "zero_inflated_poisson")
  if (hist %in% zi_families) {
    if (d$n_zero == 0) {
      plain <- if (hist == "zero_inflated_negbinomial") "negbinomial" else "poisson"
      return(list(family = plain, deviated = TRUE,
                  reason = sprintf("pasture_default=%s, 0 zeros in cacao -> ZI unidentifiable -> %s",
                                   hist, plain)))
    }
    if (d$n_zero == 1) {
      plain <- if (hist == "zero_inflated_negbinomial") "negbinomial" else "poisson"
      return(list(family = plain, deviated = TRUE,
                  reason = sprintf("pasture_default=%s, only 1 zero in cacao -> too few for ZI -> %s",
                                   hist, plain)))
    }
  }
  list(family = hist, deviated = FALSE, reason = "pasture historical default")
}

rich_decisions <- setNames(lapply(taxa, decide_rich_family), taxa)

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
    "hurdle_lognormal"          = hurdle_lognormal(),
    stop("Unknown family: ", nm)
  )
}

rich_families <- setNames(lapply(taxa, function(tx) family_obj(rich_decisions[[tx]]$family)), taxa)

# ================================================================== #
# Shared diagnostic helpers                                            #
# ================================================================== #

try_shape_prior <- function(label, dat, fam, sp_str, resp_var, mean_s, delta_s,
                             extra_prior = NULL, attempt = 1) {
  cat(sprintf("    [%-10s] att %d  %-28s ... ", label, attempt, sp_str))
  flush.console()
  p <- c(brms::prior_string("normal(0, 1)", class = "b"),
         brms::prior_string(sp_str, class = "shape"))
  if (!is.null(extra_prior)) p <- c(p, extra_prior)
  fit <- tryCatch(
    suppressWarnings(brm(
      as.formula(paste(resp_var, "~", mean_s, "+", delta_s)),
      data = dat, family = fam, prior = p,
      chains = 2L, iter = 500L, warmup = 250L, cores = 2L, refresh = 0
    )),
    error = function(e) { cat("FIT ERROR:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(fit)) return(list(ok = FALSE, prior = sp_str))
  sp_sum <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sp_sum) || !"shape" %in% rownames(sp_sum)) {
    cat("shape not in spec_pars\n"); return(list(ok = NA, prior = sp_str))
  }
  rhat <- sp_sum["shape", "Rhat"]; ess <- sp_sum["shape", "Bulk_ESS"]
  ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
  cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
  list(ok = ok, prior = sp_str)
}

run_shape_diag <- function(tx, dat, fam, resp_var, mean_s, delta_s,
                            use_nz = FALSE, extra_prior = NULL) {
  x <- dat[[resp_var]]
  if (use_nz) x <- x[x > 0 & !is.na(x)] else x <- x[!is.na(x)]
  if (length(x) < 3) {
    cat(sprintf("  [%-10s] n<3 for V/M — fallback gamma(2, 1.0000)\n", tx))
    return(list(settled = "gamma(2, 1.0000)", flagged = TRUE))
  }
  m <- mean(x); v <- var(x); vm <- v / m
  phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
  cat(sprintf("  [%-10s] V/M=%.4f  phi=%s\n", tx, vm,
              ifelse(is.na(phi), "NA", sprintf("%.3f", phi))))
  if (is.na(vm) || vm <= 1.05) {
    cat(sprintf("    V/M <= 1.05 -> fallback gamma(2, 1.0000)\n"))
    return(list(settled = "gamma(2, 1.0000)", flagged = TRUE))
  }
  sp0 <- sprintf("gamma(2, %.4f)", 2 / phi)
  for (att in 1:3) {
    sp_cur <- switch(as.character(att),
      "1" = sp0,
      "2" = sprintf("gamma(2, %.4f)", 1 / phi),
      "3" = sprintf("gamma(4, %.4f)", 4 / phi)
    )
    res <- try_shape_prior(tx, dat, fam, sp_cur, resp_var, mean_s, delta_s, extra_prior, att)
    if (isTRUE(res$ok)) return(list(settled = sp_cur, flagged = FALSE))
    if (att == 3) {
      cat(sprintf("    *** [%-10s] ALL 3 POOR — using attempt 1, FLAGGED ***\n", tx))
      return(list(settled = sp0, flagged = TRUE))
    }
  }
}

zi_extra <- brms::prior_string("beta(1, 1)", class = "zi")

# ================================================================== #
# SECTION 2: Abundance shape prior diagnostics (cacao)                 #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 2: Abundance shape-prior diagnostics (cacao)\n")
cat(strrep("=", 55), "\n", sep = "")

# Abundance families — same as 11_SEMs_cacao.R
# sdlngs: NB (not ZINB) — cacao has 0 abundance zeros
abun_nb_taxa   <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths","noc_insc","sdlngs")
abun_zinb_taxa <- c("f_birds","g_birds","g_mmls")
abun_ln_taxa   <- c("bact")

abun_families <- c(
  setNames(rep(list(negbinomial()),               length(abun_nb_taxa)),   abun_nb_taxa),
  setNames(rep(list(zero_inflated_negbinomial()), length(abun_zinb_taxa)), abun_zinb_taxa),
  setNames(rep(list(lognormal()),                 length(abun_ln_taxa)),   abun_ln_taxa)
)

settled_abun_priors <- list()

cat("\n-- NB abundance taxa --\n")
for (tx in abun_nb_taxa) {
  r <- run_shape_diag(tx, data_cacao[[tx]], negbinomial(),
                      "abundance", "CMeanIndex1_s", "CDeltaIndex1_s",
                      use_nz = FALSE)
  settled_abun_priors[[tx]] <- r$settled
}

cat("\n-- ZINB abundance taxa --\n")
for (tx in abun_zinb_taxa) {
  r <- run_shape_diag(tx, data_cacao[[tx]], zero_inflated_negbinomial(),
                      "abundance", "CMeanIndex1_s", "CDeltaIndex1_s",
                      use_nz = TRUE, extra_prior = zi_extra)
  settled_abun_priors[[tx]] <- r$settled
}

for (tx in abun_ln_taxa) settled_abun_priors[[tx]] <- "gamma(1, 1)"

cat("\n  Settled abundance shape priors:\n")
for (tx in taxa)
  cat(sprintf("    %-10s : %s\n", tx, settled_abun_priors[[tx]]))

# ================================================================== #
# SECTION 3: Richness shape prior diagnostics (cacao)                  #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 3: Richness shape-prior diagnostics (cacao)\n")
cat(strrep("=", 55), "\n", sep = "")

nb_rich_taxa   <- taxa[sapply(taxa, function(tx) rich_decisions[[tx]]$family == "negbinomial")]
zinb_rich_taxa <- taxa[sapply(taxa, function(tx) rich_decisions[[tx]]$family == "zero_inflated_negbinomial")]

cat(sprintf("  NB richness taxa  : %s\n", paste(nb_rich_taxa,   collapse = ", ")))
cat(sprintf("  ZINB richness taxa: %s\n", paste(zinb_rich_taxa, collapse = ", ")))

settled_rich_priors <- setNames(vector("list", length(taxa)), taxa)

if (length(nb_rich_taxa) > 0) {
  cat("\n-- NB richness taxa --\n")
  for (tx in nb_rich_taxa) {
    r <- run_shape_diag(tx, data_cacao[[tx]], negbinomial(),
                        "raw_rich", "CMeanIndex1_s", "CDeltaIndex1_s",
                        use_nz = FALSE)
    settled_rich_priors[[tx]] <- r$settled
  }
}

if (length(zinb_rich_taxa) > 0) {
  cat("\n-- ZINB richness taxa --\n")
  for (tx in zinb_rich_taxa) {
    r <- run_shape_diag(tx, data_cacao[[tx]], zero_inflated_negbinomial(),
                        "raw_rich", "CMeanIndex1_s", "CDeltaIndex1_s",
                        use_nz = TRUE, extra_prior = zi_extra)
    settled_rich_priors[[tx]] <- r$settled
  }
}
# poisson and ZIP richness: NULL

cat("\n  Settled richness shape priors:\n")
for (tx in taxa)
  cat(sprintf("    %-10s : %s\n", tx,
              if (is.null(settled_rich_priors[[tx]])) "NULL (poisson/ZIP)"
              else settled_rich_priors[[tx]]))

# ================================================================== #
# SECTION 4: Full pipeline — 13 cacao taxa (no noc_insc)              #
# ================================================================== #
cat("\n", strrep("=", 55), "\n", sep = "")
cat("SECTION 4: Full raw-richness pipeline (cacao, 14 taxa incl. noc_insc)\n")
cat(strrep("=", 55), "\n", sep = "")

pk_report <- function(fit) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(n_ok=NA, n_warn=NA, n_bad=NA, max_k=NA))
  pk <- loo_obj$diagnostics$pareto_k
  list(n_ok   = sum(pk <  0.5,            na.rm = TRUE),
       n_warn = sum(pk >= 0.5 & pk < 0.7, na.rm = TRUE),
       n_bad  = sum(pk >= 0.7,            na.rm = TRUE),
       max_k  = round(max(pk, na.rm = TRUE), 3))
}

pipeline_results <- list()
pipeline_errors  <- list()

run_safe <- function(tx) {
  prov <- if (tx %in% sparse_taxa) "  *** PROVISIONAL (sparse) ***" else ""
  cat(sprintf("\n%s\n", strrep("=", 55)))
  cat(sprintf("  TAXON: %-10s | abun: %-25s | rich: %-25s%s\n",
              tx, abun_families[[tx]]$family, rich_families[[tx]]$family, prov))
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
cat("SECTION 5: Summary — cacao raw_rich\n")
cat(strrep("=", 55), "\n", sep = "")

cat("\n  Richness families used:\n")
for (tx in taxa) {
  rd   <- rich_decisions[[tx]]
  flag <- if (rd$deviated) sprintf("  [DEVIATION: %s]", rd$reason) else ""
  cat(sprintf("    %-10s : %-35s%s\n", tx, rd$family, flag))
}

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

cat("\n  Cacao _rr files on disk: ")
cat(length(list.files(here("Output/Models"), pattern = "_c_rr_")), "\n")

cat("\n  NOTE: noc_insc now included (NB/NB; integer count abundance, 1 zero -> ZI-safety -> NB).\n")

cat("\n=== 17_SEMs_cacao_rr.R DONE ===\n")
