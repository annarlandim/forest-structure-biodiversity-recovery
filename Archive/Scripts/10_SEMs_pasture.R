###############################################################
## Stage-1/2 LOO SEM — ALL pasture taxa (dataset_code = "p")##
## Confirmed family list (approved before fitting):          ##
##   ants, bats, bees, dbtl, sbtl, frogs, ll_art, moths     ##
##      -> negbinomial                                        ##
##   bact -> lognormal                                        ##
##   f_birds, g_birds, g_mmls, sdlngs                        ##
##      -> zero_infiltrated_negbinomial                       ##
##   noc_insc -> hurdle_lognormal                             ##
##                                                            ##
## Special reporting after fitting:                           ##
##   • Pareto-k flags (>0.5 / >0.7) for every model per taxon##
##   • noc_insc: hu_abundance Rhat / Bulk_ESS / posterior    ##
##     mean for winner model — prior was beta(1,1)           ##
##   • Sparse taxa (n<25, g_birds 54% zeros): explicit flag  ##
##     if Rhat>1.05 or any Pareto-k>0.7                      ##
##                                                            ##
## noc_insc single zero: handled natively by hurdle_lognormal##
##   (no offset, no row removal). hu parameter weakly        ##
##   identified by 1 zero — convergence diagnostics reported ##
##   explicitly; if hu samples poorly, flag for lognormal.   ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline.R"))

# ================================================================== #
# DATA CONSTRUCTION (verbatim from reference script)                  #
# ================================================================== #
resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

# data_all needed to borrow R_RegTime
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

# Pasture subset: filter out cacao treatments; borrow R_RegTime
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

cat("Pasture taxa:", paste(sort(names(data_pasture)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n")
print(sort(sapply(data_pasture, nrow)))

# ================================================================== #
# FAMILY ASSIGNMENTS (confirmed by user)                              #
# ================================================================== #
nb_taxa    <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "ll_art", "moths")
ln_taxa    <- c("bact")
zinb_taxa  <- c("f_birds", "g_birds", "g_mmls", "sdlngs")
hln_taxa   <- c("noc_insc")
all_taxa   <- c(nb_taxa, ln_taxa, zinb_taxa, hln_taxa)

sparse_taxa <- c("frogs", "ll_art", "bact", "sdlngs", "g_birds")
cat("\nSparse taxa (expect LOO instability):", paste(sparse_taxa, collapse=", "), "\n")

# ================================================================== #
# SECTION 1: V/M diagnostics for NB and ZINB taxa                     #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 1: V/M ratios (pasture)\n")
cat("===================================================\n")

vm_stats <- function(x) {
  x   <- x[!is.na(x)]
  m   <- mean(x);  v <- var(x);  vm <- v / m
  phi <- if (vm > 1.001) m / (vm - 1) else NA_real_
  list(n = length(x), mean = round(m, 3), var = round(v, 3),
       vm = round(vm, 4), phi_hat = if (is.na(phi)) NA_real_ else round(phi, 3))
}

cat("\nNB taxa:\n")
nb_vm_list <- setNames(lapply(nb_taxa, function(tx) {
  s <- vm_stats(data_pasture[[tx]]$abundance)
  cat(sprintf("  %-10s n=%d, mean=%.3f, V/M=%.4f, phi_hat=%s\n",
              tx, s$n, s$mean, s$vm,
              ifelse(is.na(s$phi_hat), "NA", sprintf("%.3f", s$phi_hat))))
  c(list(taxon = tx), s)
}), nb_taxa)

cat("\nZINB taxa (V/M on non-zero values):\n")
zinb_vm_list <- setNames(lapply(zinb_taxa, function(tx) {
  x     <- data_pasture[[tx]]$abundance
  s_all <- vm_stats(x);  s_nz <- vm_stats(x[x > 0])
  cat(sprintf("  %-10s n=%d, zero_frac=%.2f, V/M_all=%.4f | V/M_nz=%.4f, phi_hat_nz=%s\n",
              tx, s_all$n, mean(x == 0), s_all$vm, s_nz$vm,
              ifelse(is.na(s_nz$phi_hat), "NA", sprintf("%.3f", s_nz$phi_hat))))
  c(list(taxon = tx), s_nz, list(zero_frac = round(mean(x == 0), 3)))
}), zinb_taxa)

# Starting shape priors gamma(2, 2/phi_hat)
derive_start_prior <- function(vm_info) {
  vm <- vm_info$vm;  phi_hat <- vm_info$phi_hat
  if (is.na(vm) || vm <= 1.05)
    return(list(prior = NULL, flag = "V/M <= 1.05 — Poisson territory"))
  sp <- sprintf("gamma(2, %.4f)", 2 / phi_hat)
  if (vm <= 1.5)
    return(list(prior = sp, phi_hat = phi_hat, flag = "borderline V/M (1.05-1.5)"))
  list(prior = sp, phi_hat = phi_hat, flag = NA_character_)
}

nb_start_priors   <- lapply(nb_vm_list,   derive_start_prior)
zinb_start_priors <- lapply(zinb_vm_list, derive_start_prior)

cat("\nStarting shape priors:\n")
for (tx in c(nb_taxa, zinb_taxa)) {
  sp_info  <- c(nb_start_priors, zinb_start_priors)[[tx]]
  flag_str <- if (!is.na(sp_info$flag)) paste0("  [", sp_info$flag, "]") else ""
  cat(sprintf("  %-10s %s%s\n", tx,
              if (is.null(sp_info$prior)) "*** FLAGGED ***" else sp_info$prior,
              flag_str))
}

# ================================================================== #
# SECTION 2: Shape-prior diagnostics (2 chains x 500 iter)            #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 2: Shape-prior diagnostics\n")
cat("===================================================\n")

try_shape_prior <- function(tx, dat, fam, sp_str, extra_prior = NULL, attempt = 1) {
  cat(sprintf("  [%-10s] attempt %d  prior: %-28s ... ", tx, attempt, sp_str))
  flush.console()
  p <- c(brms::prior_string("normal(0, 1)", class = "b"),
         brms::prior_string(sp_str, class = "shape"))
  if (!is.null(extra_prior)) p <- c(p, extra_prior)
  fit <- tryCatch(
    suppressWarnings(brm(
      abundance ~ PMeanIndex1_s + PDeltaIndex1_s,
      data = dat, family = fam, prior = p,
      chains = 2L, iter = 500L, warmup = 250L, cores = 2L, refresh = 0
    )),
    error = function(e) { cat("FIT ERROR:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(fit)) return(list(ok = FALSE, rhat = NA_real_, ess = NA_real_, prior = sp_str))
  sp_sum <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sp_sum) || !"shape" %in% rownames(sp_sum)) {
    cat("shape not found\n")
    return(list(ok = NA, rhat = NA_real_, ess = NA_real_, prior = sp_str))
  }
  rhat <- sp_sum["shape", "Rhat"];  ess <- sp_sum["shape", "Bulk_ESS"]
  ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
  cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
  list(ok = ok, rhat = rhat, ess = ess, prior = sp_str)
}

adjusted_prior <- function(phi_hat, attempt) {
  switch(as.character(attempt),
    "2" = sprintf("gamma(2, %.4f)", 1 / phi_hat),
    "3" = sprintf("gamma(4, %.4f)", 4 / phi_hat),
    sprintf("gamma(2, %.4f)", 2 / phi_hat)
  )
}

run_diag <- function(tx, dat, fam, start_priors_list, extra_prior = NULL) {
  sp_info <- start_priors_list[[tx]]
  if (is.null(sp_info$prior)) {
    cat(sprintf("  [%-10s] SKIP: %s\n", tx, sp_info$flag))
    return(list(settled_prior = "gamma(1, 1)", flagged = TRUE, flag_reason = sp_info$flag, attempts = 0L))
  }
  if (!is.na(sp_info$flag)) cat(sprintf("  [%-10s] NOTE: %s\n", tx, sp_info$flag))
  phi_hat <- sp_info$phi_hat
  for (att in 1:3) {
    cur_sp <- if (att == 1) sp_info$prior else adjusted_prior(phi_hat, att)
    res    <- try_shape_prior(tx, dat, fam, cur_sp, extra_prior, attempt = att)
    if (isTRUE(res$ok))
      return(list(settled_prior = cur_sp, flagged = FALSE, attempts = att,
                  final_rhat = res$rhat, final_ess = res$ess))
    if (att == 3) {
      cat(sprintf("  *** [%-10s] ALL 3 POOR — using last prior, FLAGGED ***\n", tx))
      return(list(settled_prior = cur_sp, flagged = TRUE, attempts = att,
                  flag_reason = "no prior in plausible range achieved Rhat<=1.05 & ESS>=100",
                  final_rhat = res$rhat, final_ess = res$ess))
    }
  }
}

settled_priors <- list()

cat("\n-- NB taxa --\n")
for (tx in nb_taxa) {
  settled_priors[[tx]] <- run_diag(tx, data_pasture[[tx]], negbinomial(), nb_start_priors)
}

cat("\n-- ZINB taxa --\n")
zi_extra <- brms::prior_string("beta(1, 1)", class = "zi")
for (tx in zinb_taxa) {
  settled_priors[[tx]] <- run_diag(tx, data_pasture[[tx]], zero_inflated_negbinomial(),
                                    zinb_start_priors, extra_prior = zi_extra)
}

cat("\n--- Settled shape priors ---\n")
for (tx in c(nb_taxa, zinb_taxa)) {
  sp_info  <- settled_priors[[tx]]
  flag_str <- if (isTRUE(sp_info$flagged)) sprintf("  [FLAGGED: %s]", sp_info$flag_reason) else ""
  cat(sprintf("  %-12s: %-30s (att=%d)%s\n",
              tx, sp_info$settled_prior, sp_info$attempts, flag_str))
}

# ================================================================== #
# SECTION 3: Full pipeline — all 14 pasture taxa                      #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 3: Full pipeline (dataset_code = 'p')\n")
cat("===================================================\n")

pipeline_errors  <- list()
pipeline_summary <- list()   # minimal per-taxon diagnostics collected inline

# ------------------------------------------------------------------ #
# Pareto-k helper                                                      #
# ------------------------------------------------------------------ #
pk_report <- function(fit, label) {
  loo_obj <- tryCatch(fit$criteria$loo, error = function(e) NULL)
  if (is.null(loo_obj)) return(list(n_warn = NA, n_bad = NA, label = label))
  pk     <- loo_obj$diagnostics$pareto_k
  n_warn <- sum(pk >= 0.5 & pk < 0.7, na.rm = TRUE)
  n_bad  <- sum(pk >= 0.7,             na.rm = TRUE)
  list(label = label, n_ok   = sum(pk < 0.5, na.rm = TRUE),
       n_warn = n_warn, n_bad = n_bad,
       max_k  = round(max(pk, na.rm = TRUE), 3))
}

# ------------------------------------------------------------------ #
# noc_insc hu diagnostics                                              #
# ------------------------------------------------------------------ #
report_hu <- function(fit, pfx) {
  sm <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sm)) { cat("  hu: spec_pars not found\n"); return(invisible(NULL)) }
  hu_rows <- grep("^hu", rownames(sm), value = TRUE)
  if (length(hu_rows) == 0) { cat("  hu: not found in spec_pars\n"); return(invisible(NULL)) }
  cat(sprintf("\n  [%s] hu_abundance diagnostics (winner model):\n", pfx))
  print(sm[hu_rows, , drop = FALSE])
  # Check quality
  rhat <- sm[hu_rows[1], "Rhat"];  ess_b <- sm[hu_rows[1], "Bulk_ESS"]
  ess_t <- tryCatch(sm[hu_rows[1], "Tail_ESS"], error=function(e) NA)
  est   <- tryCatch(sm[hu_rows[1], "Estimate"],  error=function(e) NA)
  cat(sprintf("  hu: Rhat=%.3f  Bulk_ESS=%.0f  Tail_ESS=%s  Estimate=%.4f\n",
              rhat, ess_b,
              if (is.na(ess_t)) "?" else sprintf("%.0f", ess_t),
              est))
  if (!is.na(rhat) && rhat > 1.05)
    cat("  *** hu: POOR CONVERGENCE — flag for lognormal switch ***\n")
  else if (!is.na(ess_b) && ess_b < 400)
    cat("  *** hu: LOW ESS — posterior may be essentially the prior (beta(1,1)) ***\n")
  else
    cat("  hu: sampled adequately\n")
  invisible(list(rhat = rhat, ess_bulk = ess_b, estimate = est))
}

# ------------------------------------------------------------------ #
# Main run loop                                                         #
# ------------------------------------------------------------------ #
run_safe <- function(tx, fam, shape_prior_arg = NULL) {
  pfx <- paste0(tx, "_p")
  cat(sprintf("\n\n==================================================\n"))
  cat(sprintf("  TAXON: %-12s | family: %s%s\n",
              tx, fam$family,
              if (tx %in% sparse_taxa) "  *** SPARSE ***" else ""))
  if (!is.null(shape_prior_arg))
    cat(sprintf("  shape_prior: %s\n", shape_prior_arg))
  sp_info <- settled_priors[[tx]]
  if (!is.null(sp_info) && isTRUE(sp_info$flagged))
    cat(sprintf("  *** shape prior FLAGGED: %s ***\n", sp_info$flag_reason))
  cat(sprintf("==================================================\n"))

  args <- list(taxon_name = tx, dat = data_pasture[[tx]],
               dataset_code = "p", abun_family = fam)
  if (!is.null(shape_prior_arg)) args$shape_prior <- shape_prior_arg

  result <- tryCatch(
    do.call(run_sem_pipeline, args),
    error = function(e) {
      cat(sprintf("\n*** PIPELINE ERROR for %s: %s ***\n", tx, conditionMessage(e)))
      pipeline_errors[[tx]] <<- conditionMessage(e)
      NULL
    }
  )

  if (is.null(result)) return(invisible(NULL))

  # ---- Pareto-k diagnostics (inline, while fits are in memory) ----
  cat(sprintf("\n  [%s] Pareto-k summary:\n", pfx))
  pk_list <- list()
  for (nm in c("fit_1","fit_2","fit_3","fit_4")) {
    fit_obj <- result$s1_fits[[nm]]
    if (!is.null(fit_obj)) {
      pk <- pk_report(fit_obj, nm)
      pk_list[[nm]] <- pk
      cat(sprintf("    Stage1 %-6s: ok=%d  warn(0.5-0.7)=%d  bad(>0.7)=%d  max_k=%.3f\n",
                  nm, pk$n_ok, pk$n_warn, pk$n_bad, pk$max_k))
    }
  }
  for (nm in c("winner","h1","h2")) {
    fit_obj <- result$s2_fits[[nm]]
    if (!is.null(fit_obj)) {
      pk <- pk_report(fit_obj, nm)
      pk_list[[nm]] <- pk
      cat(sprintf("    Stage2 %-6s: ok=%d  warn(0.5-0.7)=%d  bad(>0.7)=%d  max_k=%.3f\n",
                  nm, pk$n_ok, pk$n_warn, pk$n_bad, pk$max_k))
    }
  }

  # ---- noc_insc hu diagnostics ----
  hu_info <- NULL
  if (tx == "noc_insc") {
    hu_info <- report_hu(result$s2_fits$winner, pfx)
  }

  # Collect summary info
  any_bad_k <- any(sapply(pk_list, function(pk) !is.na(pk$n_bad) && pk$n_bad > 0))
  pipeline_summary[[tx]] <<- list(
    winner    = result$winner,
    pk_list   = pk_list,
    any_bad_k = any_bad_k,
    hu_info   = hu_info
  )

  invisible(NULL)   # don't hold fits in memory
}

# ---- NB taxa ----
for (tx in nb_taxa) {
  sp_str <- settled_priors[[tx]]$settled_prior
  run_safe(tx, negbinomial(), shape_prior_arg = sp_str)
}

# ---- Lognormal taxa ----
for (tx in ln_taxa) {
  run_safe(tx, lognormal())
}

# ---- ZINB taxa ----
for (tx in zinb_taxa) {
  sp_str <- settled_priors[[tx]]$settled_prior
  run_safe(tx, zero_inflated_negbinomial(), shape_prior_arg = sp_str)
}

# ---- Hurdle-lognormal taxa ----
for (tx in hln_taxa) {
  run_safe(tx, hurdle_lognormal())
}

# ================================================================== #
# SECTION 4: Summary report                                            #
# ================================================================== #
cat("\n\n===================================================\n")
cat("SECTION 4: Summary\n")
cat("===================================================\n")

cat("\n-- Settled shape priors (NB / ZINB) --\n")
for (tx in c(nb_taxa, zinb_taxa)) {
  sp_info  <- settled_priors[[tx]]
  flag_str <- if (isTRUE(sp_info$flagged)) "  [FLAGGED]" else ""
  cat(sprintf("  %-12s: %-30s (att=%d)%s\n",
              tx, sp_info$settled_prior, sp_info$attempts, flag_str))
}

cat("\n-- Stage 1 winners (pasture) --\n")
winner_files <- sort(list.files(here("Output/model_selection"),
                                 pattern = "_p_stage1_winner\\.csv$", full.names = TRUE))
for (f in winner_files) {
  w <- tryCatch(read.csv(f), error = function(e) NULL)
  if (!is.null(w)) {
    differs <- if ("stage2_base_differs_from_top" %in% names(w))
                 as.character(w$stage2_base_differs_from_top[1]) else "?"
    cat(sprintf("  %-30s w=%-4s  top=%-4s  differs=%s\n",
                basename(f), w$winner_number[1],
                if ("top_elpd_model" %in% names(w)) w$top_elpd_model[1] else "?",
                differs))
  }
}

cat("\n-- Pareto-k flags --\n")
for (tx in all_taxa) {
  sm <- pipeline_summary[[tx]]
  if (is.null(sm)) { cat(sprintf("  %-12s NOT RUN\n", tx)); next }
  flag <- if (isTRUE(sm$any_bad_k)) "  *** BAD PARETO-k (>0.7) ***" else ""
  is_sp <- tx %in% sparse_taxa
  sp_flag <- if (is_sp) "  [sparse]" else ""
  cat(sprintf("  %-12s winner=%-4s  bad_k=%s%s%s\n",
              tx, sm$winner, isTRUE(sm$any_bad_k), flag, sp_flag))
}

cat("\n-- noc_insc hu_abundance diagnostics --\n")
noc_sm <- pipeline_summary[["noc_insc"]]
if (!is.null(noc_sm) && !is.null(noc_sm$hu_info)) {
  hi <- noc_sm$hu_info
  cat(sprintf("  Rhat=%.3f  Bulk_ESS=%.0f  Estimate=%.4f\n",
              hi$rhat, hi$ess_bulk, hi$estimate))
  if (!is.na(hi$rhat) && hi$rhat > 1.05)
    cat("  CONCLUSION: hu POOR CONVERGENCE — recommend switching to lognormal\n")
  else if (!is.na(hi$ess_bulk) && hi$ess_bulk < 400)
    cat("  CONCLUSION: hu LOW ESS — posterior probably driven by prior; interpret cautiously\n")
  else
    cat("  CONCLUSION: hu sampled adequately despite single zero\n")
} else {
  cat("  noc_insc not completed or hu info unavailable\n")
}

cat("\n-- Pipeline errors --\n")
if (length(pipeline_errors) == 0) {
  cat("  None — all taxa completed without errors.\n")
} else {
  for (tx in names(pipeline_errors)) {
    cat(sprintf("  %-12s: %s\n", tx, pipeline_errors[[tx]]))
  }
}

cat("\n-- Completion --\n")
completed <- names(pipeline_summary)[!sapply(pipeline_summary, is.null)]
errored   <- names(pipeline_errors)
cat(sprintf("  Completed : %d / %d  (%s)\n",
            length(completed), length(all_taxa),
            paste(completed, collapse = ", ")))
if (length(errored) > 0)
  cat(sprintf("  Errored   : %s\n", paste(errored, collapse = ", ")))

# Check model files on disk
model_files <- list.files(here("Output/Models"), pattern = "_p_", full.names = FALSE)
cat(sprintf("\n  Pasture model files on disk: %d\n", length(model_files)))

cat("\n=== 10_SEMs_pasture.R DONE ===\n")
