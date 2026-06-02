###############################################################
## Stage-1/2 LOO SEM — ALL cacao taxa (dataset_code = "c") ##
##                                                            ##
## Confirmed family list (approved after 12_cacao_families): ##
##   ants, bats, bees, dbtl, sbtl, frogs, ll_art, moths,    ##
##   sdlngs -> negbinomial                                    ##
##   bact   -> lognormal (continuous OTU/ASV data)           ##
##   f_birds, g_birds, g_mmls -> ZINB                        ##
##   noc_insc -> hurdle_lognormal                             ##
##                                                            ##
## sdlngs: negbinomial (NOT ZINB — cacao has 0 zeros;        ##
##   zero-inflation parameter would be unidentifiable)        ##
##                                                            ##
## Very sparse (n < 20; results provisional):                 ##
##   ll_art (n=11), bact (n=12), sdlngs (n=12), frogs (n=15) ##
##                                                            ##
## Same reporting as 10_SEMs_pasture.R:                       ##
##   • Pareto-k flags for every model per taxon               ##
##   • noc_insc hu Rhat / Bulk_ESS / posterior mean          ##
##   • Provisional flag for n < 20                            ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

source(here("Scripts/sem_pipeline.R"))

# ================================================================== #
# DATA CONSTRUCTION                                                    #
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

cat("Cacao taxa:", paste(sort(names(data_cacao)), collapse = ", "), "\n")
cat("n per taxon (sorted):\n")
print(sort(sapply(data_cacao, nrow)))
cat("Treatment levels (first taxon):\n")
print(table(data_cacao[[1]]$Treatment2))

# ================================================================== #
# CONFIRMED FAMILY ASSIGNMENTS                                         #
# ================================================================== #
nb_taxa   <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs",
               "ll_art", "moths", "sdlngs")
ln_taxa   <- c("bact")
zinb_taxa <- c("f_birds", "g_birds", "g_mmls")
hln_taxa  <- c("noc_insc")
all_taxa  <- c(nb_taxa, ln_taxa, zinb_taxa, hln_taxa)

# Taxa where n < 20: results provisional
very_sparse_taxa <- c("ll_art", "bact", "sdlngs", "frogs")
# Also flag n=23 taxa as FEW PLOTS
few_plots_taxa   <- all_taxa[sapply(all_taxa, function(tx) nrow(data_cacao[[tx]]) < 25)]

cat("\nConfirmed families:\n")
for (tx in nb_taxa)   cat(sprintf("  %-12s negbinomial\n", tx))
for (tx in ln_taxa)   cat(sprintf("  %-12s lognormal\n",   tx))
for (tx in zinb_taxa) cat(sprintf("  %-12s ZINB\n",        tx))
for (tx in hln_taxa)  cat(sprintf("  %-12s hurdle_lognormal\n", tx))
cat(sprintf("\nVery sparse (n<20, results provisional): %s\n",
            paste(very_sparse_taxa, collapse = ", ")))

# ================================================================== #
# SECTION 1: V/M diagnostics (for shape prior derivation)             #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 1: V/M diagnostics (cacao)\n")
cat("===================================================\n")

vm_stats <- function(x) {
  x   <- x[!is.na(x)]
  m   <- mean(x);  v <- var(x);  vm <- v / m
  phi <- if (!is.na(vm) && vm > 1.001) m / (vm - 1) else NA_real_
  list(n = length(x), mean = round(m, 3), vm = round(vm, 4),
       phi_hat = if (is.na(phi)) NA_real_ else round(phi, 3))
}

vm_info_all <- list()

cat("\nNB taxa:\n")
for (tx in nb_taxa) {
  s <- vm_stats(data_cacao[[tx]]$abundance)
  prov <- if (tx %in% very_sparse_taxa) "  *** PROVISIONAL (n<20) ***" else
          if (tx %in% few_plots_taxa)   "  *** FEW PLOTS ***" else ""
  cat(sprintf("  %-10s n=%d  mean=%.3f  V/M=%.4f  phi_hat=%s%s\n",
              tx, s$n, s$mean, s$vm,
              ifelse(is.na(s$phi_hat), "NA", sprintf("%.3f", s$phi_hat)), prov))
  vm_info_all[[tx]] <- c(list(taxon = tx, zero_frac = mean(data_cacao[[tx]]$abundance == 0),
                               vm_nz = NA_real_), s)
}

cat("\nZINB taxa (V/M on non-zero values):\n")
for (tx in zinb_taxa) {
  x     <- data_cacao[[tx]]$abundance
  s_all <- vm_stats(x);  s_nz  <- vm_stats(x[x > 0])
  prov  <- if (tx %in% very_sparse_taxa) "  *** PROVISIONAL ***" else
           if (tx %in% few_plots_taxa)   "  *** FEW PLOTS ***" else ""
  cat(sprintf("  %-10s n=%d  zero_frac=%.2f  V/M_all=%.4f | V/M_nz=%.4f  phi_hat_nz=%s%s\n",
              tx, s_all$n, mean(x == 0), s_all$vm, s_nz$vm,
              ifelse(is.na(s_nz$phi_hat), "NA", sprintf("%.3f", s_nz$phi_hat)), prov))
  vm_info_all[[tx]] <- c(list(taxon = tx, zero_frac = mean(x == 0), vm_nz = s_nz$vm), s_nz)
}

# ================================================================== #
# SECTION 2: Shape-prior diagnostics (2ch x 500iter)                  #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 2: Shape-prior diagnostics\n")
cat("===================================================\n")

derive_start_prior <- function(tx) {
  vi      <- vm_info_all[[tx]]
  vm      <- vi$vm;  phi_hat <- vi$phi_hat
  if (is.na(vm) || vm <= 1.05)
    return(list(prior = NULL, flag = "V/M<=1.05 — shape prior irrelevant"))
  sp <- sprintf("gamma(2, %.4f)", 2 / phi_hat)
  list(prior    = sp,
       phi_hat  = phi_hat,
       flag     = NA_character_,
       flag_bdr = if (!is.na(vm) && vm <= 1.5) "borderline V/M (1.05-1.5)" else NA_character_)
}

adjusted_prior <- function(phi_hat, attempt) {
  switch(as.character(attempt),
    "2" = sprintf("gamma(2, %.4f)", 1 / phi_hat),
    "3" = sprintf("gamma(4, %.4f)", 4 / phi_hat),
    sprintf("gamma(2, %.4f)", 2 / phi_hat)
  )
}

try_shape_prior <- function(tx, dat, fam_obj, sp_str, extra_prior = NULL, attempt = 1) {
  cat(sprintf("  [%-10s] attempt %d  prior: %-28s ... ", tx, attempt, sp_str))
  flush.console()
  p <- c(brms::prior_string("normal(0, 1)", class = "b"),
         brms::prior_string(sp_str, class = "shape"))
  if (!is.null(extra_prior)) p <- c(p, extra_prior)
  fit <- tryCatch(
    suppressWarnings(brm(
      abundance ~ CMeanIndex1_s + CDeltaIndex1_s,
      data = dat, family = fam_obj, prior = p,
      chains = 2L, iter = 500L, warmup = 250L, cores = 2L, refresh = 0
    )),
    error = function(e) { cat("FIT ERROR:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(fit)) return(list(ok = FALSE, rhat = NA_real_, ess = NA_real_, prior = sp_str))
  sp_sum <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sp_sum) || !"shape" %in% rownames(sp_sum)) {
    cat("shape not in spec_pars\n")
    return(list(ok = NA, rhat = NA_real_, ess = NA_real_, prior = sp_str))
  }
  rhat <- sp_sum["shape", "Rhat"];  ess <- sp_sum["shape", "Bulk_ESS"]
  ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
  cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
  list(ok = ok, rhat = rhat, ess = ess, prior = sp_str)
}

run_diag <- function(tx, dat, fam_obj, extra_prior = NULL) {
  sp_info <- derive_start_prior(tx)
  if (is.null(sp_info$prior)) {
    cat(sprintf("  [%-10s] SKIP: %s\n", tx, sp_info$flag))
    return(list(settled_prior = "gamma(1, 1)", flagged = FALSE, attempts = 0L))
  }
  if (!is.na(sp_info$flag_bdr)) cat(sprintf("  [%-10s] NOTE: %s\n", tx, sp_info$flag_bdr))
  phi_hat <- sp_info$phi_hat
  for (att in 1:3) {
    cur_sp <- if (att == 1) sp_info$prior else adjusted_prior(phi_hat, att)
    res    <- try_shape_prior(tx, dat, fam_obj, cur_sp, extra_prior, attempt = att)
    if (isTRUE(res$ok))
      return(list(settled_prior = cur_sp, flagged = FALSE, attempts = att,
                  final_rhat = res$rhat, final_ess = res$ess))
    if (att == 3) {
      cat(sprintf("  *** [%-10s] ALL 3 POOR — using last prior, FLAGGED ***\n", tx))
      return(list(settled_prior = cur_sp, flagged = TRUE, attempts = att,
                  flag_reason = "no prior achieved Rhat<=1.05 & ESS>=100",
                  final_rhat = res$rhat, final_ess = res$ess))
    }
  }
}

settled_priors <- list()

cat("\n-- NB taxa --\n")
for (tx in nb_taxa) {
  settled_priors[[tx]] <- run_diag(tx, data_cacao[[tx]], negbinomial())
}

cat("\n-- ZINB taxa --\n")
zi_extra <- brms::prior_string("beta(1, 1)", class = "zi")
for (tx in zinb_taxa) {
  settled_priors[[tx]] <- run_diag(tx, data_cacao[[tx]], zero_inflated_negbinomial(),
                                    extra_prior = zi_extra)
}

cat("\n--- Settled shape priors ---\n")
for (tx in c(nb_taxa, zinb_taxa)) {
  sp_info  <- settled_priors[[tx]]
  flag_str <- if (isTRUE(sp_info$flagged)) sprintf("  [FLAGGED: %s]", sp_info$flag_reason) else ""
  cat(sprintf("  %-12s: %-30s (att=%d)%s\n",
              tx, sp_info$settled_prior, sp_info$attempts, flag_str))
}

# ================================================================== #
# SECTION 3: Full pipeline — all cacao taxa                            #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 3: Full pipeline (dataset_code = 'c')\n")
cat("===================================================\n")

pipeline_errors  <- list()
pipeline_summary <- list()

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

report_hu <- function(fit, pfx) {
  sm <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sm)) { cat("  hu: spec_pars not found\n"); return(invisible(NULL)) }
  hu_rows <- grep("^hu", rownames(sm), value = TRUE)
  if (length(hu_rows) == 0) { cat("  hu: not found in spec_pars\n"); return(invisible(NULL)) }
  cat(sprintf("\n  [%s] hu_abundance diagnostics (winner model):\n", pfx))
  print(sm[hu_rows, , drop = FALSE])
  rhat  <- sm[hu_rows[1], "Rhat"]
  ess_b <- sm[hu_rows[1], "Bulk_ESS"]
  ess_t <- tryCatch(sm[hu_rows[1], "Tail_ESS"], error = function(e) NA)
  est   <- tryCatch(sm[hu_rows[1], "Estimate"],  error = function(e) NA)
  cat(sprintf("  hu: Rhat=%.3f  Bulk_ESS=%.0f  Tail_ESS=%s  Estimate=%.4f\n",
              rhat, ess_b,
              if (is.na(ess_t)) "?" else sprintf("%.0f", ess_t), est))
  if (!is.na(rhat) && rhat > 1.05)
    cat("  *** hu: POOR CONVERGENCE — flag for lognormal switch ***\n")
  else if (!is.na(ess_b) && ess_b < 400)
    cat("  *** hu: LOW ESS — posterior may be essentially the prior ***\n")
  else
    cat("  hu: sampled adequately\n")
  invisible(list(rhat = rhat, ess_bulk = ess_b, estimate = est))
}

run_safe <- function(tx, fam_obj, shape_prior_arg = NULL) {
  pfx <- paste0(tx, "_c")
  prov_flag <- if (tx %in% very_sparse_taxa) "  *** PROVISIONAL (n<20) ***" else
               if (tx %in% few_plots_taxa)   "  *** FEW PLOTS ***" else ""
  cat(sprintf("\n\n==================================================\n"))
  cat(sprintf("  TAXON: %-12s | family: %s%s\n", tx, fam_obj$family, prov_flag))
  if (!is.null(shape_prior_arg))
    cat(sprintf("  shape_prior: %s\n", shape_prior_arg))
  sp_info <- settled_priors[[tx]]
  if (!is.null(sp_info) && isTRUE(sp_info$flagged))
    cat(sprintf("  *** shape prior FLAGGED: %s ***\n", sp_info$flag_reason))
  cat(sprintf("==================================================\n"))

  args <- list(taxon_name = tx, dat = data_cacao[[tx]],
               dataset_code = "c", abun_family = fam_obj)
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

  hu_info <- NULL
  if (tx == "noc_insc") hu_info <- report_hu(result$s2_fits$winner, pfx)

  any_bad_k <- any(sapply(pk_list, function(pk) !is.na(pk$n_bad) && pk$n_bad > 0))
  pipeline_summary[[tx]] <<- list(winner    = result$winner,
                                   pk_list   = pk_list,
                                   any_bad_k = any_bad_k,
                                   hu_info   = hu_info)
  invisible(NULL)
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

cat("\n-- Confirmed families (cacao) --\n")
fam_map <- c(setNames(rep("negbinomial",         length(nb_taxa)),   nb_taxa),
             setNames(rep("lognormal",            length(ln_taxa)),   ln_taxa),
             setNames(rep("ZINB",                 length(zinb_taxa)), zinb_taxa),
             setNames(rep("hurdle_lognormal",     length(hln_taxa)),  hln_taxa))
for (tx in all_taxa) cat(sprintf("  %-12s: %s\n", tx, fam_map[tx]))

cat("\n-- Settled shape priors (NB / ZINB) --\n")
for (tx in c(nb_taxa, zinb_taxa)) {
  sp_info  <- settled_priors[[tx]]
  flag_str <- if (isTRUE(sp_info$flagged)) "  [FLAGGED]" else ""
  cat(sprintf("  %-12s: %-30s (att=%d)%s\n",
              tx, sp_info$settled_prior, sp_info$attempts, flag_str))
}

cat("\n-- Stage 1 winners (cacao) --\n")
winner_files <- sort(list.files(here("Output/model_selection"),
                                 pattern = "_c_stage1_winner\\.csv$", full.names = TRUE))
for (f in winner_files) {
  w <- tryCatch(read.csv(f), error = function(e) NULL)
  if (!is.null(w)) {
    differs <- if ("stage2_base_differs_from_top" %in% names(w))
                 as.character(w$stage2_base_differs_from_top[1]) else "?"
    prov <- if (sub("_c_stage1_winner.csv","",basename(f)) %in% very_sparse_taxa)
              "  [PROVISIONAL]" else ""
    cat(sprintf("  %-30s w=%-4s  top=%-4s  differs=%s%s\n",
                basename(f), w$winner_number[1],
                if ("top_elpd_model" %in% names(w)) w$top_elpd_model[1] else "?",
                differs, prov))
  }
}

cat("\n-- Pareto-k flags (cacao) --\n")
for (tx in all_taxa) {
  sm <- pipeline_summary[[tx]]
  if (is.null(sm)) { cat(sprintf("  %-12s NOT RUN\n", tx)); next }
  flag  <- if (isTRUE(sm$any_bad_k)) "  *** BAD PARETO-k (>0.7) ***" else ""
  prov  <- if (tx %in% very_sparse_taxa) "  [PROVISIONAL]" else
           if (tx %in% few_plots_taxa)   "  [few plots]"   else ""
  cat(sprintf("  %-12s winner=%-4s  bad_k=%s%s%s\n",
              tx, sm$winner, isTRUE(sm$any_bad_k), flag, prov))
}

cat("\n-- noc_insc hu_abundance diagnostics (cacao) --\n")
noc_sm <- pipeline_summary[["noc_insc"]]
if (!is.null(noc_sm) && !is.null(noc_sm$hu_info)) {
  hi <- noc_sm$hu_info
  cat(sprintf("  Rhat=%.3f  Bulk_ESS=%.0f  Estimate=%.4f\n",
              hi$rhat, hi$ess_bulk, hi$estimate))
  if (!is.na(hi$rhat) && hi$rhat > 1.05)
    cat("  CONCLUSION: hu POOR CONVERGENCE — recommend switching to lognormal\n")
  else if (!is.na(hi$ess_bulk) && hi$ess_bulk < 400)
    cat("  CONCLUSION: hu LOW ESS — posterior likely driven by prior; interpret cautiously\n")
  else
    cat("  CONCLUSION: hu sampled adequately\n")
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

model_files <- list.files(here("Output/Models"), pattern = "_c_", full.names = FALSE)
cat(sprintf("\n  Cacao model files on disk: %d\n", length(model_files)))

cat("\n=== 11_SEMs_cacao.R DONE ===\n")
