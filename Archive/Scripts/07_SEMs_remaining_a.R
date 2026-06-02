###############################################################
## Stage-1/2 LOO SEM — ALL remaining data_all taxa          ##
## Includes NB/ZINB V/M diagnostics + shape-prior tuning    ##
## Template: Scripts/04_Test_SEMs_new_model_selection.R      ##
###############################################################
#
# Sections:
#  1. V/M ratios for all NB and ZINB taxa
#  2. Quick shape-prior diagnostics (2 chains x 500 iter,
#     abundance submodel only) — up to 3 attempts per taxon
#  3. Full run_sem_pipeline() for all 12 remaining taxa
#  4. Summary report
#
# Already completed (from 06_SEMs_bats_a.R):  bats / negbinomial
# Remaining taxa assigned families:
#   negbinomial        : bees, dbtl, sbtl, frogs, ll_art, moths
#   lognormal          : bact
#   zero_inf_negbin    : f_birds, g_birds, g_mmls, sdlngs
#   hurdle_lognormal   : noc_insc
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

cat("Available taxa:", paste(sort(names(data_all)), collapse = ", "), "\n")

# ------------------------------------------------------------------ #
# Family assignments (decided once, frozen)                           #
# ------------------------------------------------------------------ #
nb_taxa   <- c("bees", "dbtl", "sbtl", "frogs", "ll_art", "moths")
ln_taxa   <- c("bact")
zinb_taxa <- c("f_birds", "g_birds", "g_mmls", "sdlngs")
hln_taxa  <- c("noc_insc")

all_remaining <- c(nb_taxa, ln_taxa, zinb_taxa, hln_taxa)
cat("Remaining taxa:", paste(all_remaining, collapse = ", "), "\n")
cat("N remaining:", length(all_remaining), "\n\n")

missing_taxa <- setdiff(all_remaining, names(data_all))
if (length(missing_taxa) > 0)
  stop("FATAL: taxa not found in data_all: ", paste(missing_taxa, collapse = ", "))

# ================================================================== #
# SECTION 1: V/M ratios for NB and ZINB taxa                          #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 1: Overdispersion (V/M) diagnostics\n")
cat("===================================================\n")

vm_stats <- function(x) {
  x   <- x[!is.na(x)]
  m   <- mean(x)
  v   <- var(x)
  vm  <- v / m
  phi <- if (vm > 1.001) m / (vm - 1) else NA_real_
  list(n = length(x), mean = round(m, 3), var = round(v, 3),
       vm = round(vm, 4), phi_hat = if (is.na(phi)) NA_real_ else round(phi, 3))
}

# Reference: bats (already run with gamma(1,1))
bats_s <- vm_stats(data_all$bats$abundance)
cat(sprintf("  bats  (NB, done): n=%d, mean=%.3f, V/M=%.4f, phi_hat=%s  [ran with gamma(1,1)]\n",
            bats_s$n, bats_s$mean, bats_s$vm,
            ifelse(is.na(bats_s$phi_hat), "NA", sprintf("%.3f", bats_s$phi_hat))))

cat("\nNB taxa:\n")
nb_vm_list <- lapply(nb_taxa, function(tx) {
  s <- vm_stats(data_all[[tx]]$abundance)
  cat(sprintf("  %-10s n=%d, mean=%.3f, V/M=%.4f, phi_hat=%s\n",
              tx, s$n, s$mean, s$vm,
              ifelse(is.na(s$phi_hat), "NA", sprintf("%.3f", s$phi_hat))))
  c(list(taxon = tx), s)
})
names(nb_vm_list) <- nb_taxa

cat("\nZINB taxa (V/M computed on non-zero values for NB component):\n")
zinb_vm_list <- lapply(zinb_taxa, function(tx) {
  x     <- data_all[[tx]]$abundance
  s_all <- vm_stats(x)
  s_nz  <- vm_stats(x[x > 0])
  cat(sprintf("  %-10s n=%d, zero_frac=%.2f, V/M_all=%.4f | V/M_nz=%.4f, phi_hat_nz=%s\n",
              tx, s_all$n, mean(x == 0), s_all$vm, s_nz$vm,
              ifelse(is.na(s_nz$phi_hat), "NA", sprintf("%.3f", s_nz$phi_hat))))
  c(list(taxon = tx), s_nz, list(zero_frac = round(mean(x == 0), 3)))
})
names(zinb_vm_list) <- zinb_taxa

# Derive gamma(2, 2/phi_hat) starting prior; flag if V/M ≤ 1.05
derive_start_prior <- function(vm_info) {
  vm      <- vm_info$vm
  phi_hat <- vm_info$phi_hat
  if (is.na(vm) || vm <= 1.05) {
    return(list(prior = NULL, flag = "V/M <= 1.05 (Poisson territory — shape unidentifiable)"))
  }
  sp <- sprintf("gamma(2, %.4f)", 2 / phi_hat)
  if (vm <= 1.5) {
    return(list(prior = sp, phi_hat = phi_hat, flag = "borderline V/M (1.05 < V/M <= 1.5)"))
  }
  list(prior = sp, phi_hat = phi_hat, flag = NA_character_)
}

nb_start_priors   <- lapply(nb_vm_list,   derive_start_prior)
zinb_start_priors <- lapply(zinb_vm_list, derive_start_prior)

cat("\nStarting shape priors (gamma(2, 2/phi_hat)):\n")
for (tx in nb_taxa) {
  sp_info <- nb_start_priors[[tx]]
  flag_str <- if (!is.na(sp_info$flag)) paste0("  [", sp_info$flag, "]") else ""
  cat(sprintf("  %-10s %s%s\n", tx,
              if (is.null(sp_info$prior)) "*** FLAGGED ***" else sp_info$prior,
              flag_str))
}
for (tx in zinb_taxa) {
  sp_info <- zinb_start_priors[[tx]]
  flag_str <- if (!is.na(sp_info$flag)) paste0("  [", sp_info$flag, "]") else ""
  cat(sprintf("  %-10s %s%s\n", tx,
              if (is.null(sp_info$prior)) "*** FLAGGED ***" else sp_info$prior,
              flag_str))
}

# ================================================================== #
# SECTION 2: Quick shape-prior diagnostics (2 chains x 500 iter)      #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 2: Shape-prior quick diagnostics\n")
cat("===================================================\n")

# Fit one abundance-only model and return shape Rhat and Bulk_ESS
try_shape_prior <- function(tx, dat, fam, sp_str, extra_prior = NULL, attempt = 1) {
  cat(sprintf("  [%-10s] attempt %d  shape prior: %-28s ... ", tx, attempt, sp_str))
  flush.console()

  p <- c(
    brms::prior_string("normal(0, 1)", class = "b"),
    brms::prior_string(sp_str, class = "shape")
  )
  if (!is.null(extra_prior)) p <- c(p, extra_prior)

  fit <- tryCatch(
    suppressWarnings(brm(
      abundance ~ MeanIndex1_s + DeltaIndex1_s,
      data   = dat,
      family = fam,
      prior  = p,
      chains = 2L, iter = 500L, warmup = 250L,
      cores  = 2L, refresh = 0
    )),
    error = function(e) {
      cat(sprintf("FIT ERROR: %s\n", conditionMessage(e)))
      NULL
    }
  )

  if (is.null(fit)) return(list(ok = FALSE, rhat = NA_real_, ess = NA_real_, prior = sp_str))

  sp_summary <- tryCatch(summary(fit)$spec_pars, error = function(e) NULL)
  if (is.null(sp_summary) || nrow(sp_summary) == 0 || !"shape" %in% rownames(sp_summary)) {
    cat("shape not found in spec_pars\n")
    return(list(ok = NA, rhat = NA_real_, ess = NA_real_, prior = sp_str))
  }

  rhat <- sp_summary["shape", "Rhat"]
  ess  <- sp_summary["shape", "Bulk_ESS"]
  ok   <- !is.na(rhat) && rhat <= 1.05 && !is.na(ess) && ess >= 100
  cat(sprintf("Rhat=%.3f  ESS=%4.0f  -> %s\n", rhat, ess, if (isTRUE(ok)) "OK" else "POOR"))
  list(ok = ok, rhat = rhat, ess = ess, prior = sp_str)
}

# Generate attempt-2 and attempt-3 priors from phi_hat
adjusted_prior <- function(phi_hat, attempt) {
  switch(as.character(attempt),
    "2" = sprintf("gamma(2, %.4f)", 1 / phi_hat),   # mean = 2*phi_hat (wider)
    "3" = sprintf("gamma(4, %.4f)", 4 / phi_hat),   # mean = phi_hat, SD halved (tighter)
    sprintf("gamma(2, %.4f)", 2 / phi_hat)
  )
}

# Run up to 3 diagnostic attempts for one taxon
run_diag <- function(tx, dat, fam, start_priors_list, extra_prior = NULL) {
  sp_info <- start_priors_list[[tx]]

  if (is.null(sp_info$prior)) {
    cat(sprintf("  [%-10s] SKIP: %s\n", tx, sp_info$flag))
    return(list(settled_prior = "gamma(1, 1)", flagged = TRUE,
                flag_reason = sp_info$flag, attempts = 0L))
  }

  if (!is.na(sp_info$flag)) cat(sprintf("  [%-10s] NOTE: %s\n", tx, sp_info$flag))

  phi_hat <- sp_info$phi_hat
  result  <- NULL

  for (att in 1:3) {
    cur_sp <- if (att == 1) sp_info$prior else adjusted_prior(phi_hat, att)
    res    <- try_shape_prior(tx, dat, fam, cur_sp, extra_prior, attempt = att)

    if (isTRUE(res$ok)) {
      result <- list(settled_prior  = cur_sp, flagged = FALSE, attempts = att,
                     final_rhat = res$rhat, final_ess = res$ess)
      break
    }
    if (att == 3) {
      cat(sprintf("  *** [%-10s] ALL 3 ATTEMPTS POOR — using last prior, FLAGGED ***\n", tx))
      result <- list(settled_prior = cur_sp, flagged = TRUE, attempts = att,
                     flag_reason = "no prior in plausible range achieved Rhat<=1.05 & ESS>=100",
                     final_rhat = res$rhat, final_ess = res$ess)
    }
  }
  result
}

settled_priors <- list()

cat("\n-- NB taxa --\n")
for (tx in nb_taxa) {
  settled_priors[[tx]] <- run_diag(tx, data_all[[tx]], negbinomial(), nb_start_priors)
}

cat("\n-- ZINB taxa --\n")
zi_extra <- brms::prior_string("beta(1, 1)", class = "zi")
for (tx in zinb_taxa) {
  settled_priors[[tx]] <- run_diag(tx, data_all[[tx]], zero_inflated_negbinomial(),
                                    zinb_start_priors, extra_prior = zi_extra)
}

cat("\n--- Settled shape priors summary ---\n")
for (tx in c(nb_taxa, zinb_taxa)) {
  sp_info  <- settled_priors[[tx]]
  flag_str <- if (isTRUE(sp_info$flagged)) sprintf("  [FLAGGED: %s]", sp_info$flag_reason) else ""
  cat(sprintf("  %-12s: %-32s (attempts=%d)%s\n",
              tx, sp_info$settled_prior, sp_info$attempts, flag_str))
}

# ================================================================== #
# SECTION 3: Full pipeline — all 12 remaining taxa                    #
# ================================================================== #
cat("\n===================================================\n")
cat("SECTION 3: Full pipeline — all remaining taxa\n")
cat("===================================================\n")

pipeline_results <- list()
pipeline_errors  <- list()

run_safe <- function(tx, fam, shape_prior_arg = NULL) {
  cat(sprintf("\n\n==================================================\n"))
  cat(sprintf("  TAXON: %-12s | family: %s\n", tx, fam$family))
  if (!is.null(shape_prior_arg))
    cat(sprintf("  shape_prior: %s\n", shape_prior_arg))
  sp_info <- settled_priors[[tx]]
  if (!is.null(sp_info) && isTRUE(sp_info$flagged))
    cat(sprintf("  *** WARNING: shape prior flagged — %s ***\n", sp_info$flag_reason))
  cat(sprintf("==================================================\n"))

  args <- list(
    taxon_name   = tx,
    dat          = data_all[[tx]],
    dataset_code = "a",
    abun_family  = fam
  )
  if (!is.null(shape_prior_arg)) args$shape_prior <- shape_prior_arg

  tryCatch(
    do.call(run_sem_pipeline, args),
    error = function(e) {
      cat(sprintf("\n*** PIPELINE ERROR for %s: %s ***\n", tx, conditionMessage(e)))
      pipeline_errors[[tx]] <<- conditionMessage(e)
      NULL
    }
  )
}

# ---- NB taxa ----
for (tx in nb_taxa) {
  sp_str <- settled_priors[[tx]]$settled_prior
  pipeline_results[[tx]] <- run_safe(tx, negbinomial(), shape_prior_arg = sp_str)
}

# ---- Lognormal taxa (no shape prior) ----
for (tx in ln_taxa) {
  pipeline_results[[tx]] <- run_safe(tx, lognormal())
}

# ---- ZINB taxa ----
for (tx in zinb_taxa) {
  sp_str <- settled_priors[[tx]]$settled_prior
  pipeline_results[[tx]] <- run_safe(tx, zero_inflated_negbinomial(), shape_prior_arg = sp_str)
}

# ---- Hurdle-lognormal taxa (no shape prior) ----
for (tx in hln_taxa) {
  pipeline_results[[tx]] <- run_safe(tx, hurdle_lognormal())
}

# ================================================================== #
# SECTION 4: Summary report                                           #
# ================================================================== #
cat("\n\n===================================================\n")
cat("SECTION 4: Summary report\n")
cat("===================================================\n")

cat("\n-- V/M ratios (NB taxa) --\n")
vm_tbl <- do.call(rbind, lapply(nb_taxa, function(tx) {
  s <- nb_vm_list[[tx]]
  sp_info <- settled_priors[[tx]]
  data.frame(taxon   = tx,
             n       = s$n,
             mean    = s$mean,
             vm      = s$vm,
             phi_hat = s$phi_hat,
             settled_shape_prior = sp_info$settled_prior,
             flagged = isTRUE(sp_info$flagged),
             stringsAsFactors = FALSE)
}))
print(vm_tbl, row.names = FALSE)

cat("\n-- V/M ratios (ZINB taxa, non-zero values) --\n")
zinb_tbl <- do.call(rbind, lapply(zinb_taxa, function(tx) {
  s <- zinb_vm_list[[tx]]
  sp_info <- settled_priors[[tx]]
  data.frame(taxon      = tx,
             n_nonzero  = s$n,
             zero_frac  = s$zero_frac,
             vm_nz      = s$vm,
             phi_hat_nz = s$phi_hat,
             settled_shape_prior = sp_info$settled_prior,
             flagged    = isTRUE(sp_info$flagged),
             stringsAsFactors = FALSE)
}))
print(zinb_tbl, row.names = FALSE)

cat("\n-- Stage 1 winners (all taxa) --\n")
winner_files <- sort(list.files(here("Output/model_selection"),
                                 pattern = "_stage1_winner\\.csv$",
                                 full.names = TRUE))
for (f in winner_files) {
  w <- tryCatch(read.csv(f), error = function(e) NULL)
  if (!is.null(w)) {
    differs <- if ("stage2_base_differs_from_top" %in% names(w))
                 as.character(w$stage2_base_differs_from_top[1]) else "old_format"
    cat(sprintf("  %-30s winner=%-4s  top_elpd=%-4s  base_differs=%s  reason=%s\n",
                basename(f), w$winner_number[1],
                if ("top_elpd_model" %in% names(w)) w$top_elpd_model[1] else "?",
                differs, w$reason[1]))
  }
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
completed <- names(pipeline_results)[!sapply(pipeline_results, is.null)]
errored   <- names(pipeline_errors)
cat(sprintf("  Completed : %d / %d  (%s)\n",
            length(completed), length(all_remaining),
            paste(completed, collapse = ", ")))
if (length(errored) > 0)
  cat(sprintf("  Errored   : %d  (%s)\n", length(errored), paste(errored, collapse = ", ")))

cat("\n=== 07_SEMs_remaining_a.R DONE ===\n")
