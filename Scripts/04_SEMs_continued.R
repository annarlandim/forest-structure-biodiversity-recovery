###############################################################################
## Scripts/04_SEMs_continued.R
##
## Stepwise SEM model selection (path-by-path removal) — continuation of
## 04_SEMs.R.  Covers:
##   SECTION 1  VERIFICATION: dbtl / data_all / rr_rich_mn / no RegTime
##              (guarded – skipped if output files already exist)
##   SECTION 2  Pasture / rr_rich_mn / without RegTime   (14 taxa)
##   SECTION 3  Pasture / rr_rich_mn / with RegTime      (14 taxa)
##   SECTION 4  Cacao / all four combinations            (14 taxa each)
##              4a: rr_rich_mn / no RegTime
##              4b: rr_rich_mn / with RegTime
##              4c: raw_rich   / no RegTime
##              4d: raw_rich   / with RegTime
##
## Conventions:
##  - Families, priors, predictor names mirror 04_SEMs.R exactly.
##  - Scaled predictors: _s suffix (P-/C-prefix for pasture/cacao subsets).
##  - rr_rich_mn is always gaussian in the richness sub-model.
##  - Stepwise candidate selection: smallest |Estimate| among unprotected.
##  - Protection: BOTH (i) 95% CI excludes zero AND (ii) |bounds| > Est.Error.
##  - LOO stop: |elpd_diff| > 2*se_diff vs previous accepted model.
##  - Models  → Output/Models_stepwise/{taxon}_{ds}_{rich}_{rt}_step{N}.rds
##  - Results → Output/model_selection_stepwise/
###############################################################################

library(brms)
library(dplyr)
library(here)

## Windows AppControl workaround: keep Stan DLLs in a project-local folder
if (!dir.exists(here("stan_tmp"))) dir.create(here("stan_tmp"))
Sys.setenv(TMPDIR = here("stan_tmp"))

## Output directories
dir.create(here("Output/Models_stepwise"),          showWarnings = FALSE, recursive = TRUE)
dir.create(here("Output/model_selection_stepwise"), showWarnings = FALSE, recursive = TRUE)

###############################################################################
## 0.  DATA CONSTRUCTION  (mirrors 04_SEMs.R lines 9–65 + scaling)
###############################################################################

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
    filter(!Treatment2 %in% c("active cacao", "cacao regeneration early",
                               "cacao regeneration late"))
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
    filter(!Treatment2 %in% c("active pasture", "pasture regeneration early",
                               "pasture regeneration late"))
}, resp_data, names(resp_data))

## Scale predictors (one pass each)
data_all <- lapply(data_all, function(df) df %>% mutate(
  R_RegTime_s   = scale(R_RegTime)[, 1],
  MeanIndex1_s  = scale(MeanIndex1)[, 1],
  DeltaIndex1_s = scale(DeltaIndex1)[, 1],
  abundance_s   = scale(abundance)[, 1]
))

data_pasture <- lapply(data_pasture, function(df) df %>% mutate(
  R_RegTime_s    = scale(R_RegTime)[, 1],
  PMeanIndex1_s  = scale(PMeanIndex1)[, 1],
  PDeltaIndex1_s = scale(PDeltaIndex1)[, 1],
  abundance_s    = scale(abundance)[, 1]
))

data_cacao <- lapply(data_cacao, function(df) df %>% mutate(
  R_RegTime_s    = scale(R_RegTime)[, 1],
  CMeanIndex1_s  = scale(CMeanIndex1)[, 1],
  CDeltaIndex1_s = scale(CDeltaIndex1)[, 1],
  abundance_s    = scale(abundance)[, 1]
))

###############################################################################
## 1.  HELPER UTILITIES
###############################################################################

## Annotate every fixed effect with protection status and |Estimate|.
## Protection: BOTH (i) CI excludes zero AND (ii) |bounds| > Est.Error.
## Intercepts always protected.
stepwise_candidates <- function(fit) {
  fe <- as.data.frame(fixef(fit, probs = c(0.025, 0.975)))
  fe$param        <- rownames(fe)
  fe$is_intercept <- grepl("Intercept", fe$param)
  fe$ci_excl_zero <- fe$Q2.5 * fe$Q97.5 > 0
  fe$bounds_gt_ee <- abs(fe$Q2.5) > fe$Est.Error & abs(fe$Q97.5) > fe$Est.Error
  fe$protected    <- fe$is_intercept | (fe$ci_excl_zero & fe$bounds_gt_ee)
  fe$abs_est      <- abs(fe$Estimate)
  fe <- fe[order(fe$abs_est), ]
  fe
}

## Print candidate table; return the row selected for removal (smallest
## |Estimate| among unprotected), or NULL if none exist.
print_step_candidates <- function(cands, step_label) {
  cat(sprintf("\n--- %s ---\n", step_label))
  display_cols <- c("param", "Estimate", "Est.Error", "Q2.5", "Q97.5",
                    "abs_est", "protected")
  non_int <- cands[!cands$is_intercept, display_cols]
  print(non_int, digits = 4, row.names = FALSE)
  rem <- non_int[!non_int$protected, ]
  if (nrow(rem) == 0) {
    cat("  => No removal candidates: all non-intercept paths are protected. STOP.\n")
    return(invisible(NULL))
  }
  best <- rem[which.min(rem$abs_est), ]
  cat(sprintf(
    "  => Rule selects: %s  [Est=%.4f, EE=%.4f, Q2.5=%.4f, Q97.5=%.4f, |Est|=%.4f]\n",
    best$param, best$Estimate, best$Est.Error,
    best$Q2.5, best$Q97.5, best$abs_est))
  invisible(best)
}

## LOO comparison: return TRUE (stop) if new model is significantly worse.
lc_print_stop <- function(prev_fit, new_fit, label = "") {
  lc <- loo_compare(list(prev_fit = prev_fit, new_fit = new_fit))
  cat(sprintf("\nLOO comparison — %s:\n", label)); print(lc)
  
  ## loo_compare sorts best-first; row 2 is the worse model.
  ## Only STOP if the NEW (simpler) model is meaningfully worse than prev.
  ## If the new model is better or comparable, continue accepting it.
  row2         <- rownames(lc)[2]
  worse_is_new <- row2 == "new_fit"
  d            <- abs(lc[2, "elpd_diff"])
  se           <- lc[2, "se_diff"]
  stop_flag    <- worse_is_new && d > 2 * se
  
  cat(sprintf(
    "  |elpd_diff|=%.2f,  2*se_diff=%.2f,  worse=%s  =>  %s\n",
    d, 2 * se, row2,
    if (stop_flag) "STOP (new model significantly worse)"
    else if (worse_is_new) "CONTINUE (new model worse but not significantly)"
    else "CONTINUE (new model better or comparable)"))
  stop_flag
}

## Save LOO sequence, selected-model summary, and Bayes R2 to CSV.
save_results <- function(taxon, ds, rich, rt, selected_fit, loo_tbl, r2_tbl) {
  tag  <- paste(taxon, ds, rich, rt, sep = "_")
  base <- here("Output/model_selection_stepwise")
  write.csv(loo_tbl,
            file.path(base, paste0(tag, "_loo_seq.csv")),  row.names = TRUE)
  write.csv(as.data.frame(summary(selected_fit)$fixed),
            file.path(base, paste0(tag, "_selected_summary.csv")))
  write.csv(r2_tbl,
            file.path(base, paste0(tag, "_bayes_r2.csv")))
  cat(sprintf("  Saved results: %s\n", tag))
}

## ── Additional helpers for the generic loop ──────────────────────────────────

## Convert a predictor vector to an RHS string (returns "1" for empty set).
preds_to_rhs <- function(preds) {
  if (length(preds) == 0L) "1" else paste(preds, collapse = " + ")
}

## Fit with 4 chains; fall back to 1 chain if that fails.
safe_brm_fit <- function(formula, data, prior,
                          chains = 4L, cores = 4L, iter = 2000L,
                          control = NULL) {
  args <- list(formula = formula, data = data, prior = prior,
               chains = chains, cores = cores, iter = iter)
  if (!is.null(control)) args$control <- control
  tryCatch(
    do.call(brm, args),
    error = function(e) {
      cat(sprintf(
        "  [WARN] brm (chains=%d) failed: %s\n  Retrying chains=1, cores=1...\n",
        chains, conditionMessage(e)))
      args$chains <- 1L; args$cores <- 1L
      tryCatch(
        do.call(brm, args),
        error = function(e2) {
          stop(sprintf("brm failed (chains=%d AND chains=1): %s | %s",
                       chains, conditionMessage(e), conditionMessage(e2)))
        }
      )
    }
  )
}

## Add LOO with moment_match; fall back to plain LOO; return fit untouched if
## both fail.
safe_add_loo <- function(fit) {
  tryCatch(
    add_criterion(fit, "loo", moment_match = TRUE),
    error = function(e) {
      cat(sprintf("  [WARN] moment_match LOO failed: %s\n  Trying plain LOO...\n",
                  conditionMessage(e)))
      tryCatch(
        add_criterion(fit, "loo"),
        error = function(e2) {
          cat(sprintf("  [WARN] plain LOO also failed: %s\n", conditionMessage(e2)))
          fit
        }
      )
    }
  )
}

## Wrap lc_print_stop with error recovery (CONTINUE on failure).
safe_loo_compare <- function(prev_fit, new_fit, label) {
  tryCatch(
    lc_print_stop(prev_fit, new_fit, label),
    error = function(e) {
      cat(sprintf("  [WARN] loo_compare failed: %s — treating as CONTINUE.\n",
                  conditionMessage(e)))
      FALSE
    }
  )
}

## Append a timestamped line to the progress log.
log_msg <- function(log_file, msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = log_file, append = TRUE)
}

## Append one row to the run-summary CSV (create if absent).
append_summary <- function(summary_file, taxon, ds, rich, rt,
                            status, step, note) {
  row <- data.frame(
    taxon = taxon, ds = ds, rich = rich, rt = rt,
    status = status, selected_step = as.integer(step),
    note = note,
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    stringsAsFactors = FALSE
  )
  if (file.exists(summary_file)) {
    write.table(row, summary_file, append = TRUE, sep = ",",
                col.names = FALSE, row.names = FALSE, quote = TRUE)
  } else {
    write.csv(row, summary_file, row.names = FALSE)
  }
}

## ── Generic stepwise runner ───────────────────────────────────────────────────
##
## init_preds : named list  brms-sanitized_resp_key → predictor_vector
##              keys must match the prefix of fixef() param names, e.g.:
##              "abundance", "rrrichmn", "rawrich", "PMeanIndex1", "CMeanIndex1"
## fit_fn     : function(preds_list, step_n) → brmsfit (with LOO criterion)
run_stepwise_taxon <- function(
  taxon, ds, rich, rt,
  init_preds,
  fit_fn,
  log_file     = here("Output/stepwise_progress.log"),
  summary_file = here("Output/model_selection_stepwise/run_summary.csv")
) {
  tag <- paste(taxon, ds, rich, rt, sep = "_")

  ## ── Skip guard: if the final LOO CSV exists this taxon already completed ──
  loo_csv <- here("Output/model_selection_stepwise", paste0(tag, "_loo_seq.csv"))
  if (file.exists(loo_csv)) {
    cat(sprintf("\n[SKIP] %s — results already exist, skipping.\n", tag))
    log_msg(log_file, sprintf("SKIP: %s (already complete)", tag))
    return(invisible(list(status = "skipped")))
  }

  cat(sprintf("\n\n%s\n[%s]\n%s\n", strrep("=", 72), tag, strrep("=", 72)))
  log_msg(log_file, sprintf("START: %s", tag))

  result <- tryCatch({

    preds  <- init_preds
    step_n <- 0L

    ## Step 0: full model
    curr_fit <- fit_fn(preds, step_n)
    cat(sprintf("\n[Step 0] Summary:\n")); print(summary(curr_fit))
    all_fits <- list(curr_fit)

    ## Stepwise removal loop
    repeat {
      cands <- stepwise_candidates(curr_fit)
      to_rm <- print_step_candidates(
        cands,
        sprintf("Step %d → %d  [%s]", step_n, step_n + 1L, tag))

      if (is.null(to_rm)) {
        cat(sprintf("\n  All paths protected at step %d — STOP.\n", step_n))
        break
      }

      ## Decode which response/predictor to drop:
      ##   try keys longest-first to avoid false prefix matches
      resp_key <- NULL; pred_val <- NULL
      for (k in names(preds)[order(-nchar(names(preds)))]) {
        pfx <- paste0(k, "_")
        if (startsWith(to_rm$param, pfx)) {
          resp_key <- k
          pred_val <- substr(to_rm$param, nchar(pfx) + 1L, nchar(to_rm$param))
          break
        }
      }
      if (is.null(resp_key)) {
        cat(sprintf("  [WARN] Cannot decode param '%s' — STOP.\n", to_rm$param))
        break
      }

      ## Remove pred from the identified response set
      preds[[resp_key]] <- setdiff(preds[[resp_key]], pred_val)
      step_n            <- step_n + 1L

      ## Fit reduced model and compare with LOO
      new_fit   <- fit_fn(preds, step_n)
      cat(sprintf("\n[Step %d] Summary:\n", step_n)); print(summary(new_fit))

      stop_flag <- safe_loo_compare(curr_fit, new_fit,
        sprintf("m%d vs m%d  (removed %s from %s)",
                step_n - 1L, step_n, pred_val, resp_key))

      if (stop_flag) {
        cat(sprintf("\n  STOP: m%d worse than m%d — reverting.\n",
                    step_n, step_n - 1L))
        preds[[resp_key]] <- c(preds[[resp_key]], pred_val)
        step_n            <- step_n - 1L
        break
      }

      ## Accept new model
      all_fits[[length(all_fits) + 1L]] <- new_fit
      curr_fit <- new_fit
    }

    ## Compute final LOO sequence and R²
    r2 <- bayes_R2(curr_fit)
    loo_seq <- tryCatch(
      if (length(all_fits) >= 2L) do.call(loo_compare, all_fits)
        else as.data.frame(matrix(NA_real_, 0L, 0L)),
      error = function(e) {
        cat(sprintf("  [WARN] final loo_compare(all): %s\n", conditionMessage(e)))
        as.data.frame(matrix(NA_real_, 0L, 0L))
      }
    )

    save_results(taxon, ds, rich, rt, curr_fit, loo_seq, as.data.frame(r2))
    log_msg(log_file, sprintf("DONE: %s  selected_step=%d", tag, step_n))
    append_summary(summary_file, taxon, ds, rich, rt, "completed", step_n, "")

    invisible(list(status = "completed", step = step_n))

  }, error = function(e) {
    msg <- conditionMessage(e)
    cat(sprintf("\n[ERROR] %s — %s\n", tag, msg))
    log_msg(log_file, sprintf("ERROR: %s — %s", tag, msg))
    append_summary(summary_file, taxon, ds, rich, rt, "error", NA_integer_, msg)
    invisible(list(status = "error", message = msg))
  })

  result
}

## ── Strip class=b blanket priors for intercept-only responses ────────────────
##
## brms 2.23.0 raises a hard error (not just a warning) when a prior is
## specified for a class/resp combination that has no matching parameters.
## An intercept-only sub-model (predictors removed to empty set) has no class=b
## parameters, so any prior(normal(…), class=b, resp=X) for that response must
## be removed before passing to brm().
##
## Rules:
##   - Only strips `class == "b"` rows with blank `coef` (blanket priors).
##   - Only strips when preds_list[[resp]] is empty (length == 0).
##   - Keeps class=Intercept, shape, sigma, zi, hu, and coef-specific priors.
##   - The `resp` keys in preds_list must be the brms-sanitised names
##     (e.g. "rrrichmn", "rawrich", "abundance", "PMeanIndex1", …) — these
##     match the `resp` column of the brmsprior data frame as written.
filter_priors_for_step <- function(priors, preds_list) {
  p    <- as.data.frame(priors)
  keep <- vapply(seq_len(nrow(p)), function(i) {
    cls  <- as.character(p$class[i])
    resp <- as.character(p$resp[i])
    coef <- as.character(p$coef[i])
    ## Only act on blanket class=b priors for a named response
    if (!is.na(cls) && cls == "b" &&
        !is.na(coef) && nchar(coef) == 0L &&
        !is.na(resp) && nchar(resp) > 0L &&
        resp %in% names(preds_list)) {
      ## Keep only if the response still has non-intercept predictors
      return(length(preds_list[[resp]]) > 0L)
    }
    TRUE
  }, logical(1L))
  priors[keep, , drop = FALSE]
}

## ── Model-formula factory: 2-response (no RegTime) ───────────────────────────
make_fit_fn_2resp <- function(taxon, ds_label, rich_label, rt_label,
                               abun_family, rich_family,
                               rich_resp_name, rich_preds_key,
                               priors, data, control = NULL) {
  fp_prefix <- paste(taxon, ds_label, rich_label, rt_label, sep = "_")
  function(preds_list, step_n) {
    rhs_a <- preds_to_rhs(preds_list$abundance)
    rhs_r <- preds_to_rhs(preds_list[[rich_preds_key]])
    cat(sprintf("\n[%s s%d]  abun ~ %s  |  %s ~ %s\n",
                fp_prefix, step_n, rhs_a, rich_resp_name, rhs_r))
    formula <- bf(as.formula(paste("abundance ~", rhs_a)), family = abun_family) +
               bf(as.formula(paste(rich_resp_name, "~", rhs_r)), family = rich_family) +
               set_rescor(FALSE)
    fp  <- here("Output/Models_stepwise",
                sprintf("%s_step%d.rds", fp_prefix, step_n))
    fit <- safe_brm_fit(formula, data = data,
                        prior   = filter_priors_for_step(priors, preds_list),
                        control = control)
    fit <- safe_add_loo(fit)
    saveRDS(fit, fp)
    cat(sprintf("  Saved: %s\n", basename(fp)))
    fit
  }
}

## ── Model-formula factory: 4-response (with RegTime) ─────────────────────────
make_fit_fn_4resp <- function(taxon, ds_label, rich_label, rt_label,
                               abun_family, rich_family,
                               rich_resp_name, rich_preds_key,
                               idx1_resp_name, idx2_resp_name,
                               priors, data, control = NULL) {
  fp_prefix <- paste(taxon, ds_label, rich_label, rt_label, sep = "_")
  function(preds_list, step_n) {
    rhs_a  <- preds_to_rhs(preds_list$abundance)
    rhs_r  <- preds_to_rhs(preds_list[[rich_preds_key]])
    rhs_i1 <- preds_to_rhs(preds_list[[idx1_resp_name]])
    rhs_i2 <- preds_to_rhs(preds_list[[idx2_resp_name]])
    cat(sprintf(
      "\n[%s s%d]  %s~%s  |  %s~%s  |  abun~%s  |  %s~%s\n",
      fp_prefix, step_n,
      idx1_resp_name, rhs_i1, idx2_resp_name, rhs_i2,
      rhs_a, rich_resp_name, rhs_r))
    formula <- bf(as.formula(paste(idx1_resp_name, "~", rhs_i1)), family = gaussian()) +
               bf(as.formula(paste(idx2_resp_name, "~", rhs_i2)), family = gaussian()) +
               bf(as.formula(paste("abundance ~",    rhs_a)),     family = abun_family) +
               bf(as.formula(paste(rich_resp_name, "~", rhs_r)),  family = rich_family) +
               set_rescor(FALSE)
    fp  <- here("Output/Models_stepwise",
                sprintf("%s_step%d.rds", fp_prefix, step_n))
    fit <- safe_brm_fit(formula, data = data,
                        prior   = filter_priors_for_step(priors, preds_list),
                        control = control)
    fit <- safe_add_loo(fit)
    saveRDS(fit, fp)
    cat(sprintf("  Saved: %s\n", basename(fp)))
    fit
  }
}

## ── Progress / summary paths (used by all sections) ──────────────────────────
log_file     <- here("Output/stepwise_progress.log")
summary_file <- here("Output/model_selection_stepwise/run_summary.csv")

###############################################################################
## SECTION 1 — VERIFICATION
## dbtl / data_all / rr_rich_mn / no RegTime
## Guarded: skip entirely if step-0 model already exists.
###############################################################################

if (!file.exists(here("Output/Models_stepwise/dbtl_a_rar_nort_step0.rds"))) {

  cat("\n################################################################\n")
  cat("  VERIFICATION: dbtl / data_all / rr_rich_mn / no RegTime\n")
  cat("################################################################\n")

  dbtl_v_priors <- c(
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(1, 0.5),   class = shape, resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(2),  class = sigma, resp = rrrichmn)
  )

  fit_dbtl_v <- function(pa, pr, data, priors, step_n) {
    rhs_a <- if (length(pa) > 0) paste(pa, collapse = " + ") else "1"
    rhs_r <- if (length(pr) > 0) paste(pr, collapse = " + ") else "1"
    cat(sprintf(
      "\n[Step %d]  abundance ~ %s  (negbinomial)\n  rr_rich_mn ~ %s  (gaussian)\n",
      step_n, rhs_a, rhs_r))
    brm(
      bf(as.formula(paste("abundance  ~", rhs_a)), family = negbinomial()) +
      bf(as.formula(paste("rr_rich_mn ~", rhs_r)), family = gaussian()) +
      set_rescor(FALSE),
      data   = data,
      prior  = priors,
      cores  = 4, chains = 4, iter = 2000
    )
  }

  decode_param_dbtl <- function(param) {
    if      (startsWith(param, "abundance_"))
      list(resp = "abundance", pred = sub("^abundance_", "", param))
    else if (startsWith(param, "rrrichmn_"))
      list(resp = "rrrichmn",  pred = sub("^rrrichmn_",  "", param))
    else NULL
  }

  pa_v <- c("MeanIndex1_s", "DeltaIndex1_s")
  pr_v <- c("MeanIndex1_s", "DeltaIndex1_s", "abundance_s")
  step_v <- 0

  curr_fit <- fit_dbtl_v(pa_v, pr_v, data_all$dbtl, dbtl_v_priors, step_v)
  curr_fit <- add_criterion(curr_fit, "loo", moment_match = TRUE)
  saveRDS(curr_fit,
          here(sprintf("Output/Models_stepwise/dbtl_a_rar_nort_step%d.rds", step_v)))
  cat("\nModel summary:\n"); print(summary(curr_fit))

  all_fits_v <- list(curr_fit)

  repeat {
    cands <- stepwise_candidates(curr_fit)
    to_rm <- print_step_candidates(cands,
               sprintf("Candidates step %d → %d", step_v, step_v + 1))

    if (is.null(to_rm)) {
      cat(sprintf("\nAll protected at step %d — stopping.\n", step_v)); break
    }

    dec <- decode_param_dbtl(to_rm$param)
    if (dec$resp == "abundance") pa_v <- setdiff(pa_v, dec$pred)
    else                         pr_v <- setdiff(pr_v, dec$pred)
    step_v <- step_v + 1

    new_fit <- fit_dbtl_v(pa_v, pr_v, data_all$dbtl, dbtl_v_priors, step_v)
    new_fit <- add_criterion(new_fit, "loo", moment_match = TRUE)
    saveRDS(new_fit,
            here(sprintf("Output/Models_stepwise/dbtl_a_rar_nort_step%d.rds", step_v)))
    cat("\nModel summary:\n"); print(summary(new_fit))

    stop_flag <- lc_print_stop(curr_fit, new_fit,
      sprintf("m%d vs m%d (removed %s)", step_v - 1, step_v, to_rm$param))

    if (stop_flag) {
      cat(sprintf("\nSTOP: m%d worse than m%d — reverting.\n", step_v, step_v - 1))
      if (dec$resp == "abundance") pa_v <- c(pa_v, dec$pred)
      else                         pr_v <- c(pr_v, dec$pred)
      step_v <- step_v - 1; break
    }

    all_fits_v[[length(all_fits_v) + 1]] <- new_fit
    curr_fit <- new_fit
  }

  cat("\n--- VERIFICATION COMPLETE ---\n")
  rhs_a_f <- if (length(pa_v) > 0) paste(pa_v, collapse = " + ") else "1"
  rhs_r_f <- if (length(pr_v) > 0) paste(pr_v, collapse = " + ") else "1"
  cat(sprintf("Selected (step %d):  abun ~ %s  |  rrrichmn ~ %s\n",
              step_v, rhs_a_f, rhs_r_f))

  loo_seq_v <- if (length(all_fits_v) >= 2)
    do.call(loo_compare, all_fits_v)
  else
    as.data.frame(matrix(NA_real_, 0L, 0L))
  r2_v <- bayes_R2(curr_fit)
  cat("\nBayes R2:\n"); print(r2_v)
  save_results("dbtl", "a", "rar", "nort", curr_fit, loo_seq_v, as.data.frame(r2_v))

  cat("\n################################################################\n")
  cat("  VERIFICATION COMPLETE\n")
  cat("################################################################\n")

} else {
  cat("\n[INFO] dbtl_a_rar_nort already complete — skipping Section 1.\n")
}

###############################################################################
## SECTION 2 — PASTURE / rr_rich_mn / WITHOUT RegTime
###############################################################################

cat("\n\n################################################################\n")
cat("  SECTION 2: Pasture / rr_rich_mn / no RegTime\n")
cat("################################################################\n")
log_msg(log_file, "SECTION 2 START: pasture / rrrichmn / no-RT")

sec2_cfgs <- list(
  ants = list(
    abun_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(3),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bats = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.7),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bact = list(
    abun_fam = lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.001), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bees = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.7),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  dbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 2),        class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(2),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 2),        class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.8),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  frogs = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.7),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.7),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  f_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 2),        class = shape, resp = abundance),
      prior(beta(1, 9),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  g_birds = list(
    abun_fam = hurdle_negbinomial(),
    priors = c(
      prior(normal(0, 0.5),     class = b,     resp = abundance),
      prior(gamma(3, 4),        class = shape, resp = abundance),
      prior(beta(5, 4),         class = hu,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = list(adapt_delta = 0.9)
  ),
  g_mmls = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 3),        class = shape, resp = abundance),
      prior(beta(2, 8),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  ll_art = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 3),        class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  moths = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 1),        class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  noc_insc = list(
    abun_fam = hurdle_lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(beta(1, 9),         class = hu,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.005), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sdlngs = list(
    abun_fam = hurdle_lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.3),     class = sigma, resp = abundance),
      prior(beta(2, 8),         class = hu,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.3),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  )
)

for (taxon in names(sec2_cfgs)) {
  cfg <- sec2_cfgs[[taxon]]
  fit_fn <- make_fit_fn_2resp(
    taxon          = taxon,
    ds_label       = "p",
    rich_label     = "rar",
    rt_label       = "nort",
    abun_family    = cfg$abun_fam,
    rich_family    = gaussian(),
    rich_resp_name = "rr_rich_mn",
    rich_preds_key = "rrrichmn",
    priors         = cfg$priors,
    data           = data_pasture[[taxon]],
    control        = cfg$ctrl
  )
  init_preds <- list(
    abundance = c("PMeanIndex1_s", "PDeltaIndex1_s"),
    rrrichmn  = c("PMeanIndex1_s", "PDeltaIndex1_s", "abundance_s")
  )
  run_stepwise_taxon(taxon, "p", "rar", "nort", init_preds, fit_fn,
                     log_file, summary_file)
}

log_msg(log_file, "SECTION 2 DONE")

###############################################################################
## SECTION 3 — PASTURE / rr_rich_mn / WITH RegTime
###############################################################################

cat("\n\n################################################################\n")
cat("  SECTION 3: Pasture / rr_rich_mn / with RegTime\n")
cat("################################################################\n")
log_msg(log_file, "SECTION 3 START: pasture / rrrichmn / with-RT")

sec3_cfgs <- list(
  ants = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(3),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bats = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(4, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bact = list(
    abun_fam = lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.001), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bees = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(4, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  dbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(3, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(2),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(4, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.8),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  frogs = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(3, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.7),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  f_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(4, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  g_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = list(adapt_delta = 0.9)
  ),
  g_mmls = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(3, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  ll_art = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(8, 1),        class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  moths = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(8, 1),        class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  noc_insc = list(
    abun_fam = hurdle_lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.005), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sdlngs = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(4, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.3),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  )
)

for (taxon in names(sec3_cfgs)) {
  cfg <- sec3_cfgs[[taxon]]
  fit_fn <- make_fit_fn_4resp(
    taxon          = taxon,
    ds_label       = "p",
    rich_label     = "rar",
    rt_label       = "rt",
    abun_family    = cfg$abun_fam,
    rich_family    = gaussian(),
    rich_resp_name = "rr_rich_mn",
    rich_preds_key = "rrrichmn",
    idx1_resp_name = "PMeanIndex1",
    idx2_resp_name = "PDeltaIndex1",
    priors         = cfg$priors,
    data           = data_pasture[[taxon]],
    control        = cfg$ctrl
  )
  init_preds <- list(
    PMeanIndex1  = c("R_RegTime_s"),
    PDeltaIndex1 = c("R_RegTime_s"),
    abundance    = c("R_RegTime_s", "PMeanIndex1_s", "PDeltaIndex1_s"),
    rrrichmn     = c("R_RegTime_s", "PMeanIndex1_s", "PDeltaIndex1_s", "abundance_s")
  )
  run_stepwise_taxon(taxon, "p", "rar", "rt", init_preds, fit_fn,
                     log_file, summary_file)
}

log_msg(log_file, "SECTION 3 DONE")

###############################################################################
## SECTION 4a — CACAO / rr_rich_mn / WITHOUT RegTime
###############################################################################

cat("\n\n################################################################\n")
cat("  SECTION 4a: Cacao / rr_rich_mn / no RegTime\n")
cat("################################################################\n")
log_msg(log_file, "SECTION 4a START: cacao / rrrichmn / no-RT")

sec4a_cfgs <- list(
  ants = list(
    abun_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(3),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bats = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bact = list(
    abun_fam = lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.001), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bees = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  dbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(2),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.8),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  frogs = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.7),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  f_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(2, 8),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  g_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(5, 4),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = list(adapt_delta = 0.9)
  ),
  g_mmls = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  ll_art = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  moths = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  noc_insc = list(
    abun_fam = hurdle_lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.005), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sdlngs = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.5),      class = shape, resp = abundance),
      prior(beta(1, 7),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.3),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  )
)

for (taxon in names(sec4a_cfgs)) {
  cfg <- sec4a_cfgs[[taxon]]
  fit_fn <- make_fit_fn_2resp(
    taxon          = taxon,
    ds_label       = "c",
    rich_label     = "rar",
    rt_label       = "nort",
    abun_family    = cfg$abun_fam,
    rich_family    = gaussian(),
    rich_resp_name = "rr_rich_mn",
    rich_preds_key = "rrrichmn",
    priors         = cfg$priors,
    data           = data_cacao[[taxon]],
    control        = cfg$ctrl
  )
  init_preds <- list(
    abundance = c("CMeanIndex1_s", "CDeltaIndex1_s"),
    rrrichmn  = c("CMeanIndex1_s", "CDeltaIndex1_s", "abundance_s")
  )
  run_stepwise_taxon(taxon, "c", "rar", "nort", init_preds, fit_fn,
                     log_file, summary_file)
}

log_msg(log_file, "SECTION 4a DONE")

###############################################################################
## SECTION 4b — CACAO / rr_rich_mn / WITH RegTime
###############################################################################

cat("\n\n################################################################\n")
cat("  SECTION 4b: Cacao / rr_rich_mn / with RegTime\n")
cat("################################################################\n")
log_msg(log_file, "SECTION 4b START: cacao / rrrichmn / with-RT")

sec4b_cfgs <- list(
  ants = list(
    abun_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(3),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bats = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bact = list(
    abun_fam = lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.001), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  bees = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  dbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(2),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sbtl = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.8),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  frogs = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.7),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  f_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(2, 8),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  g_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(5, 4),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = list(adapt_delta = 0.9)
  ),
  g_mmls = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  ll_art = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(1),     class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  moths = list(
    abun_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.2),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  noc_insc = list(
    abun_fam = hurdle_lognormal(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.005), class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  ),
  sdlngs = list(
    abun_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.5),      class = shape, resp = abundance),
      prior(beta(1, 7),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rrrichmn),
      prior(exponential(0.3),   class = sigma, resp = rrrichmn)
    ),
    ctrl = NULL
  )
)

for (taxon in names(sec4b_cfgs)) {
  cfg <- sec4b_cfgs[[taxon]]
  fit_fn <- make_fit_fn_4resp(
    taxon          = taxon,
    ds_label       = "c",
    rich_label     = "rar",
    rt_label       = "rt",
    abun_family    = cfg$abun_fam,
    rich_family    = gaussian(),
    rich_resp_name = "rr_rich_mn",
    rich_preds_key = "rrrichmn",
    idx1_resp_name = "CMeanIndex1",
    idx2_resp_name = "CDeltaIndex1",
    priors         = cfg$priors,
    data           = data_cacao[[taxon]],
    control        = cfg$ctrl
  )
  init_preds <- list(
    CMeanIndex1  = c("R_RegTime_s"),
    CDeltaIndex1 = c("R_RegTime_s"),
    abundance    = c("R_RegTime_s", "CMeanIndex1_s", "CDeltaIndex1_s"),
    rrrichmn     = c("R_RegTime_s", "CMeanIndex1_s", "CDeltaIndex1_s", "abundance_s")
  )
  run_stepwise_taxon(taxon, "c", "rar", "rt", init_preds, fit_fn,
                     log_file, summary_file)
}

log_msg(log_file, "SECTION 4b DONE")

###############################################################################
## SECTION 4c — CACAO / raw_rich / WITHOUT RegTime
###############################################################################

cat("\n\n################################################################\n")
cat("  SECTION 4c: Cacao / raw_rich / no RegTime\n")
cat("################################################################\n")
log_msg(log_file, "SECTION 4c START: cacao / rawrich / no-RT")

sec4c_cfgs <- list(
  ants = list(
    abun_fam = poisson(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  bats = list(
    abun_fam = negbinomial(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  bact = list(
    abun_fam = lognormal(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(0.5, 0.5),    class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  bees = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(3, 0.5),      class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  dbtl = list(
    abun_fam = negbinomial(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  sbtl = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(1, 0.5),      class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  frogs = list(
    abun_fam = negbinomial(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  f_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(2, 8),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(8, 1),        class = shape, resp = rawrich),
      prior(beta(2, 8),         class = zi,    resp = rawrich)
    ),
    ctrl = NULL
  ),
  g_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(5, 4),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(beta(5, 4),         class = zi,    resp = rawrich)
    ),
    ctrl = list(adapt_delta = 0.9)
  ),
  g_mmls = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(beta(2, 8),         class = zi,    resp = rawrich)
    ),
    ctrl = NULL
  ),
  ll_art = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(3, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(10, 1),       class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  moths = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(8, 0.5),      class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  noc_insc = list(
    abun_fam = hurdle_lognormal(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.3),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(12, 1),       class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  sdlngs = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.5),      class = shape, resp = abundance),
      prior(beta(1, 7),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(8, 1),        class = shape, resp = rawrich),
      prior(beta(1, 7),         class = zi,    resp = rawrich)
    ),
    ctrl = NULL
  )
)

for (taxon in names(sec4c_cfgs)) {
  cfg <- sec4c_cfgs[[taxon]]
  fit_fn <- make_fit_fn_2resp(
    taxon          = taxon,
    ds_label       = "c",
    rich_label     = "raw",
    rt_label       = "nort",
    abun_family    = cfg$abun_fam,
    rich_family    = cfg$rich_fam,
    rich_resp_name = "raw_rich",
    rich_preds_key = "rawrich",
    priors         = cfg$priors,
    data           = data_cacao[[taxon]],
    control        = cfg$ctrl
  )
  init_preds <- list(
    abundance = c("CMeanIndex1_s", "CDeltaIndex1_s"),
    rawrich   = c("CMeanIndex1_s", "CDeltaIndex1_s", "abundance_s")
  )
  run_stepwise_taxon(taxon, "c", "raw", "nort", init_preds, fit_fn,
                     log_file, summary_file)
}

log_msg(log_file, "SECTION 4c DONE")

###############################################################################
## SECTION 4d — CACAO / raw_rich / WITH RegTime
###############################################################################

cat("\n\n################################################################\n")
cat("  SECTION 4d: Cacao / raw_rich / with RegTime\n")
cat("################################################################\n")
log_msg(log_file, "SECTION 4d START: cacao / rawrich / with-RT")

sec4d_cfgs <- list(
  ants = list(
    abun_fam = poisson(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  bats = list(
    abun_fam = negbinomial(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  bact = list(
    abun_fam = lognormal(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.5),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(0.5, 0.5),    class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  bees = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(3, 0.5),      class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  dbtl = list(
    abun_fam = negbinomial(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  sbtl = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(1, 0.5),      class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  frogs = list(
    abun_fam = negbinomial(),
    rich_fam = poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich)
    ),
    ctrl = NULL
  ),
  f_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(2, 8),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(8, 1),        class = shape, resp = rawrich),
      prior(beta(2, 8),         class = zi,    resp = rawrich)
    ),
    ctrl = NULL
  ),
  g_birds = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(beta(5, 4),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(beta(5, 4),         class = zi,    resp = rawrich)
    ),
    ctrl = list(adapt_delta = 0.9)
  ),
  g_mmls = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_poisson(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1.5, 0.5),    class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(beta(2, 8),         class = zi,    resp = rawrich)
    ),
    ctrl = NULL
  ),
  ll_art = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(3, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(10, 1),       class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  moths = list(
    abun_fam = negbinomial(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(1, 0.5),      class = shape, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(8, 0.5),      class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  noc_insc = list(
    abun_fam = hurdle_lognormal(),
    rich_fam = negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(normal(0, 0.3),     class = sigma, resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(12, 1),       class = shape, resp = rawrich)
    ),
    ctrl = NULL
  ),
  sdlngs = list(
    abun_fam = zero_inflated_negbinomial(),
    rich_fam = zero_inflated_negbinomial(),
    priors = c(
      prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
      prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
      prior(normal(0, 1),       class = b,     resp = abundance),
      prior(gamma(2, 0.5),      class = shape, resp = abundance),
      prior(beta(1, 7),         class = zi,    resp = abundance),
      prior(normal(0, 1),       class = b,     resp = rawrich),
      prior(gamma(8, 1),        class = shape, resp = rawrich),
      prior(beta(1, 7),         class = zi,    resp = rawrich)
    ),
    ctrl = NULL
  )
)

for (taxon in names(sec4d_cfgs)) {
  cfg <- sec4d_cfgs[[taxon]]
  fit_fn <- make_fit_fn_4resp(
    taxon          = taxon,
    ds_label       = "c",
    rich_label     = "raw",
    rt_label       = "rt",
    abun_family    = cfg$abun_fam,
    rich_family    = cfg$rich_fam,
    rich_resp_name = "raw_rich",
    rich_preds_key = "rawrich",
    idx1_resp_name = "CMeanIndex1",
    idx2_resp_name = "CDeltaIndex1",
    priors         = cfg$priors,
    data           = data_cacao[[taxon]],
    control        = cfg$ctrl
  )
  init_preds <- list(
    CMeanIndex1  = c("R_RegTime_s"),
    CDeltaIndex1 = c("R_RegTime_s"),
    abundance    = c("R_RegTime_s", "CMeanIndex1_s", "CDeltaIndex1_s"),
    rawrich      = c("R_RegTime_s", "CMeanIndex1_s", "CDeltaIndex1_s", "abundance_s")
  )
  run_stepwise_taxon(taxon, "c", "raw", "rt", init_preds, fit_fn,
                     log_file, summary_file)
}

log_msg(log_file, "SECTION 4d DONE")

###############################################################################
## FINAL SUMMARY
###############################################################################

cat("\n\n################################################################\n")
cat("  ALL SECTIONS COMPLETE\n")
cat("################################################################\n")
cat(sprintf("  Progress log : %s\n", log_file))
cat(sprintf("  Run summary  : %s\n", summary_file))
cat(sprintf("  Models       : %s\n", here("Output/Models_stepwise")))
cat(sprintf("  Results      : %s\n", here("Output/model_selection_stepwise")))
log_msg(log_file, "RUN COMPLETE")
