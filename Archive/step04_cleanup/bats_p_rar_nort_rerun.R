###############################################################################
## Scripts/bats_p_rar_nort_rerun.R
##
## Standalone re-run of bats / pasture / rr_rich_mn / no-RegTime after the
## filter_priors_for_step fix was added to 04_SEMs_continued.R.
##
## Safe to run concurrently with the main queue because:
##   - Uses stan_tmp_bats_rerun (separate TMPDIR → no DLL collisions)
##   - Writes only to bats_p_rar_nort_step*.rds, which the main process
##     skipped past (bats errored at step 2 and the queue moved on).
##
## Run from project root:
##   "C:\Program Files\R\R-4.5.3\bin\Rscript.exe" --vanilla \
##     "Scripts/bats_p_rar_nort_rerun.R" > Output/bats_rerun.log 2>&1
###############################################################################

library(brms)
library(dplyr)
library(here)

## Separate TMPDIR to avoid Stan DLL conflicts with the running main queue
if (!dir.exists(here("stan_tmp_bats_rerun"))) dir.create(here("stan_tmp_bats_rerun"))
Sys.setenv(TMPDIR = here("stan_tmp_bats_rerun"))

dir.create(here("Output/Models_stepwise"),          showWarnings = FALSE, recursive = TRUE)
dir.create(here("Output/model_selection_stepwise"), showWarnings = FALSE, recursive = TRUE)

###############################################################################
## DATA (mirrors 04_SEMs_continued.R exactly)
###############################################################################

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all_tmp <- Map(function(taxon_df, taxon_name) {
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

data_pasture_bats <-
  resp_data[["bats"]] %>%
  rename(Plot_ID = plot) %>%
  left_join(exp_data, by = "Plot_ID") %>%
  select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
         abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
  filter(!Plot_ID %in% c("PR35", "CR15")) %>%
  mutate(
    group       = "bats",
    RegTime     = if_else(RegTime == 55, 120, RegTime),
    IsOldGrowth = if_else(RegTime == 120, 1, 0)
  ) %>%
  left_join(data_all_tmp[["bats"]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
  filter(!Treatment2 %in% c("active cacao", "cacao regeneration early",
                             "cacao regeneration late")) %>%
  mutate(
    R_RegTime_s    = scale(R_RegTime)[, 1],
    PMeanIndex1_s  = scale(PMeanIndex1)[, 1],
    PDeltaIndex1_s = scale(PDeltaIndex1)[, 1],
    abundance_s    = scale(abundance)[, 1]
  )

cat(sprintf("\nbats pasture data: %d rows\n", nrow(data_pasture_bats)))
cat("PMeanIndex1_s  — n_unique:", length(unique(data_pasture_bats$PMeanIndex1_s)),
    " NAs:", sum(is.na(data_pasture_bats$PMeanIndex1_s)), "\n")
cat("PDeltaIndex1_s — n_unique:", length(unique(data_pasture_bats$PDeltaIndex1_s)),
    " NAs:", sum(is.na(data_pasture_bats$PDeltaIndex1_s)), "\n")
cat("abundance      — n_unique:", length(unique(data_pasture_bats$abundance)),
    " NAs:", sum(is.na(data_pasture_bats$abundance)), "\n")

###############################################################################
## HELPERS  (identical to 04_SEMs_continued.R)
###############################################################################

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

lc_print_stop <- function(prev_fit, new_fit, label = "") {
  lc <- loo_compare(prev_fit, new_fit)
  cat(sprintf("\nLOO comparison — %s:\n", label)); print(lc)
  d    <- abs(lc[2, "elpd_diff"])
  se   <- lc[2, "se_diff"]
  stop <- d > 2 * se
  cat(sprintf("  |elpd_diff|=%.2f,  2*se_diff=%.2f  =>  %s\n",
              d, 2 * se,
              if (stop) "STOP (significantly worse)" else "CONTINUE"))
  stop
}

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

preds_to_rhs <- function(preds) {
  if (length(preds) == 0L) "1" else paste(preds, collapse = " + ")
}

## Strip class=b blanket priors for responses that have become intercept-only.
## brms 2.23.0 raises a hard error when a prior is specified for a class/resp
## combination that has no matching parameters.
filter_priors_for_step <- function(priors, preds_list) {
  p    <- as.data.frame(priors)
  keep <- vapply(seq_len(nrow(p)), function(i) {
    cls  <- as.character(p$class[i])
    resp <- as.character(p$resp[i])
    coef <- as.character(p$coef[i])
    if (!is.na(cls) && cls == "b" &&
        !is.na(coef) && nchar(coef) == 0L &&
        !is.na(resp) && nchar(resp) > 0L &&
        resp %in% names(preds_list)) {
      return(length(preds_list[[resp]]) > 0L)
    }
    TRUE
  }, logical(1L))
  priors[keep, , drop = FALSE]
}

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

log_msg <- function(log_file, msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = log_file, append = TRUE)
}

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

run_stepwise_taxon <- function(
  taxon, ds, rich, rt,
  init_preds,
  fit_fn,
  log_file     = here("Output/stepwise_progress.log"),
  summary_file = here("Output/model_selection_stepwise/run_summary.csv")
) {
  tag <- paste(taxon, ds, rich, rt, sep = "_")
  cat(sprintf("\n\n%s\n[%s]\n%s\n", strrep("=", 72), tag, strrep("=", 72)))
  log_msg(log_file, sprintf("START: %s", tag))

  result <- tryCatch({

    preds  <- init_preds
    step_n <- 0L

    curr_fit <- fit_fn(preds, step_n)
    cat(sprintf("\n[Step 0] Summary:\n")); print(summary(curr_fit))
    all_fits <- list(curr_fit)

    repeat {
      cands <- stepwise_candidates(curr_fit)
      to_rm <- print_step_candidates(
        cands,
        sprintf("Step %d -> %d  [%s]", step_n, step_n + 1L, tag))

      if (is.null(to_rm)) {
        cat(sprintf("\n  All paths protected at step %d — STOP.\n", step_n))
        break
      }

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

      preds[[resp_key]] <- setdiff(preds[[resp_key]], pred_val)
      step_n            <- step_n + 1L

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

      all_fits[[length(all_fits) + 1L]] <- new_fit
      curr_fit <- new_fit
    }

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

###############################################################################
## BATS SECTION 2 CONFIG AND RUN
###############################################################################

log_file     <- here("Output/stepwise_progress.log")
summary_file <- here("Output/model_selection_stepwise/run_summary.csv")

bats_priors <- c(
  prior(normal(0, 1),       class = b,     resp = abundance),
  prior(gamma(2, 0.7),      class = shape, resp = abundance),
  prior(normal(0, 1),       class = b,     resp = rrrichmn),
  prior(exponential(1),     class = sigma, resp = rrrichmn)
)

fit_fn_bats <- make_fit_fn_2resp(
  taxon          = "bats",
  ds_label       = "p",
  rich_label     = "rar",
  rt_label       = "nort",
  abun_family    = negbinomial(),
  rich_family    = gaussian(),
  rich_resp_name = "rr_rich_mn",
  rich_preds_key = "rrrichmn",
  priors         = bats_priors,
  data           = data_pasture_bats,
  control        = NULL
)

init_preds_bats <- list(
  abundance = c("PMeanIndex1_s", "PDeltaIndex1_s"),
  rrrichmn  = c("PMeanIndex1_s", "PDeltaIndex1_s", "abundance_s")
)

cat("\n\n")
cat("################################################################\n")
cat("  RERUN: bats / pasture / rr_rich_mn / no RegTime\n")
cat("  (with filter_priors_for_step fix)\n")
cat("################################################################\n")
log_msg(log_file, "RERUN START: bats_p_rar_nort (filter_priors_for_step fix)")

result <- run_stepwise_taxon(
  "bats", "p", "rar", "nort",
  init_preds_bats, fit_fn_bats,
  log_file, summary_file
)

cat(sprintf("\n\nFINISHED — status: %s\n", result$status))
if (!is.null(result$step))
  cat(sprintf("Selected step: %d\n", result$step))
