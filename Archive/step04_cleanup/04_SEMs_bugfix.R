###############################################################################
## Scripts/04_SEMs_bugfix.R
##
## Continues stepwise model selection for the 59 "bug"-classified
## taxon×section combinations in Output/model_selection_stepwise/stop_diagnosis.csv.
##
## Bug: the old lc_print_stop() used abs(elpd_diff) and stopped whenever
##   consecutive models differed — regardless of direction.  When the
##   simpler model was *better* the loop wrongly reverted and terminated.
##
## Fix already applied in 04_SEMs_continued.R: lc_print_stop() now passes
##   models as a named list, checks rownames(lc)[2]=="new_fit", and only
##   stops when the new model is significantly WORSE.
##
## Strategy per bug tag:
##   1. Load {tag}_step{N+1}.rds  (the better model that was wrongly rejected)
##   2. Reconstruct preds_list from fixef() parameter names
##   3. Continue stepwise loop with corrected lc_print_stop
##   4. Save new steps as step{N+2}.rds, step{N+3}.rds, …
##   5. Overwrite _selected_summary.csv / _loo_seq.csv / _bayes_r2.csv
##   6. Append new "completed" row to run_summary.csv
##
## Run:
##   "C:\Program Files\R\R-4.5.3\bin\Rscript.exe" --vanilla \
##     "Scripts/04_SEMs_bugfix.R" > Output/bugfix_run.log 2>&1
###############################################################################

library(here)   # must load first so the path functions below can use here()

## ── 1.  Source helpers + data from main script ────────────────────────────────
## Evaluate lines 1 through the summary_file definition (line 493).
## This loads: brms/dplyr/here, all data objects (data_all/data_pasture/data_cacao
## with scaled predictors), all helper functions (including the FIXED
## lc_print_stop), filter_priors_for_step, factory functions, log_file,
## summary_file — without executing any section loop.
{
  main_lines  <- readLines(here("Scripts/04_SEMs_continued.R"))
  helpers_end <- tail(grep("^summary_file\\s*<-", main_lines), 1L)
  cat(sprintf("[setup] sourcing main script lines 1-%d\n", helpers_end))
  eval(parse(text = paste(main_lines[seq_len(helpers_end)], collapse = "\n")),
       envir = globalenv())
  cat(sprintf("[setup] helpers loaded; log_file = %s\n", log_file))
}

## ── 2.  Extract section config objects ───────────────────────────────────────
## For each sec*_cfgs: find its `<- list(` start line, then find the next
## `for (taxon in names(` line and stop one line before it.
extract_cfg <- function(cfg_name) {
  main_lines <- readLines(here("Scripts/04_SEMs_continued.R"))
  start <- grep(paste0("^", cfg_name, " <- list\\("), main_lines)[1L]
  for_lines <- grep("^for \\(taxon in names\\(", main_lines)
  end <- min(for_lines[for_lines > start]) - 1L
  cat(sprintf("[setup] extracting %s  (lines %d-%d)\n", cfg_name, start, end))
  eval(parse(text = paste(main_lines[start:end], collapse = "\n")),
       envir = globalenv())
}
extract_cfg("sec2_cfgs")
extract_cfg("sec3_cfgs")
extract_cfg("sec4a_cfgs")
extract_cfg("sec4b_cfgs")
extract_cfg("sec4c_cfgs")
extract_cfg("sec4d_cfgs")
cat("[setup] all section configs loaded\n\n")

## ── 3.  New helpers ───────────────────────────────────────────────────────────

## Reconstruct preds_list from a brmsfit's fixef() output.
## Parameter names in a multivariate brmsfit follow "{resp_key}_{predictor}".
## resp_keys are matched longest-first to avoid false prefix matches.
reconstruct_preds <- function(fit, resp_keys) {
  fe     <- as.data.frame(fixef(fit))
  params <- rownames(fe)
  params <- params[!grepl("Intercept", params)]

  preds <- setNames(lapply(seq_along(resp_keys), function(i) character(0L)),
                    resp_keys)

  for (p in params) {
    for (k in resp_keys[order(-nchar(resp_keys))]) {
      pfx <- paste0(k, "_")
      if (startsWith(p, pfx)) {
        pred_name  <- substr(p, nchar(pfx) + 1L, nchar(p))
        preds[[k]] <- c(preds[[k]], pred_name)
        break
      }
    }
  }
  preds
}

## Return the brms-sanitised response-key vector for each section.
get_resp_keys <- function(ds, rich, rt) {
  if      (ds == "p" && rt == "nort")
    c("abundance", "rrrichmn")
  else if (ds == "p" && rt == "rt")
    c("PMeanIndex1", "PDeltaIndex1", "abundance", "rrrichmn")
  else if (ds == "c" && rich == "rar" && rt == "nort")
    c("abundance", "rrrichmn")
  else if (ds == "c" && rich == "rar" && rt == "rt")
    c("CMeanIndex1", "CDeltaIndex1", "abundance", "rrrichmn")
  else if (ds == "c" && rich == "raw" && rt == "nort")
    c("abundance", "rawrich")
  else if (ds == "c" && rich == "raw" && rt == "rt")
    c("CMeanIndex1", "CDeltaIndex1", "abundance", "rawrich")
  else
    stop(sprintf("Unknown section: ds=%s rich=%s rt=%s", ds, rich, rt))
}

## Build the fitting function for a given tag using the authoritative configs.
make_fit_fn_for_tag <- function(taxon, ds, rich, rt) {
  if (ds == "p" && rt == "nort") {
    cfg <- sec2_cfgs[[taxon]]
    make_fit_fn_2resp(
      taxon = taxon, ds_label = "p", rich_label = "rar", rt_label = "nort",
      abun_family = cfg$abun_fam, rich_family = gaussian(),
      rich_resp_name = "rr_rich_mn", rich_preds_key = "rrrichmn",
      priors = cfg$priors, data = data_pasture[[taxon]], control = cfg$ctrl)

  } else if (ds == "p" && rt == "rt") {
    cfg <- sec3_cfgs[[taxon]]
    make_fit_fn_4resp(
      taxon = taxon, ds_label = "p", rich_label = "rar", rt_label = "rt",
      abun_family = cfg$abun_fam, rich_family = gaussian(),
      rich_resp_name = "rr_rich_mn", rich_preds_key = "rrrichmn",
      idx1_resp_name = "PMeanIndex1", idx2_resp_name = "PDeltaIndex1",
      priors = cfg$priors, data = data_pasture[[taxon]], control = cfg$ctrl)

  } else if (ds == "c" && rich == "rar" && rt == "nort") {
    cfg <- sec4a_cfgs[[taxon]]
    make_fit_fn_2resp(
      taxon = taxon, ds_label = "c", rich_label = "rar", rt_label = "nort",
      abun_family = cfg$abun_fam, rich_family = gaussian(),
      rich_resp_name = "rr_rich_mn", rich_preds_key = "rrrichmn",
      priors = cfg$priors, data = data_cacao[[taxon]], control = cfg$ctrl)

  } else if (ds == "c" && rich == "rar" && rt == "rt") {
    cfg <- sec4b_cfgs[[taxon]]
    make_fit_fn_4resp(
      taxon = taxon, ds_label = "c", rich_label = "rar", rt_label = "rt",
      abun_family = cfg$abun_fam, rich_family = gaussian(),
      rich_resp_name = "rr_rich_mn", rich_preds_key = "rrrichmn",
      idx1_resp_name = "CMeanIndex1", idx2_resp_name = "CDeltaIndex1",
      priors = cfg$priors, data = data_cacao[[taxon]], control = cfg$ctrl)

  } else if (ds == "c" && rich == "raw" && rt == "nort") {
    cfg <- sec4c_cfgs[[taxon]]
    make_fit_fn_2resp(
      taxon = taxon, ds_label = "c", rich_label = "raw", rt_label = "nort",
      abun_family = cfg$abun_fam, rich_family = cfg$rich_fam,
      rich_resp_name = "raw_rich", rich_preds_key = "rawrich",
      priors = cfg$priors, data = data_cacao[[taxon]], control = cfg$ctrl)

  } else if (ds == "c" && rich == "raw" && rt == "rt") {
    cfg <- sec4d_cfgs[[taxon]]
    make_fit_fn_4resp(
      taxon = taxon, ds_label = "c", rich_label = "raw", rt_label = "rt",
      abun_family = cfg$abun_fam, rich_family = cfg$rich_fam,
      rich_resp_name = "raw_rich", rich_preds_key = "rawrich",
      idx1_resp_name = "CMeanIndex1", idx2_resp_name = "CDeltaIndex1",
      priors = cfg$priors, data = data_cacao[[taxon]], control = cfg$ctrl)

  } else {
    stop(sprintf("Unknown section: ds=%s rich=%s rt=%s", ds, rich, rt))
  }
}

## ── 4.  Continuation loop ─────────────────────────────────────────────────────
## Picks up from curr_fit (= step start_step) and runs the corrected stepwise
## loop until all paths are protected or LOO stops.
continue_stepwise <- function(
  taxon, ds, rich, rt,
  start_step,  ## N+1: the step we resume from
  curr_fit,    ## already-loaded brmsfit at start_step
  preds,       ## reconstructed preds_list from curr_fit
  fit_fn,      ## factory fit function
  log_file, summary_file
) {
  tag    <- paste(taxon, ds, rich, rt, sep = "_")
  step_n <- as.integer(start_step)

  cat(sprintf("\n\n%s\n[CONTINUE %s  start_step=%d]\n%s\n",
              strrep("=", 72), tag, step_n, strrep("=", 72)))
  log_msg(log_file, sprintf("CONTINUE: %s  start_step=%d", tag, step_n))

  result <- tryCatch({

    all_fits <- list(curr_fit)

    repeat {
      cands <- stepwise_candidates(curr_fit)
      to_rm <- print_step_candidates(
        cands, sprintf("Step %d -> %d  [%s]", step_n, step_n + 1L, tag))

      if (is.null(to_rm)) {
        cat(sprintf("\n  All paths protected at step %d — STOP.\n", step_n))
        break
      }

      ## Decode response + predictor using longest-key-first matching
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
      step_n <- step_n + 1L

      new_fit <- fit_fn(preds, step_n)
      cat(sprintf("\n[Step %d] Summary:\n", step_n)); print(summary(new_fit))

      stop_flag <- safe_loo_compare(
        curr_fit, new_fit,
        sprintf("m%d vs m%d  (removed %s from %s)",
                step_n - 1L, step_n, pred_val, resp_key))

      if (stop_flag) {
        cat(sprintf("\n  STOP: m%d worse than m%d — reverting.\n",
                    step_n, step_n - 1L))
        preds[[resp_key]] <- c(preds[[resp_key]], pred_val)
        step_n <- step_n - 1L
        break
      }

      all_fits[[length(all_fits) + 1L]] <- new_fit
      curr_fit <- new_fit
    }

    ## Save results (overwrites the stale CSVs from the original run)
    r2 <- bayes_R2(curr_fit)
    loo_seq <- tryCatch(
      if (length(all_fits) >= 2L) do.call(loo_compare, all_fits)
        else as.data.frame(matrix(NA_real_, 0L, 0L)),
      error = function(e) {
        cat(sprintf("  [WARN] final loo_compare: %s\n", conditionMessage(e)))
        as.data.frame(matrix(NA_real_, 0L, 0L))
      }
    )

    save_results(taxon, ds, rich, rt, curr_fit, loo_seq, as.data.frame(r2))
    log_msg(log_file, sprintf("DONE: %s  selected_step=%d", tag, step_n))
    append_summary(summary_file, taxon, ds, rich, rt,
                   "completed", step_n,
                   sprintf("bug_continuation_from_step%d", start_step))

    ## Free accumulated fit objects before returning
    rm(all_fits, curr_fit)
    gc(full = TRUE)

    invisible(list(status = "completed", step = step_n))

  }, error = function(e) {
    msg <- conditionMessage(e)
    cat(sprintf("\n[ERROR] %s — %s\n", tag, msg))
    log_msg(log_file,
            sprintf("ERROR in continuation: %s — %s", tag, msg))
    append_summary(summary_file, taxon, ds, rich, rt,
                   "error", NA_integer_,
                   sprintf("continuation_from_step%d: %s", start_step, msg))
    invisible(list(status = "error", message = msg))
  })

  result
}

## ── 5.  Main dispatch loop ────────────────────────────────────────────────────

diag <- read.csv(
  here("Output/model_selection_stepwise/stop_diagnosis.csv"),
  stringsAsFactors = FALSE)
bugs <- diag[diag$classification == "bug", ]
cat(sprintf("Bug tags to process: %d\n\n", nrow(bugs)))

log_msg(log_file, sprintf("BUGFIX RUN START: %d tags", nrow(bugs)))

for (i in seq_len(nrow(bugs))) {

  row    <- bugs[i, ]
  tag    <- row$tag
  orig_N <- as.integer(row$selected_step)

  ## Parse {taxon}_{ds}_{rich}_{rt}:
  ##   last 3 tokens = rt, rich, ds  (in reverse); taxon = everything before
  parts <- strsplit(tag, "_")[[1L]]
  n     <- length(parts)
  rt    <- parts[n]
  rich  <- parts[n - 1L]
  ds    <- parts[n - 2L]
  taxon <- paste(parts[seq_len(n - 3L)], collapse = "_")

  cat(sprintf("\n[%d/%d] %s  orig_step=%d → continuing from step %d\n",
              i, nrow(bugs), tag, orig_N, orig_N + 1L))

  ## ── Skip guard: already completed in a prior bugfix run attempt ───────────
  if (file.exists(summary_file)) {
    prev_rows <- read.csv(summary_file, stringsAsFactors = FALSE)
    already <- any(prev_rows$taxon == taxon & prev_rows$ds == ds &
                   prev_rows$rich == rich  & prev_rows$rt  == rt  &
                   prev_rows$status == "completed" &
                   grepl("bug_continuation", prev_rows$note, fixed = TRUE))
    if (already) {
      cat(sprintf("  [SKIP] already completed in prior bugfix run\n"))
      log_msg(log_file, sprintf("SKIP: %s (already completed)", tag))
      next
    }
  }

  ## ── Verify step N+1 file ──────────────────────────────────────────────────
  rds_path <- here("Output/Models_stepwise",
                   sprintf("%s_step%d.rds", tag, orig_N + 1L))
  if (!file.exists(rds_path)) {
    msg <- sprintf("step%d.rds not found: %s", orig_N + 1L, rds_path)
    cat(sprintf("  [SKIP] %s\n", msg))
    log_msg(log_file, sprintf("SKIP: %s — %s", tag, msg))
    next
  }

  ## ── Load step N+1 ─────────────────────────────────────────────────────────
  curr_fit <- tryCatch(
    readRDS(rds_path),
    error = function(e) {
      cat(sprintf("  [ERROR] Cannot load %s: %s\n",
                  basename(rds_path), conditionMessage(e)))
      NULL
    }
  )
  if (is.null(curr_fit)) {
    log_msg(log_file, sprintf("ERROR: %s — failed to load %s",
                              tag, basename(rds_path)))
    next
  }

  ## ── Reconstruct preds and build fit_fn ───────────────────────────────────
  resp_keys <- tryCatch(
    get_resp_keys(ds, rich, rt),
    error = function(e) {
      cat(sprintf("  [ERROR] Unknown section: %s\n", conditionMessage(e))); NULL
    }
  )
  if (is.null(resp_keys)) next

  preds <- reconstruct_preds(curr_fit, resp_keys)
  cat("  Reconstructed preds:\n")
  for (k in names(preds))
    cat(sprintf("    %s: [%s]\n", k,
                if (length(preds[[k]]) == 0) "<intercept only>"
                else paste(preds[[k]], collapse = ", ")))

  fit_fn <- tryCatch(
    make_fit_fn_for_tag(taxon, ds, rich, rt),
    error = function(e) {
      cat(sprintf("  [ERROR] Cannot build fit_fn: %s\n", conditionMessage(e))); NULL
    }
  )
  if (is.null(fit_fn)) next

  ## ── Continue stepwise selection ───────────────────────────────────────────
  continue_stepwise(
    taxon = taxon, ds = ds, rich = rich, rt = rt,
    start_step   = orig_N + 1L,
    curr_fit     = curr_fit,
    preds        = preds,
    fit_fn       = fit_fn,
    log_file     = log_file,
    summary_file = summary_file
  )

  ## Explicitly free the large objects held by this iteration and force GC
  ## to prevent cumulative memory bloat across the 59-tag loop.
  rm(curr_fit, fit_fn, preds, resp_keys)
  gc(full = TRUE)
}

log_msg(log_file, "BUGFIX RUN COMPLETE")
cat("\n\n################################################################\n")
cat("  BUGFIX RUN COMPLETE\n")
cat(sprintf("  Progress : %s\n", log_file))
cat(sprintf("  Summary  : %s\n", summary_file))
cat("################################################################\n")
