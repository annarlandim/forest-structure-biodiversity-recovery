###############################################################################
## step07_loop.R
## Full hypothesis decomposition loop: all taxa × steps × subsets × sections.
## READ-ONLY — no model fitting. Draws from M1 (or M4 for og) posteriors only.
##
## Step 06 subsets : rec, recP, recC  → M1 = <taxon>_<code>_1.rds / _rr_1.rds
##                   og               → M4 = <taxon>_og_4.rds   / _og_rr_4.rds
## Step 05 subsets : a, p, c         → M1 = <taxon>_<code>_1.rds / _rr_1.rds
##
## Section A: rr_rich_mn (no _rr_ infix) — skip ants and g_birds
## Section B: raw_rich   (_rr_ infix)    — all taxa
##
## brms parameter naming:
##   b_<resp_stripped>_<coef_verbatim>
##   resp_stripped = gsub("[^[:alnum:]]","",resp_varname)
##   coef_verbatim = predictor name with underscores preserved
##
## Fix 1 (time_abund_energy): t_abun * b_abund added to total_time
## Fix 2 (Section A skip):    ants and g_birds skipped in Section A
###############################################################################

suppressPackageStartupMessages({
  library(brms)
  library(here)
})

## ── Output directories ──────────────────────────────────────────────────────
out_dir <- here("Output/model_selection_07")
sum_dir <- here("Output/model_selection_07/step07_summaries")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(sum_dir, showWarnings = FALSE, recursive = TRUE)

## ── Console log tee ─────────────────────────────────────────────────────────
log_con <- file(file.path(out_dir, "step07_loop_console.txt"), open = "wt")
msg <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = log_con)
}

## ── Helpers ─────────────────────────────────────────────────────────────────
p_direction  <- function(x) { pp <- mean(x > 0, na.rm = TRUE); max(pp, 1 - pp) }
strip_resp   <- function(x) gsub("[^[:alnum:]]", "", x)   # response tags only
is_absent_v  <- function(x) all(is.na(x))
mk_b         <- function(resp_rtag, coef_verbatim) paste0("b_", resp_rtag, "_", coef_verbatim)

summ_vec <- function(x, name) {
  if (is_absent_v(x))
    return(data.frame(quantity = name, median = NA_real_, q2.5 = NA_real_,
                      q97.5 = NA_real_, P_direction = NA_real_,
                      stringsAsFactors = FALSE))
  data.frame(
    quantity    = name,
    median      = median(x),
    q2.5        = quantile(x, 0.025),
    q97.5       = quantile(x, 0.975),
    P_direction = p_direction(x),
    stringsAsFactors = FALSE
  )
}

support_label <- function(med, lo, hi) {
  if (is.na(med)) return("ABSENT")
  if ((lo > 0) | (hi < 0)) return("supported")
  if (abs(med) < 0.05)      return("null")
  return("ambiguous")
}

## ── Cell manifest ───────────────────────────────────────────────────────────
sec_a_skip <- c("ants", "g_birds")   # Fix 2: skip in Section A only

## Discover taxa from rec files (most complete set)
rec_files <- list.files(here("Output/Models_06"), pattern = "_rec_1\\.rds$")
all_taxa  <- sort(sub("_rec_1\\.rds$", "", rec_files))
msg("Discovered ", length(all_taxa), " taxa: ", paste(all_taxa, collapse = ", "))

## Build manifest: one row per cell
cells <- do.call(rbind, lapply(all_taxa, function(taxon) {
  rows <- list()

  ## Step 06: rec, recP, recC → M1
  for (code in c("rec", "recP", "recC")) {
    for (sec in c("A", "B")) {
      if (sec == "A" && taxon %in% sec_a_skip) next
      infix  <- if (sec == "B") "_rr" else ""
      fname  <- paste0(taxon, "_", code, infix, "_1.rds")
      fpath  <- here("Output/Models_06", fname)
      rows[[length(rows)+1]] <- data.frame(
        taxon = taxon, step = "06", subset = code, section = sec,
        model_num = "1", rds = fpath, exists = file.exists(fpath),
        stringsAsFactors = FALSE)
    }
  }

  ## Step 06: og → M4 (no M1 exists; time absent by design)
  for (sec in c("A", "B")) {
    if (sec == "A" && taxon %in% sec_a_skip) next
    infix  <- if (sec == "B") "_rr" else ""
    fname  <- paste0(taxon, "_og", infix, "_4.rds")
    fpath  <- here("Output/Models_06", fname)
    rows[[length(rows)+1]] <- data.frame(
      taxon = taxon, step = "06", subset = "og", section = sec,
      model_num = "4", rds = fpath, exists = file.exists(fpath),
      stringsAsFactors = FALSE)
  }

  ## Step 05: a, p, c → M1
  for (code in c("a", "p", "c")) {
    for (sec in c("A", "B")) {
      if (sec == "A" && taxon %in% sec_a_skip) next
      infix  <- if (sec == "B") "_rr" else ""
      fname  <- paste0(taxon, "_", code, infix, "_1.rds")
      fpath  <- here("Output/Models", fname)
      rows[[length(rows)+1]] <- data.frame(
        taxon = taxon, step = "05", subset = code, section = sec,
        model_num = "1", rds = fpath, exists = file.exists(fpath),
        stringsAsFactors = FALSE)
    }
  }

  do.call(rbind, rows)
}))

n_expected <- nrow(cells)
n_missing  <- sum(!cells$exists)
msg("Manifest: ", n_expected, " expected cells | ", n_missing, " missing .rds files")
if (n_missing > 0) {
  miss <- cells[!cells$exists, c("taxon","step","subset","section")]
  msg("  Missing files:\n", paste(apply(miss,1,paste,collapse="|"), collapse="\n  "))
}

## ── Per-cell decomposition function ─────────────────────────────────────────
run_cell <- function(taxon, step, subset, section, model_num, rds_path) {

  run_tag <- paste0("step", step, "_", subset, "_sec", section, "_", taxon)
  is_og   <- (subset == "og")

  ## Load
  fit <- tryCatch(readRDS(rds_path), error = function(e) {
    msg("  ERROR loading ", basename(rds_path), ": ", conditionMessage(e))
    return(NULL)
  })
  if (is.null(fit)) return(list(status = "load_error", run_tag = run_tag))

  ## ── Path identification ──────────────────────────────────────────────────
  fml_list <- fit$formula$forms
  fam_names <- names(fit$family)

  ## Identify response tags
  mean_tag <- delta_tag <- rich_tag <- NULL
  for (fn in fam_names) {
    if (fn == "abundance") next
    if (fn %in% c("rrrichmn", "rawrich")) { rich_tag <- fn; next }
    resp_var <- as.character(fml_list[[fn]]$formula[[2]])
    if (grepl("Mean|mean", resp_var)) mean_tag  <- fn
    else                              delta_tag <- fn
  }
  rich_tag <- if ("rrrichmn" %in% fam_names) "rrrichmn" else "rawrich"

  mean_var_raw  <- as.character(fml_list[[mean_tag]]$formula[[2]])
  delta_var_raw <- as.character(fml_list[[delta_tag]]$formula[[2]])
  mean_s   <- paste0(mean_var_raw,  "_s")
  delta_s  <- paste0(delta_var_raw, "_s")
  mean_rtag  <- strip_resp(mean_var_raw)
  delta_rtag <- strip_resp(delta_var_raw)
  rich_rtag  <- rich_tag
  abun_rtag  <- "abundance"

  ## Path presence
  path_check <- lapply(fml_list, function(f) all.vars(f$formula)[-1])
  rhs_mean  <- path_check[[mean_tag]]
  rhs_delta <- path_check[[delta_tag]]
  rhs_abun  <- path_check[["abundance"]]
  rhs_rich  <- path_check[[rich_tag]]

  has_time_mean  <- "R_RegTime_s" %in% rhs_mean
  has_time_delta <- "R_RegTime_s" %in% rhs_delta
  has_time_abun  <- "R_RegTime_s" %in% rhs_abun
  has_time_rich  <- "R_RegTime_s" %in% rhs_rich
  has_mean_abun  <- mean_s   %in% rhs_abun
  has_delta_abun <- delta_s  %in% rhs_abun
  has_mean_rich  <- mean_s   %in% rhs_rich
  has_delta_rich <- delta_s  %in% rhs_rich
  has_abun_rich  <- "abundance_s" %in% rhs_rich

  ## Flag unexpected absent paths in non-og cells
  path_flags <- character(0)
  if (!is_og) {
    if (!has_time_mean)  path_flags <- c(path_flags, "MISSING:time->mean")
    if (!has_time_delta) path_flags <- c(path_flags, "MISSING:time->delta")
    if (!has_time_abun)  path_flags <- c(path_flags, "MISSING:time->abun")
    if (!has_time_rich)  path_flags <- c(path_flags, "MISSING:time->rich")
    if (!has_mean_abun)  path_flags <- c(path_flags, "MISSING:mean->abun")
    if (!has_mean_rich)  path_flags <- c(path_flags, "MISSING:mean->rich")
    if (!has_abun_rich)  path_flags <- c(path_flags, "MISSING:abun->rich")
  }
  ## delta->rich and delta->abun are optional; no flag if absent

  ## If any EXPECTED path missing in non-og, skip time decomp (flag but continue)
  skip_time_decomp <- !is_og && (
    !has_time_mean || !has_time_delta || !has_time_abun || !has_time_rich)

  ## ── Parameter mapping ────────────────────────────────────────────────────
  draws <- as_draws_df(fit)
  b_cols <- sort(grep("^b_", names(draws), value = TRUE))

  find_param <- function(pn, present_flag) {
    if (!present_flag) return("ABSENT")
    if (pn %in% names(draws)) return(pn)
    return("NOT_FOUND")   # path present in formula but param not in draws
  }

  mapping <- list(
    a_mean  = find_param(mk_b(abun_rtag,  mean_s),        has_mean_abun),
    a_delta = find_param(mk_b(abun_rtag,  delta_s),       has_delta_abun),
    t_abun  = find_param(mk_b(abun_rtag,  "R_RegTime_s"), has_time_abun),
    b_abund = find_param(mk_b(rich_rtag,  "abundance_s"), has_abun_rich),
    d_rich  = find_param(mk_b(rich_rtag,  delta_s),       has_delta_rich),
    m_rich  = find_param(mk_b(rich_rtag,  mean_s),        has_mean_rich),
    t_rich  = find_param(mk_b(rich_rtag,  "R_RegTime_s"), has_time_rich),
    t_mean  = find_param(mk_b(mean_rtag,  "R_RegTime_s"), has_time_mean),
    t_delta = find_param(mk_b(delta_rtag, "R_RegTime_s"), has_time_delta)
  )

  ## Flag NOT_FOUND (path in formula but param missing from draws — unexpected)
  not_found <- names(mapping)[unlist(mapping) == "NOT_FOUND"]
  if (length(not_found)) path_flags <- c(path_flags, paste0("NOT_FOUND:", not_found))

  ## ── Fixed-effects table ──────────────────────────────────────────────────
  fixef_rows <- lapply(b_cols, function(p) {
    x <- draws[[p]]
    data.frame(taxon = taxon, step = step, subset = subset, section = section,
               param = p,
               median      = round(median(x), 4),
               q2.5        = round(quantile(x, 0.025), 4),
               q97.5       = round(quantile(x, 0.975), 4),
               P_direction = round(p_direction(x), 4),
               stringsAsFactors = FALSE)
  })
  fixef_tbl <- do.call(rbind, fixef_rows)
  rownames(fixef_tbl) <- NULL

  ## ── Bayes R2 ─────────────────────────────────────────────────────────────
  r2_note <- "ok"
  r2_tbl  <- tryCatch({
    r2 <- bayes_R2(fit, summary = TRUE)
    r2_df <- as.data.frame(r2)
    data.frame(taxon=taxon, step=step, subset=subset, section=section,
               response = rownames(r2_df),
               R2_median = round(r2_df$Estimate, 4),
               R2_q2.5   = round(r2_df$Q2.5, 4),
               R2_q97.5  = round(r2_df$Q97.5, 4),
               stringsAsFactors = FALSE)
  }, error = function(e) {
    r2_note <<- paste0("FAILED: ", conditionMessage(e))
    data.frame(taxon=taxon, step=step, subset=subset, section=section,
               response="ALL", R2_median=NA_real_, R2_q2.5=NA_real_, R2_q97.5=NA_real_,
               stringsAsFactors = FALSE)
  })

  ## ── Decomposition ────────────────────────────────────────────────────────
  gdv <- function(nm) {
    pn <- mapping[[nm]]
    if (is.null(pn) || pn %in% c("ABSENT","NOT_FOUND")) rep(NA_real_, nrow(draws))
    else draws[[pn]]
  }

  d_a_mean  <- gdv("a_mean");  d_a_delta <- gdv("a_delta")
  d_t_abun  <- gdv("t_abun");  d_b_abund <- gdv("b_abund")
  d_d_rich  <- gdv("d_rich");  d_m_rich  <- gdv("m_rich")
  d_t_rich  <- gdv("t_rich");  d_t_mean  <- gdv("t_mean");  d_t_delta <- gdv("t_delta")

  H1                <- d_a_mean  * d_b_abund
  H2                <- d_d_rich
  H3                <- d_t_rich
  H4_mean           <- d_t_mean  * d_a_mean  * d_b_abund
  H4_delta          <- d_t_delta * d_d_rich
  mean_direct_res   <- d_t_mean  * d_m_rich
  delta_energy      <- d_a_delta * d_b_abund
  H4_delta_energy   <- d_t_delta * d_a_delta * d_b_abund
  time_abund_energy <- d_t_abun  * d_b_abund

  ## total_time: sum ONLY routes that exist in this model
  ## og has no time routes → total_time is always ABSENT for og
  tc <- list(); tl <- character(0)
  if (!is_og && !skip_time_decomp) {
    if (!is_absent_v(H3))               { tc[["H3"]]               <- H3;               tl <- c(tl,"H3") }
    if (!is_absent_v(time_abund_energy)){ tc[["time_abund_energy"]] <- time_abund_energy; tl <- c(tl,"time_abund_energy") }
    if (!is_absent_v(mean_direct_res))  { tc[["mean_direct_res"]]  <- mean_direct_res;  tl <- c(tl,"mean_direct_res") }
    if (!is_absent_v(H4_mean))          { tc[["H4_mean"]]          <- H4_mean;          tl <- c(tl,"H4_mean") }
    if (!is_absent_v(H4_delta))         { tc[["H4_delta"]]         <- H4_delta;         tl <- c(tl,"H4_delta") }
    if (!is_absent_v(H4_delta_energy))  { tc[["H4_delta_energy"]]  <- H4_delta_energy;  tl <- c(tl,"H4_delta_energy") }
  }
  tt_formula <- if (length(tl)>0) paste(tl, collapse=" + ") else "NONE (og or time paths absent)"
  total_time <- if (length(tc)>0) Reduce("+", tc) else rep(NA_real_, nrow(draws))

  quant_list <- list(
    H1                = H1,
    H2                = H2,
    H3                = H3,
    H4_mean           = H4_mean,
    H4_delta          = H4_delta,
    mean_direct_res   = mean_direct_res,
    delta_energy      = delta_energy,
    H4_delta_energy   = H4_delta_energy,
    time_abund_energy = time_abund_energy,
    total_time        = total_time
  )

  decomp_tbl <- do.call(rbind, lapply(names(quant_list), function(nm)
    summ_vec(quant_list[[nm]], nm)))
  decomp_tbl[,-1] <- lapply(decomp_tbl[,-1], function(x) round(x, 4))
  decomp_tbl <- cbind(data.frame(taxon=taxon, step=step, subset=subset, section=section,
                                  stringsAsFactors=FALSE), decomp_tbl)
  decomp_tbl$total_time_formula <- tt_formula

  ## ── Support matrix ───────────────────────────────────────────────────────
  support_tbl <- do.call(rbind, lapply(1:nrow(decomp_tbl), function(i) {
    r <- decomp_tbl[i,]
    data.frame(taxon=taxon, step=step, subset=subset, section=section,
               quantity=r$quantity,
               support=support_label(r$median, r$q2.5, r$q97.5),
               median=r$median, q2.5=r$q2.5, q97.5=r$q97.5,
               P_dir=r$P_direction,
               total_time_formula=tt_formula,
               stringsAsFactors=FALSE)
  }))

  ## ── Trimmed paths ────────────────────────────────────────────────────────
  trimmed_tbl <- transform(fixef_tbl, keep_flag = (q2.5 > 0) | (q97.5 < 0))

  ## ── summary() text ───────────────────────────────────────────────────────
  sum_path <- file.path(sum_dir, paste0("summary_", run_tag, ".txt"))
  tryCatch({
    sink(sum_path)
    cat("=== summary(fit) —", taxon, "| step", step, subset, "| section", section, "===\n")
    cat("formula:\n"); print(fit$formula)
    cat("\n"); print(summary(fit))
    sink()
  }, error = function(e) {
    if (sink.number() > 0) sink()
    msg("  summary() write failed for ", run_tag, ": ", conditionMessage(e))
  })

  ## Explicit free before return
  rm(fit, draws); gc(verbose = FALSE)

  list(status = "ok", run_tag = run_tag,
       r2_note = r2_note,
       path_flags = path_flags,
       fixef = fixef_tbl, r2 = r2_tbl,
       decomp = decomp_tbl, support = support_tbl, trimmed = trimmed_tbl)
}

## ── Main loop ───────────────────────────────────────────────────────────────
msg("========================================")
msg("Starting full loop: ", n_expected, " expected cells")
msg("========================================\n")

results    <- vector("list", n_expected)
cell_log   <- vector("list", n_expected)

for (i in seq_len(n_expected)) {
  row <- cells[i, ]
  label <- paste0(row$taxon,"|step",row$step,"|",row$subset,"|sec",row$section)

  if (!row$exists) {
    msg("[", i, "/", n_expected, "] SKIP (file missing): ", label)
    cell_log[[i]] <- data.frame(idx=i, label=label, status="missing_file",
                                 r2_note="", path_flags="", stringsAsFactors=FALSE)
    next
  }

  msg("[", i, "/", n_expected, "] Running: ", label, " | ", basename(row$rds))

  res <- tryCatch(
    run_cell(row$taxon, row$step, row$subset, row$section,
             row$model_num, row$rds),
    error = function(e) {
      msg("  CELL ERROR: ", conditionMessage(e))
      list(status = "cell_error", run_tag = label,
           r2_note = "", path_flags = conditionMessage(e),
           fixef = NULL, r2 = NULL, decomp = NULL, support = NULL, trimmed = NULL)
    }
  )
  results[[i]] <- res
  cell_log[[i]] <- data.frame(idx=i, label=label, status=res$status,
                               r2_note=res$r2_note,
                               path_flags=paste(res$path_flags, collapse="; "),
                               stringsAsFactors=FALSE)

  flag_str <- if (length(res$path_flags)>0) paste0(" [FLAGS: ",paste(res$path_flags,collapse="; "),"]") else ""
  r2_str   <- if (!is.null(res$r2_note) && res$r2_note != "ok") paste0(" [R2:", res$r2_note,"]") else ""
  msg("  -> ", res$status, flag_str, r2_str)
}

## ── Aggregate and write ──────────────────────────────────────────────────────
msg("\n========================================")
msg("Aggregating and writing outputs")
msg("========================================")

## Filter to successful cells
ok_results <- Filter(function(r) !is.null(r) && r$status == "ok", results)

## Bind tables
agg_fixef   <- do.call(rbind, lapply(ok_results, `[[`, "fixef"))
agg_r2      <- do.call(rbind, lapply(ok_results, `[[`, "r2"))
agg_decomp  <- do.call(rbind, lapply(ok_results, `[[`, "decomp"))
agg_support <- do.call(rbind, lapply(ok_results, `[[`, "support"))
agg_trimmed <- do.call(rbind, lapply(ok_results, `[[`, "trimmed"))

rownames(agg_fixef) <- rownames(agg_r2) <- rownames(agg_decomp) <-
  rownames(agg_support) <- rownames(agg_trimmed) <- NULL

## Write aggregated CSVs (full run = all taxa × steps × subsets × sections)
write.csv(agg_fixef,   file.path(out_dir, "step07_fullmodel_fixef_allcells.csv"),   row.names=FALSE)
write.csv(agg_r2,      file.path(out_dir, "step07_bayes_r2_allcells.csv"),          row.names=FALSE)
write.csv(agg_decomp,  file.path(out_dir, "step07_decomposition_allcells.csv"),     row.names=FALSE)
write.csv(agg_support, file.path(out_dir, "step07_support_matrix_allcells.csv"),    row.names=FALSE)
write.csv(agg_trimmed, file.path(out_dir, "step07_trimmed_paths_allcells.csv"),     row.names=FALSE)
msg("  Written: step07_*_allcells.csv (5 files)")

## Cell log
cell_log_df <- do.call(rbind, Filter(Negate(is.null), cell_log))
write.csv(cell_log_df, file.path(out_dir, "step07_cell_log.csv"), row.names=FALSE)

## ── Completion report ────────────────────────────────────────────────────────
msg("\n========================================")
msg("COMPLETION REPORT")
msg("========================================")

n_completed <- sum(sapply(cell_log, function(x) !is.null(x) && x$status == "ok"))
n_skipped   <- sum(sapply(cell_log, function(x) !is.null(x) && x$status == "missing_file"))
n_errors    <- sum(sapply(cell_log, function(x) !is.null(x) && x$status %in% c("load_error","cell_error")))

msg("Expected cells  : ", n_expected)
msg("Completed (ok)  : ", n_completed)
msg("Missing file    : ", n_skipped)
msg("Errors          : ", n_errors)

## (b) Cells with errors or R2 failures
r2_fails <- Filter(function(x) !is.null(x) && x$status=="ok" && x$r2_note != "ok", results)
if (length(r2_fails)>0) {
  msg("\nR2 failures (", length(r2_fails), "):")
  for (r in r2_fails) msg("  ", r$run_tag, " — ", r$r2_note)
} else {
  msg("\nR2 failures: none")
}

err_cells <- Filter(function(x) !is.null(x) && x$status %in% c("load_error","cell_error"), results)
if (length(err_cells)>0) {
  msg("\nCell errors (", length(err_cells), "):")
  for (r in err_cells) msg("  ", r$run_tag, " — ", paste(r$path_flags, collapse="; "))
} else {
  msg("\nCell errors: none")
}

## (c) Non-og cells with missing expected paths
path_flagged <- Filter(function(x) !is.null(x) && x$status=="ok" && length(x$path_flags)>0, results)
if (length(path_flagged)>0) {
  msg("\nNon-og cells with path flags (", length(path_flagged), "):")
  for (r in path_flagged) msg("  ", r$run_tag, " — ", paste(r$path_flags, collapse="; "))
} else {
  msg("\nNon-og path flags: none")
}

msg("\nLoop complete. All outputs in: ", out_dir)
close(log_con)
