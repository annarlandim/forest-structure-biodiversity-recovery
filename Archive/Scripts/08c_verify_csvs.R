suppressPackageStartupMessages(library(here))
sel_dir <- here("Output/model_selection")
taxa <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
          "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")
expected_cols <- list(
  stage1_loo    = c("model","elpd_diff","se_diff","elpd_loo","se_elpd_loo",
                    "p_loo","se_p_loo","looic","se_looic"),
  stage1_winner = c("winner","winner_number","reason","top_elpd_model",
                    "top_elpd_has_both_pathways","stage2_base_differs_from_top",
                    "elpd_diff_vs_next","se_diff_vs_next"),
  stage2_loo    = c("model","elpd_diff","se_diff","elpd_loo","se_elpd_loo",
                    "p_loo","se_p_loo","looic","se_looic"),
  bayes_r2      = c("response","Estimate","Est.Error","Q2.5","Q97.5")
)
all_ok <- TRUE; n_ok <- 0L
for (tx in taxa) {
  pfx <- paste0(tx, "_a")
  for (sfx in c("stage1_loo","stage1_winner","stage2_loo","bayes_r2")) {
    f  <- file.path(sel_dir, paste0(pfx, "_", sfx, ".csv"))
    if (!file.exists(f)) {
      cat("MISSING:", basename(f), "\n"); all_ok <- FALSE; next
    }
    df <- tryCatch(read.csv(f, stringsAsFactors = FALSE),
                   error = function(e) {
                     cat("READ_ERR:", basename(f), "-", conditionMessage(e), "\n")
                     NULL
                   })
    if (is.null(df)) { all_ok <- FALSE; next }
    exp      <- expected_cols[[sfx]]
    miss     <- setdiff(exp, names(df))
    semi_val <- any(sapply(df, function(col)
                      any(grepl(";", as.character(col), fixed = TRUE))))
    extra_x  <- any(grepl("^X\\.?[0-9]*$",
                           setdiff(names(df), exp)))
    if (length(miss) > 0 || semi_val || extra_x) {
      cat(sprintf("PROBLEM %s: missing=[%s]  semi_in_values=%s  X_cols=%s\n",
                  basename(f), paste(miss, collapse = ","), semi_val, extra_x))
      all_ok <- FALSE
    } else {
      n_ok <- n_ok + 1L
    }
  }
}
cat(sprintf("\n%d / %d CSVs: %s\n", n_ok, 4L * length(taxa),
            if (all_ok) "ALL OK" else "SOME ISSUES - see above"))
