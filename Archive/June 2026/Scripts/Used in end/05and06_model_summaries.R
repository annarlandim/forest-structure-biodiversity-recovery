###############################################################################
## allmodels_summaries_richnessLOO.R
##
## ALL-MODELS report for the four-model SEM selection, across datasets:
##   a   = all_data   (step 05 models;  token "a")
##   rec = rec_combined (step 06 models; token "rec")
##   og  = old_growth   (step 06 models; token "og")  -- typically M4 only
##
## For each dataset x section x taxon, for every model that exists on disk
## (M1-M4; whatever subset is present for og), it reports:
##   - summary()    of the fit
##   - bayes_R2()   of the fit (all response components; richness row is the
##                  one that matters here)
##   - a RICHNESS-ONLY loo, i.e. loo computed from the log-likelihood of the
##     richness response ALONE, not the full multivariate likelihood.
## Then a loo_compare() table across the models, on the richness response only.
##
## NB on the method (read this once):
##   M2 and M4 share the SAME richness equation (rich ~ Mean + Delta + abundance);
##   they differ only upstream (Mean ~ RegTime vs Mean ~ 1). A richness-only loo
##   therefore CANNOT separate M2 from M4 -- their elpd will match up to MCMC
##   noise. That difference is the H4 / time->structure question, which lives
##   upstream and must be read from the coefficient, not from this comparison.
##
## Models 2_5 / 2_6 (step 05 only) are intentionally NOT loaded: filenames are
## constructed explicitly for m in 1:4, so those files are never touched.
##
## Memory-safe: one fit in memory at a time -> summary + R2 + richness-loo,
## then rm(fit) + gc(). The loo objects kept for comparison are tiny.
##
## Nothing is refit.
###############################################################################

library(brms)
library(loo)
library(here)

## ---------------------------------------------------------------------------
## CONFIG  -- EDIT these paths to match where each step's models actually live.
## If all .rds files sit in one folder, point all three at the same dir.
## ---------------------------------------------------------------------------
model_dir <- list(
  a   = here("Output", "Models"),   # step 05 all_data models  
  rec = here("Output", "Models_06"),   # step 06 rec_combined       
  og  = here("Output", "Models_06")    # step 06 old_growth         
)

out_dir <- here("Output", "model_selection_06")   # where to write the report  
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## Which datasets to run this time. (rec already done, but harmless to redo.)
datasets <- c("a", "rec", "og")

## Pretty labels for the report headers
dataset_label <- c(a = "all_data (step 05)",
                   rec = "rec_combined (step 06)",
                   og  = "old_growth (step 06)")

taxa <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "ll_art", "moths",
          "bact", "f_birds", "g_birds", "g_mmls", "sdlngs", "noc_insc")

## Two richness sections.
##  A: rarefied, response rr_rich_mn -> internal "rrrichmn", filename has NO rr infix
##  B: raw,      response raw_rich   -> internal "rawrich",  filename HAS   rr infix
sections <- list(
  A = list(label = "rr_rich_mn (rarefied)", infix = "",   resp = "rrrichmn"),
  B = list(label = "raw_rich (raw)",        infix = "rr", resp = "rawrich")
)

models <- 1:4   # M2_5 / M2_6 excluded by construction

## ---------------------------------------------------------------------------
## helpers
## ---------------------------------------------------------------------------

## Build an .rds path from the pieces.
##  A:  taxon_token_m.rds          (e.g. ants_a_1.rds,  ants_rec_1.rds,  ants_og_1.rds)
##  B:  taxon_token_rr_m.rds       (e.g. ants_a_rr_1.rds, ants_og_rr_4.rds)
build_path <- function(dir, taxon, token, infix, m) {
  parts <- c(taxon, token)
  if (nzchar(infix)) parts <- c(parts, infix)
  parts <- c(parts, m)
  file.path(dir, paste0(paste(parts, collapse = "_"), ".rds"))
}

## Richness-ONLY loo: log-lik of the richness response alone, fed to loo().
## r_eff uses chain-major ordering (brms default). r_eff affects only the PSIS
## diagnostics/SE slightly; elpd and se_diff for the comparison are unaffected.
richness_loo <- function(fit, resp_internal) {
  ll <- log_lik(fit, resp = resp_internal)        # draws x observations
  n_chains <- brms::nchains(fit)
  n_draws  <- nrow(ll)
  r_eff <- loo::relative_eff(
    exp(ll),
    chain_id = rep(seq_len(n_chains), each = n_draws / n_chains)
  )
  loo::loo(ll, r_eff = r_eff)
}

## ---------------------------------------------------------------------------
## tidy collectors (written to CSV at the end)
## ---------------------------------------------------------------------------
r2_rows   <- list()   # bayes_R2, long
loo_rows  <- list()   # per-model richness elpd, long
comp_rows <- list()   # loo_compare tables, long

## ===========================================================================
## main loop
## ===========================================================================
for (token in datasets) {
  
  mdir <- model_dir[[token]]
  
  report_file <- file.path(out_dir,
                           paste0("allmodels_report_", token, "_richnessLOO.txt"))
  con <- file(report_file, open = "wt")
  sink(con, split = TRUE)   # split = TRUE also echoes to console; set FALSE to silence
  
  cat("\n\n")
  cat("##############################################################\n")
  cat("##  ALL-MODELS REPORT (richness-only LOO) --", dataset_label[[token]], "\n")
  cat("##############################################################\n")
  
  for (sec_name in names(sections)) {
    sec   <- sections[[sec_name]]
    infix <- sec$infix
    resp  <- sec$resp
    
    cat("\n\n==============================================================\n")
    cat("  SECTION", sec_name, "--", sec$label, "--", dataset_label[[token]], "\n")
    cat("==============================================================\n")
    
    for (taxon in taxa) {
      
      ## ---- load whichever of M1..M4 exist, gather summary + R2 + richness-loo
      loo_list <- list()   # name -> loo object (richness-only)
      
      for (m in models) {
        path <- build_path(mdir, taxon, token, infix, m)
        if (!file.exists(path)) next
        
        tag <- paste0(taxon, "_", token, if (nzchar(infix)) paste0("_", infix) else "", "_", m)
        
        cat("\n----- ", taxon, " | ", token, " | section ", sec_name,
            " | Model M", m, " -----\n", sep = "")
        
        fit <- readRDS(path)
        
        ## (1) summary
        print(summary(fit))
        
        ## (2) bayes_R2 (all components)
        r2 <- tryCatch(bayes_R2(fit), error = function(e) NULL)
        if (!is.null(r2)) {
          cat("\n  bayes_R2 (M", m, "):\n", sep = "")
          print(round(as.data.frame(r2), 4))
          r2df <- as.data.frame(r2)
          r2df$component <- rownames(r2df)
          r2df$model     <- paste0("M", m)
          r2df$taxon     <- taxon
          r2df$dataset   <- token
          r2df$section   <- sec_name
          r2_rows[[length(r2_rows) + 1]] <- r2df
        } else {
          cat("\n  bayes_R2 (M", m, "): FAILED\n", sep = "")
        }
        
        ## (3) richness-only loo
        rl <- tryCatch(richness_loo(fit, resp), error = function(e) {
          cat("\n  richness loo (M", m, "): FAILED -- ", conditionMessage(e), "\n", sep = "")
          NULL
        })
        if (!is.null(rl)) {
          loo_list[[paste0("M", m)]] <- rl
          est <- rl$estimates
          loo_rows[[length(loo_rows) + 1]] <- data.frame(
            dataset = token, section = sec_name, taxon = taxon, model = paste0("M", m),
            elpd_loo = est["elpd_loo", "Estimate"],
            se_elpd  = est["elpd_loo", "SE"],
            p_loo    = est["p_loo",   "Estimate"],
            looic    = est["looic",   "Estimate"],
            max_pareto_k = max(rl$diagnostics$pareto_k),
            stringsAsFactors = FALSE
          )
        }
        
        rm(fit); gc()
      }
      
      ## ---- richness-only loo_compare across the models that loaded
      if (length(loo_list) >= 2) {
        cat("\n-- richness-only loo_compare:", taxon, "|", token, "| section", sec_name, "--\n")
        comp <- loo_compare(loo_list)
        print(comp)
        
        compdf <- as.data.frame(comp)
        compdf$model   <- rownames(compdf)
        compdf$taxon   <- taxon
        compdf$dataset <- token
        compdf$section <- sec_name
        comp_rows[[length(comp_rows) + 1]] <- compdf
        
      } else if (length(loo_list) == 1) {
        cat("\n-- only one model present (", names(loo_list),
            ") for ", taxon, " | ", token, " | section ", sec_name,
            "; no comparison. --\n", sep = "")
      } else {
        cat("\n-- no models found for ", taxon, " | ", token,
            " | section ", sec_name, " --\n", sep = "")
      }
    }
  }
  
  sink()
  close(con)
  cat("Wrote report:", report_file, "\n")
}

## ===========================================================================
## tidy CSV outputs (combined across datasets run this session)
## ===========================================================================
if (length(r2_rows) > 0) {
  r2_all <- do.call(rbind, r2_rows)
  write.csv(r2_all, file.path(out_dir, "allmodels_bayesR2_long.csv"), row.names = FALSE)
  cat("Wrote:", file.path(out_dir, "allmodels_bayesR2_long.csv"), "\n")
}
if (length(loo_rows) > 0) {
  loo_all <- do.call(rbind, loo_rows)
  write.csv(loo_all, file.path(out_dir, "allmodels_richnessLOO_long.csv"), row.names = FALSE)
  cat("Wrote:", file.path(out_dir, "allmodels_richnessLOO_long.csv"), "\n")
}
if (length(comp_rows) > 0) {
  comp_all <- do.call(rbind, comp_rows)
  write.csv(comp_all, file.path(out_dir, "allmodels_richnessLOO_compare_long.csv"), row.names = FALSE)
  cat("Wrote:", file.path(out_dir, "allmodels_richnessLOO_compare_long.csv"), "\n")
}

cat("\nDone.\n")
