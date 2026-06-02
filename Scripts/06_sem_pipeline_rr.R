###############################################################
## 06_sem_pipeline_rr.R                                      ##
## Stage-1-only LOO SEM selection — raw_rich (count family) ##
##                                                           ##
## Differences from 05_sem_pipeline_rr.R:                   ##
##   • Stage 2 REMOVED                                       ##
##   • Output directories: Output/Models_06/                 ##
##                         Output/model_selection_06/        ##
##   • dataset_code expanded (same as 06_sem_pipeline.R)     ##
##   • _rr suffix in pfx and all output filenames            ##
##                                                           ##
## Arguments                                                 ##
##   taxon_name       character  e.g. "bats"                 ##
##   dat              data frame (already scaled)            ##
##   dataset_code     "all"|"past"|"cac"|"rec"|"recP"|"recC"|"og"
##   abun_family      brms family — abundance (frozen)       ##
##   rich_family      brms family — richness (frozen)        ##
##   abun_shape_prior prior string for NB/ZINB abundance     ##
##   rich_shape_prior prior string for NB/ZINB richness      ##
##                    NULL for Poisson / ZIP / lognormal     ##
##   cores/chains/iter passed to brm()                       ##
##                                                           ##
## Output (all _rr-suffixed)                                 ##
##   Output/Models_06/<taxon>_<code>_rr_<model>.rds (4 files)##
##   Output/model_selection_06/<taxon>_<code>_rr_stage1_loo.csv
##   Output/model_selection_06/<taxon>_<code>_rr_stage1_winner.csv
##   Output/model_selection_06/<taxon>_<code>_rr_bayes_r2.csv##
###############################################################

run_sem_pipeline_rr_06 <- function(
    taxon_name,
    dat,
    dataset_code,
    abun_family,
    rich_family,
    abun_shape_prior = "gamma(1, 1)",
    rich_shape_prior = NULL,
    cores  = 2L,
    chains = 4L,
    iter   = 2000L
) {
  stopifnot(is.character(taxon_name), length(taxon_name) == 1L)
  valid_codes <- c("all","past","cac","rec","recP","recC","og")
  stopifnot(dataset_code %in% valid_codes)

  # ------------------------------------------------------------------ #
  # 1. Variable names                                                    #
  # ------------------------------------------------------------------ #
  vars <- switch(dataset_code,
    "all"  = list(mean_var = "MeanIndex1",      delta_var = "DeltaIndex1",
                  mean_s   = "MeanIndex1_s",    delta_s   = "DeltaIndex1_s"),
    "past" = list(mean_var = "PMeanIndex1",     delta_var = "PDeltaIndex1",
                  mean_s   = "PMeanIndex1_s",   delta_s   = "PDeltaIndex1_s"),
    "cac"  = list(mean_var = "CMeanIndex1",     delta_var = "CDeltaIndex1",
                  mean_s   = "CMeanIndex1_s",   delta_s   = "CDeltaIndex1_s"),
    "rec"  = list(mean_var = "Rec_MeanIndex1",  delta_var = "Rec_DeltaIndex1",
                  mean_s   = "Rec_MeanIndex1_s",delta_s   = "Rec_DeltaIndex1_s"),
    "recP" = list(mean_var = "Rec_PMeanIndex1", delta_var = "Rec_PDeltaIndex1",
                  mean_s   = "Rec_PMeanIndex1_s",delta_s  = "Rec_PDeltaIndex1_s"),
    "recC" = list(mean_var = "Rec_CMeanIndex1", delta_var = "Rec_CDeltaIndex1",
                  mean_s   = "Rec_CMeanIndex1_s",delta_s  = "Rec_CDeltaIndex1_s"),
    "og"   = list(mean_var = "OG_MeanIndex1",   delta_var = "OG_DeltaIndex1",
                  mean_s   = "OG_MeanIndex1_s", delta_s   = "OG_DeltaIndex1_s")
  )
  mean_var  <- vars$mean_var;  delta_var <- vars$delta_var
  mean_s    <- vars$mean_s;    delta_s   <- vars$delta_s

  mean_resp  <- gsub("[^[:alnum:]]", "", mean_var)
  delta_resp <- gsub("[^[:alnum:]]", "", delta_var)
  abun_resp  <- "abundance"
  rich_resp  <- "rawrich"    # brms tag for raw_rich

  abun_fam_name <- abun_family$family
  rich_fam_name <- rich_family$family

  pfx <- paste0(taxon_name, "_", dataset_code, "_rr")  # e.g. "ants_rec_rr"

  # ------------------------------------------------------------------ #
  # 2. Output directories                                                #
  # ------------------------------------------------------------------ #
  dir.create(here::here("Output/Models_06"),          showWarnings = FALSE, recursive = TRUE)
  dir.create(here::here("Output/model_selection_06"), showWarnings = FALSE, recursive = TRUE)

  rds_path <- function(suffix)
    here::here(paste0("Output/Models_06/",          pfx, "_", suffix, ".rds"))
  csv_path <- function(suffix)
    here::here(paste0("Output/model_selection_06/", pfx, "_", suffix, ".csv"))

  # ------------------------------------------------------------------ #
  # 3. Helpers                                                           #
  # ------------------------------------------------------------------ #
  bff <- function(resp, rhs, fam)
    brms::bf(as.formula(paste(resp, "~", rhs)), family = fam)

  ps <- function(dist, cls, resp = NULL) {
    args <- list(prior = dist, class = cls)
    if (!is.null(resp)) args[["resp"]] <- resp
    do.call(brms::prior_string, args)
  }

  struct_priors <- function(intercept_only = FALSE) {
    cls <- if (intercept_only) "Intercept" else "b"
    c(ps("normal(0, 1)",   cls,     mean_resp),
      ps("exponential(1)", "sigma", mean_resp),
      ps("normal(0, 1)",   cls,     delta_resp),
      ps("exponential(1)", "sigma", delta_resp))
  }

  abun_priors <- function(intercept_only = FALSE) {
    cls <- if (intercept_only) "Intercept" else "b"
    p   <- ps("normal(0, 1)", cls, abun_resp)
    if (abun_fam_name %in% c("negbinomial", "zero_inflated_negbinomial"))
      p <- c(p, ps(abun_shape_prior,  "shape", abun_resp))
    if (abun_fam_name == "zero_inflated_negbinomial")
      p <- c(p, ps("beta(1, 1)",      "zi",    abun_resp))
    if (abun_fam_name %in% c("lognormal", "hurdle_lognormal"))
      p <- c(p, ps("exponential(1)", "sigma",  abun_resp))
    if (abun_fam_name == "hurdle_lognormal")
      p <- c(p, ps("beta(1, 1)",      "hu",    abun_resp))
    p
  }

  rich_priors <- function(intercept_only = FALSE) {
    cls <- if (intercept_only) "Intercept" else "b"
    p   <- ps("normal(0, 1)", cls, rich_resp)
    if (rich_fam_name %in% c("negbinomial", "zero_inflated_negbinomial")) {
      if (is.null(rich_shape_prior))
        stop(pfx, ": rich_shape_prior is NULL but rich_family is ", rich_fam_name)
      p <- c(p, ps(rich_shape_prior, "shape", rich_resp))
    }
    if (rich_fam_name == "zero_inflated_poisson")
      p <- c(p, ps("beta(1, 1)", "zi", rich_resp))
    if (rich_fam_name == "zero_inflated_negbinomial")
      p <- c(p, ps("beta(1, 1)", "zi", rich_resp))
    if (rich_fam_name %in% c("lognormal", "hurdle_lognormal"))
      p <- c(p, ps("exponential(1)", "sigma", rich_resp))
    if (rich_fam_name == "hurdle_lognormal")
      p <- c(p, ps("beta(1, 1)", "hu", rich_resp))
    p
  }

  cat(sprintf("%s | abundance: %s  |  richness: %s\n",
              pfx, abun_fam_name, rich_fam_name))

  # ------------------------------------------------------------------ #
  # 4. Shared structure submodels                                        #
  # ------------------------------------------------------------------ #
  bf_mean      <- bff(mean_var,  "R_RegTime_s", gaussian())
  bf_delta     <- bff(delta_var, "R_RegTime_s", gaussian())
  bf_mean_int  <- bff(mean_var,  "1",           gaussian())
  bf_delta_int <- bff(delta_var, "1",           gaussian())

  fit_one <- function(label, bf_str_m, bf_str_d, bf_abun, bf_rich, s_priors) {
    path <- rds_path(label)
    if (file.exists(path)) {
      cat(pfx, "| Model", label, "already on disk — loading.\n")
      return(readRDS(path))
    }
    cat(pfx, "| Fitting Model", label, "...\n")
    fit <- brm(
      bf_str_m + bf_str_d + bf_abun + bf_rich + set_rescor(FALSE),
      data   = dat,
      prior  = c(s_priors, abun_priors(), rich_priors()),
      cores  = cores, chains = chains, iter = iter
    )
    saveRDS(fit, path)
    cat("  -> saved", basename(path), "\n")
    fit
  }

  # ================================================================== #
  # STAGE 1 — four models                                                #
  # ================================================================== #

  # M1: partial
  bf_a1 <- bff("abundance", paste("R_RegTime_s +", mean_s, "+", delta_s), abun_family)
  bf_r1 <- bff("raw_rich",  paste("R_RegTime_s +", mean_s, "+", delta_s, "+ abundance_s"),
               rich_family)
  fit1 <- fit_one("1", bf_mean, bf_delta, bf_a1, bf_r1, struct_priors())

  # M2: full_mediation
  bf_a2 <- bff("abundance", paste(mean_s, "+", delta_s), abun_family)
  bf_r2 <- bff("raw_rich",  paste(mean_s, "+", delta_s, "+ abundance_s"), rich_family)
  fit2 <- fit_one("2", bf_mean, bf_delta, bf_a2, bf_r2, struct_priors())

  # M3: direct
  bf_a3 <- bff("abundance", "R_RegTime_s",               abun_family)
  bf_r3 <- bff("raw_rich",  "R_RegTime_s + abundance_s", rich_family)
  fit3 <- fit_one("3", bf_mean, bf_delta, bf_a3, bf_r3, struct_priors())

  # M4: structure_only
  bf_a4 <- bff("abundance", paste(mean_s, "+", delta_s), abun_family)
  bf_r4 <- bff("raw_rich",  paste(mean_s, "+", delta_s, "+ abundance_s"), rich_family)
  fit4 <- fit_one("4", bf_mean_int, bf_delta_int, bf_a4, bf_r4,
                   struct_priors(intercept_only = TRUE))

  # ---- LOO ----------------------------------------------------------
  cat(pfx, "| Computing Stage 1 LOO...\n")
  fit1 <- add_criterion(fit1, "loo", moment_match = TRUE)
  fit2 <- add_criterion(fit2, "loo", moment_match = TRUE)
  fit3 <- add_criterion(fit3, "loo", moment_match = TRUE)
  fit4 <- add_criterion(fit4, "loo", moment_match = TRUE)

  nobs_s1 <- sapply(list(fit1, fit2, fit3, fit4), nobs)
  cat("  nobs check:", paste(nobs_s1, collapse = " "), "\n")
  stopifnot("nobs mismatch" = length(unique(nobs_s1)) == 1L)

  s1_comp <- loo_compare(fit1, fit2, fit3, fit4,
                         model_names = paste0(pfx, "_", 1:4))
  cat(pfx, "| === Stage 1 loo_compare ===\n"); print(s1_comp)

  s1_df <- as.data.frame(s1_comp)
  write.csv(cbind(model = rownames(s1_df), s1_df), csv_path("stage1_loo"),
            row.names = FALSE)

  # ---- Winner selection -------------------------------------------
  ordered_rn   <- rownames(s1_df)
  ordered_nums <- sub(paste0(pfx, "_"), "", ordered_rn, fixed = TRUE)
  best_num     <- ordered_nums[1L]
  others_df    <- s1_df[-1L, , drop = FALSE]
  decisive     <- all(-others_df$elpd_diff > 2 * others_df$se_diff)

  both_paths <- c("4", "2", "1")

  if (decisive) {
    winner_num    <- best_num
    winner_reason <- "decisively best"
    if (!winner_num %in% both_paths)
      warning(pfx, ": decisive winner M", winner_num,
              " lacks both structural pathways.")
  } else {
    tied_nums  <- c(best_num,
                    ordered_nums[-1L][!(-others_df$elpd_diff > 2 * others_df$se_diff)])
    winner_num <- NA_character_
    for (m in both_paths) {
      if (m %in% tied_nums) { winner_num <- m; break }
    }
    if (is.na(winner_num))
      stop(pfx, ": no tied model retains both structural pathways.")
    winner_reason <-
      "tie (not all elpd_diff > 2*se_diff) -> simplest model with both structural pathways"
  }

  cat(pfx, "| Stage 1 winner: Model", winner_num, "(", winner_reason, ")\n")

  winner_row_name <- paste0(pfx, "_", winner_num)
  if (winner_row_name == ordered_rn[1L]) {
    next_diff <- s1_df[ordered_rn[2L], "elpd_diff"]
    next_se   <- s1_df[ordered_rn[2L], "se_diff"]
  } else {
    next_diff <- s1_df[winner_row_name, "elpd_diff"]
    next_se   <- s1_df[winner_row_name, "se_diff"]
  }

  top_elpd_num  <- ordered_nums[1L]
  top_has_paths <- top_elpd_num %in% both_paths

  winner_info <- data.frame(
    winner                         = paste0(pfx, "_", winner_num),
    winner_number                  = winner_num,
    reason                         = winner_reason,
    top_elpd_model                 = top_elpd_num,
    top_elpd_has_both_pathways     = top_has_paths,
    stage1_winner_differs_from_top = (winner_num != top_elpd_num),
    elpd_diff_vs_next              = round(next_diff, 2L),
    se_diff_vs_next                = round(next_se,   2L)
  )
  write.csv(winner_info, csv_path("stage1_winner"), row.names = FALSE)
  cat("  -> saved stage1 selection tables\n")

  # ---- Bayes R2 for winner -----------------------------------------
  winner_fit <- switch(winner_num,
    "1" = fit1, "2" = fit2, "3" = fit3, "4" = fit4)
  r2 <- tryCatch(
    brms::bayes_R2(winner_fit, summary = TRUE),
    error = function(e) { cat("  Bayes R2 failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(r2)) {
    write.csv(cbind(response = rownames(as.data.frame(r2)), as.data.frame(r2)),
              csv_path("bayes_r2"), row.names = FALSE)
    cat("  -> saved bayes_r2\n")
  }

  # ---- Family consistency check ------------------------------------
  all_fits  <- list(fit1, fit2, fit3, fit4)
  fam_check <- vapply(all_fits,
                      function(f) f$family[[abun_resp]]$family,
                      character(1L))
  stopifnot("FAMILY INCONSISTENCY" = length(unique(fam_check)) == 1L)
  cat(pfx, "| Family consistency PASSED (abun):", unique(fam_check), "\n")

  rich_fam_check <- vapply(all_fits,
                           function(f) f$family[[rich_resp]]$family,
                           character(1L))
  stopifnot("RICH FAMILY INCONSISTENCY" = length(unique(rich_fam_check)) == 1L)
  cat(pfx, "| Family consistency PASSED (rich):", unique(rich_fam_check), "\n")

  cat("\n===", pfx, "DONE — winner M", winner_num, "===\n\n")

  invisible(list(
    winner  = winner_num,
    s1_comp = s1_comp,
    fits    = list(fit_1 = fit1, fit_2 = fit2, fit_3 = fit3, fit_4 = fit4)
  ))
}
