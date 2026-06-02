###############################################################
## run_sem_pipeline_rr()                                     ##
## Two-stage LOO SEM selection — raw_rich as richness        ##
## response variable, with per-taxon richness family.        ##
##                                                            ##
## Differences from sem_pipeline.R:                          ##
##   • richness response: raw_rich (integer count)           ##
##   • richness family:   per-taxon parameter (not gaussian) ##
##   • richness priors:   family-aware (NB shape, ZIP zi)    ##
##   • file suffix:       _rr on all .rds and .csv outputs   ##
##   • pfx:               taxon_dataset_rr (e.g. ants_a_rr)  ##
##                                                            ##
## Arguments                                                  ##
##   taxon_name      character  e.g. "bats"                   ##
##   dat             data frame (already scaled)              ##
##   dataset_code    "a" | "c" | "p"                          ##
##   abun_family     brms family — abundance (frozen)         ##
##   rich_family     brms family — richness (frozen)          ##
##   abun_shape_prior  prior string for NB/ZINB abundance     ##
##   rich_shape_prior  prior string for NB richness           ##
##                   NULL for poisson / ZIP / lognormal       ##
##   cores/chains/iter passed to brm()                        ##
##                                                            ##
## Output (all _rr-suffixed)                                  ##
##   Output/Models/<taxon>_<code>_rr_<model>.rds  (6 files)  ##
##   Output/model_selection/<taxon>_<code>_rr_stage1_loo.csv ##
##   Output/model_selection/<taxon>_<code>_rr_stage1_winner.csv
##   Output/model_selection/<taxon>_<code>_rr_stage2_loo.csv ##
##   Output/model_selection/<taxon>_<code>_rr_bayes_r2.csv   ##
###############################################################

run_sem_pipeline_rr <- function(
    taxon_name,
    dat,
    dataset_code,
    abun_family,
    rich_family,
    abun_shape_prior = "gamma(1, 1)",
    rich_shape_prior = NULL,
    cores  = 4L,
    chains = 4L,
    iter   = 2000L
) {
  stopifnot(is.character(taxon_name), length(taxon_name) == 1L)
  stopifnot(dataset_code %in% c("a", "c", "p"))

  # ------------------------------------------------------------------ #
  # 1. Variable names                                                    #
  # ------------------------------------------------------------------ #
  vars <- switch(dataset_code,
    "a" = list(mean_var = "MeanIndex1",    delta_var = "DeltaIndex1",
               mean_s   = "MeanIndex1_s",  delta_s   = "DeltaIndex1_s"),
    "c" = list(mean_var = "CMeanIndex1",   delta_var = "CDeltaIndex1",
               mean_s   = "CMeanIndex1_s", delta_s   = "CDeltaIndex1_s"),
    "p" = list(mean_var = "PMeanIndex1",   delta_var = "PDeltaIndex1",
               mean_s   = "PMeanIndex1_s", delta_s   = "PDeltaIndex1_s")
  )
  mean_var  <- vars$mean_var;  delta_var <- vars$delta_var
  mean_s    <- vars$mean_s;    delta_s   <- vars$delta_s

  mean_resp  <- gsub("[^[:alnum:]]", "", mean_var)   # e.g. "MeanIndex1"
  delta_resp <- gsub("[^[:alnum:]]", "", delta_var)
  abun_resp  <- "abundance"
  rich_resp  <- "rawrich"   # from raw_rich

  abun_fam_name <- abun_family$family
  rich_fam_name <- rich_family$family

  # _rr suffix in prefix so all files are named taxon_code_rr_*
  pfx <- paste0(taxon_name, "_", dataset_code, "_rr")  # e.g. "bats_a_rr"

  # ------------------------------------------------------------------ #
  # 2. Output directories                                                #
  # ------------------------------------------------------------------ #
  dir.create(here::here("Output/Models"),          showWarnings = FALSE, recursive = TRUE)
  dir.create(here::here("Output/model_selection"), showWarnings = FALSE, recursive = TRUE)

  # ------------------------------------------------------------------ #
  # 3. Helpers                                                           #
  # ------------------------------------------------------------------ #
  bff <- function(resp, rhs, fam) {
    brms::bf(as.formula(paste(resp, "~", rhs)), family = fam)
  }

  ps <- function(dist, cls, resp = NULL) {
    args <- list(prior = dist, class = cls)
    if (!is.null(resp)) args[["resp"]] <- resp
    do.call(brms::prior_string, args)
  }

  # Structure submodel priors (Intercept vs b)
  struct_priors <- function(intercept_only = FALSE) {
    cls <- if (intercept_only) "Intercept" else "b"
    c(ps("normal(0, 1)",   cls,     mean_resp),
      ps("exponential(1)", "sigma", mean_resp),
      ps("normal(0, 1)",   cls,     delta_resp),
      ps("exponential(1)", "sigma", delta_resp))
  }

  # Abundance priors — family-aware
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

  # Richness priors — family-aware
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

  # Family-consistency check: all 6 models must use same rich_family
  # (enforced structurally — rich_family is a single argument, used throughout)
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
    cat(pfx, "| Fitting Model", label, "...\n")
    fit <- brm(
      bf_str_m + bf_str_d + bf_abun + bf_rich + set_rescor(FALSE),
      data   = dat,
      prior  = c(s_priors, abun_priors(), rich_priors()),
      cores  = cores, chains = chains, iter = iter
    )
    path <- here::here(paste0("Output/Models/", pfx, "_", label, ".rds"))
    saveRDS(fit, path)
    cat("  -> saved", basename(path), "\n")
    fit
  }

  # ================================================================== #
  # STAGE 1                                                              #
  # ================================================================== #

  # Model 1: partial — RegTime everywhere
  bf_a1 <- bff("abundance", paste("R_RegTime_s +", mean_s, "+", delta_s), abun_family)
  bf_r1 <- bff("raw_rich",  paste("R_RegTime_s +", mean_s, "+", delta_s, "+ abundance_s"),
               rich_family)
  fit1 <- fit_one("1", bf_mean, bf_delta, bf_a1, bf_r1, struct_priors())

  # Model 2: full_mediation — RegTime only upstream
  bf_a2 <- bff("abundance", paste(mean_s, "+", delta_s), abun_family)
  bf_r2 <- bff("raw_rich",  paste(mean_s, "+", delta_s, "+ abundance_s"), rich_family)
  fit2 <- fit_one("2", bf_mean, bf_delta, bf_a2, bf_r2, struct_priors())

  # Model 3: direct — structure removed from response submodels
  bf_a3 <- bff("abundance", "R_RegTime_s",              abun_family)
  bf_r3 <- bff("raw_rich",  "R_RegTime_s + abundance_s", rich_family)
  fit3 <- fit_one("3", bf_mean, bf_delta, bf_a3, bf_r3, struct_priors())

  # Model 4: structure_only — RegTime absent; structure subs are ~1
  bf_a4 <- bff("abundance", paste(mean_s, "+", delta_s), abun_family)
  bf_r4 <- bff("raw_rich",  paste(mean_s, "+", delta_s, "+ abundance_s"), rich_family)
  fit4 <- fit_one("4", bf_mean_int, bf_delta_int, bf_a4, bf_r4,
                   struct_priors(intercept_only = TRUE))

  # ---- Stage 1 LOO --------------------------------------------------
  cat(pfx, "| Computing Stage 1 LOO...\n")
  fit1 <- add_criterion(fit1, "loo", moment_match = TRUE)
  fit2 <- add_criterion(fit2, "loo", moment_match = TRUE)
  fit3 <- add_criterion(fit3, "loo", moment_match = TRUE)
  fit4 <- add_criterion(fit4, "loo", moment_match = TRUE)

  nobs_s1 <- sapply(list(fit1, fit2, fit3, fit4), nobs)
  cat("  nobs check:", paste(nobs_s1, collapse = " "), "\n")
  stopifnot("nobs mismatch in Stage 1" = length(unique(nobs_s1)) == 1L)

  s1_comp <- loo_compare(fit1, fit2, fit3, fit4,
                         model_names = c(paste0(pfx, "_1"), paste0(pfx, "_2"),
                                         paste0(pfx, "_3"), paste0(pfx, "_4")))
  cat(pfx, "| === Stage 1 loo_compare ===\n"); print(s1_comp)

  s1_df <- as.data.frame(s1_comp)
  write.csv(cbind(model = rownames(s1_df), s1_df),
            here::here(paste0("Output/model_selection/", pfx, "_stage1_loo.csv")),
            row.names = FALSE)

  # ---- Winner selection ---------------------------------------------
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
      warning(pfx, ": decisive winner (Model ", winner_num,
              ") lacks both structural pathways; Stage 2 decomposition may be uninformative.")
  } else {
    tied_nums  <- c(best_num,
                    ordered_nums[-1L][!(-others_df$elpd_diff > 2 * others_df$se_diff)])
    winner_num <- NA_character_
    for (m in both_paths) {
      if (m %in% tied_nums) { winner_num <- m; break }
    }
    if (is.na(winner_num))
      stop(pfx, ": no tied model retains both structural pathways — inspect Stage 1.")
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
    winner        = paste0(pfx, "_", winner_num),
    winner_number = winner_num,
    reason        = winner_reason,
    top_elpd_model              = top_elpd_num,
    top_elpd_has_both_pathways  = top_has_paths,
    stage2_base_differs_from_top = (winner_num != top_elpd_num),
    elpd_diff_vs_next = round(next_diff, 2L),
    se_diff_vs_next   = round(next_se,   2L)
  )
  write.csv(winner_info,
            here::here(paste0("Output/model_selection/", pfx, "_stage1_winner.csv")),
            row.names = FALSE)
  cat("  -> saved stage1 selection tables\n")

  # ================================================================== #
  # STAGE 2 — pathway decomposition from winner                         #
  # ================================================================== #
  winner_int  <- winner_num == "4"
  bf_s2_mean  <- if (winner_int) bf_mean_int  else bf_mean
  bf_s2_delta <- if (winner_int) bf_delta_int else bf_delta
  sp_s2       <- struct_priors(intercept_only = winner_int)
  winner_fit  <- switch(winner_num, "1" = fit1, "2" = fit2, "3" = fit3, "4" = fit4)

  sfx5 <- paste0(winner_num, "_5")
  sfx6 <- paste0(winner_num, "_6")

  # H1_only: mean -> abundance -> richness (mediated)
  cat(pfx, "| Fitting Model", sfx5, "(H1_only)...\n")
  bf_a5 <- bff("abundance", mean_s,       abun_family)
  bf_r5 <- bff("raw_rich",  "abundance_s", rich_family)
  fit5 <- brm(
    bf_s2_mean + bf_s2_delta + bf_a5 + bf_r5 + set_rescor(FALSE),
    data  = dat,
    prior = c(sp_s2, abun_priors(), rich_priors()),
    cores = cores, chains = chains, iter = iter
  )
  saveRDS(fit5, here::here(paste0("Output/Models/", pfx, "_", sfx5, ".rds")))
  cat("  -> saved", paste0(pfx, "_", sfx5, ".rds"), "\n")

  # H2_only: delta -> richness direct; abundance intercept-only
  cat(pfx, "| Fitting Model", sfx6, "(H2_only)...\n")
  bf_a6 <- bff("abundance", "1",                             abun_family)
  bf_r6 <- bff("raw_rich",  paste(delta_s, "+ abundance_s"), rich_family)
  fit6 <- brm(
    bf_s2_mean + bf_s2_delta + bf_a6 + bf_r6 + set_rescor(FALSE),
    data  = dat,
    prior = c(sp_s2, abun_priors(intercept_only = TRUE), rich_priors()),
    cores = cores, chains = chains, iter = iter
  )
  saveRDS(fit6, here::here(paste0("Output/Models/", pfx, "_", sfx6, ".rds")))
  cat("  -> saved", paste0(pfx, "_", sfx6, ".rds"), "\n")

  # ---- Stage 2 LOO --------------------------------------------------
  cat(pfx, "| Computing Stage 2 LOO...\n")
  fit5 <- add_criterion(fit5, "loo", moment_match = TRUE)
  fit6 <- add_criterion(fit6, "loo", moment_match = TRUE)

  nobs_s2 <- sapply(list(winner_fit, fit5, fit6), nobs)
  cat("  nobs check:", paste(nobs_s2, collapse = " "), "\n")
  stopifnot("nobs mismatch in Stage 2" = length(unique(nobs_s2)) == 1L)

  s2_names <- c(paste0(pfx, "_", winner_num),
                paste0(pfx, "_", sfx5),
                paste0(pfx, "_", sfx6))
  s2_comp  <- loo_compare(winner_fit, fit5, fit6, model_names = s2_names)
  cat(pfx, "| === Stage 2 loo_compare ===\n"); print(s2_comp)

  s2_df <- as.data.frame(s2_comp)
  write.csv(cbind(model = rownames(s2_df), s2_df),
            here::here(paste0("Output/model_selection/", pfx, "_stage2_loo.csv")),
            row.names = FALSE)

  # ---- Bayes R2 -----------------------------------------------------
  r2 <- tryCatch(
    brms::bayes_R2(winner_fit, summary = TRUE),
    error = function(e) { cat("  Bayes R2 failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(r2)) {
    cat(pfx, "| Bayes R2 (winner Model", winner_num, "):\n"); print(r2)
    write.csv(cbind(response = rownames(r2), as.data.frame(r2)),
              here::here(paste0("Output/model_selection/", pfx, "_rr_bayes_r2.csv")),
              row.names = FALSE)
    cat("  -> saved stage2 selection tables\n")
  }

  cat("=== Summary: winner Model", winner_num, "===\n")
  cat("===", pfx, "DONE ===\n")

  invisible(list(
    winner   = winner_num,
    s1_comp  = s1_comp,
    s2_comp  = s2_comp,
    s1_fits  = list(fit_1 = fit1, fit_2 = fit2, fit_3 = fit3, fit_4 = fit4),
    s2_fits  = list(winner = winner_fit, h1 = fit5, h2 = fit6)
  ))
}
