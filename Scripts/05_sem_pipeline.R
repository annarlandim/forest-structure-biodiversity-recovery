###############################################################
## run_sem_pipeline()                                        ##
## Two-stage LOO SEM selection for one taxon / one dataset. ##
## Template: Scripts/05_Test_SEMs_new_model_selection.R     ##
###############################################################
#
# Arguments
#   taxon_name   character  e.g. "bats"
#   dat          data frame e.g. data_all$bats  (already scaled)
#   dataset_code character  "a" | "c" | "p"
#   abun_family  brms family object — decided ONCE and frozen across all 6 models
#   cores/chains/iter — passed through to brm()
#
# Abundance family → prior table
#   poisson                  b (no shape)
#   negbinomial              b + gamma(1,1) shape
#   lognormal                b + exponential(1) sigma
#   zero_inflated_negbinomial  b + gamma(1,1) shape + beta(1,1) zi
#   hurdle_lognormal         b + exponential(1) sigma + beta(1,1) hu
#   (Intercept replaces b wherever the submodel is ~1)
#
# Variable names by dataset_code
#   a → MeanIndex1 / DeltaIndex1  (+ _s scaled versions)
#   c → CMeanIndex1 / CDeltaIndex1
#   p → PMeanIndex1 / PDeltaIndex1
#
# Stage 1 winner rule
#   Decisive if elpd_diff > 2*se_diff over ALL others → winner = best model.
#   Otherwise tie → simplest model retaining BOTH structural pathways
#   (i.e. MeanIndex and DeltaIndex both in response submodels).
#   Simplicity order for tie-break: 4 < 2 < 1  (Model 3 never qualifies —
#   it removes structure from response submodels).
#
# Stage 2 (built from winner)
#   H1_only (_5): abundance ~ mean_s        ;  rr_rich_mn ~ abundance_s
#   H2_only (_6): abundance ~ 1             ;  rr_rich_mn ~ delta_s + abundance_s
#   Structure submodels match the winner's (time present for M1/2/3; ~1 for M4).
#
# Output
#   Output/Models/<taxon>_<code>_<model>.rds   (6 files)
#   Output/model_selection/<taxon>_<code>_stage1_loo.csv
#   Output/model_selection/<taxon>_<code>_stage1_winner.csv
#   Output/model_selection/<taxon>_<code>_stage2_loo.csv
#   Output/model_selection/<taxon>_<code>_bayes_r2.csv
###############################################################

run_sem_pipeline <- function(
    taxon_name,
    dat,
    dataset_code,
    abun_family,
    shape_prior = "gamma(1, 1)",   # data-anchored prior string for NB/ZINB shape
    cores = 4L,
    chains = 4L,
    iter   = 2000L
) {
  stopifnot(is.character(taxon_name), length(taxon_name) == 1L)
  stopifnot(dataset_code %in% c("a", "c", "p"))

  # ------------------------------------------------------------------ #
  # 1. Variable names                                                    #
  # ------------------------------------------------------------------ #
  vars <- switch(dataset_code,
    "a" = list(mean_var = "MeanIndex1",   delta_var = "DeltaIndex1",
               mean_s   = "MeanIndex1_s", delta_s   = "DeltaIndex1_s"),
    "c" = list(mean_var = "CMeanIndex1",  delta_var = "CDeltaIndex1",
               mean_s   = "CMeanIndex1_s",delta_s   = "CDeltaIndex1_s"),
    "p" = list(mean_var = "PMeanIndex1",  delta_var = "PDeltaIndex1",
               mean_s   = "PMeanIndex1_s",delta_s   = "PDeltaIndex1_s")
  )
  mean_var  <- vars$mean_var;  delta_var <- vars$delta_var
  mean_s    <- vars$mean_s;    delta_s   <- vars$delta_s

  # brms strips non-alphanumeric chars from response names for resp tags
  mean_resp  <- gsub("[^[:alnum:]]", "", mean_var)   # e.g. "MeanIndex1"
  delta_resp <- gsub("[^[:alnum:]]", "", delta_var)
  abun_resp  <- "abundance"
  rich_resp  <- "rrrichmn"     # from rr_rich_mn

  fam_name <- abun_family$family
  pfx      <- paste0(taxon_name, "_", dataset_code)  # e.g. "bats_a"

  # ------------------------------------------------------------------ #
  # 2. Output directories                                                #
  # ------------------------------------------------------------------ #
  dir.create(here::here("Output/Models"),          showWarnings = FALSE, recursive = TRUE)
  dir.create(here::here("Output/model_selection"), showWarnings = FALSE, recursive = TRUE)

  # ------------------------------------------------------------------ #
  # 3. Helpers                                                           #
  # ------------------------------------------------------------------ #

  # Build a bf() from string components
  bff <- function(resp, rhs, fam) {
    brms::bf(as.formula(paste(resp, "~", rhs)), family = fam)
  }

  # Build a prior_string() call with optional resp
  ps <- function(dist, cls, resp = NULL) {
    args <- list(prior = dist, class = cls)
    if (!is.null(resp)) args[["resp"]] <- resp
    do.call(brms::prior_string, args)
  }

  # Structure submodel priors (Intercept vs b depending on ~1 vs ~R_RegTime_s)
  struct_priors <- function(intercept_only = FALSE) {
    cls <- if (intercept_only) "Intercept" else "b"
    c(ps("normal(0, 1)",   cls,     mean_resp),
      ps("exponential(1)", "sigma", mean_resp),
      ps("normal(0, 1)",   cls,     delta_resp),
      ps("exponential(1)", "sigma", delta_resp))
  }

  # Abundance priors — family-aware; intercept_only switches b -> Intercept
  # Dispersion / zi / hu priors added for all models regardless of intercept_only
  abun_priors <- function(intercept_only = FALSE) {
    cls <- if (intercept_only) "Intercept" else "b"
    p   <- ps("normal(0, 1)", cls, abun_resp)
    if (fam_name %in% c("negbinomial", "zero_inflated_negbinomial"))
      p <- c(p, ps(shape_prior,      "shape", abun_resp))
    if (fam_name == "zero_inflated_negbinomial")
      p <- c(p, ps("beta(1, 1)",     "zi",    abun_resp))
    if (fam_name %in% c("lognormal", "hurdle_lognormal"))
      p <- c(p, ps("exponential(1)", "sigma", abun_resp))
    if (fam_name == "hurdle_lognormal")
      p <- c(p, ps("beta(1, 1)",     "hu",    abun_resp))
    p
  }

  # Richness priors — always the same
  rich_priors <- function() {
    c(ps("normal(0, 1)",   "b",     rich_resp),
      ps("exponential(3)", "sigma", rich_resp))
  }

  # ------------------------------------------------------------------ #
  # 4. Shared structure submodels                                        #
  # ------------------------------------------------------------------ #
  bf_mean      <- bff(mean_var,  "R_RegTime_s", gaussian())
  bf_delta     <- bff(delta_var, "R_RegTime_s", gaussian())
  bf_mean_int  <- bff(mean_var,  "1",           gaussian())
  bf_delta_int <- bff(delta_var, "1",           gaussian())

  fit_one <- function(label, bf_str_m, bf_str_d, bf_abun, bf_rich,
                       s_priors) {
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
  bf_a1 <- bff("abundance",  paste("R_RegTime_s +", mean_s, "+", delta_s), abun_family)
  bf_r1 <- bff("rr_rich_mn", paste("R_RegTime_s +", mean_s, "+", delta_s, "+ abundance_s"),
               gaussian())
  fit1 <- fit_one("1", bf_mean, bf_delta, bf_a1, bf_r1, struct_priors())

  # Model 2: full_mediation — RegTime only upstream
  bf_a2 <- bff("abundance",  paste(mean_s, "+", delta_s), abun_family)
  bf_r2 <- bff("rr_rich_mn", paste(mean_s, "+", delta_s, "+ abundance_s"), gaussian())
  fit2 <- fit_one("2", bf_mean, bf_delta, bf_a2, bf_r2, struct_priors())

  # Model 3: direct — structure removed from response submodels
  bf_a3 <- bff("abundance",  "R_RegTime_s",             abun_family)
  bf_r3 <- bff("rr_rich_mn", "R_RegTime_s + abundance_s", gaussian())
  fit3 <- fit_one("3", bf_mean, bf_delta, bf_a3, bf_r3, struct_priors())

  # Model 4: structure_only — RegTime absent; structure subs are ~1
  bf_a4 <- bff("abundance",  paste(mean_s, "+", delta_s), abun_family)
  bf_r4 <- bff("rr_rich_mn", paste(mean_s, "+", delta_s, "+ abundance_s"), gaussian())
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
  # rownames are "{pfx}_1".."{pfx}_4" ordered best -> worst
  ordered_rn   <- rownames(s1_df)
  ordered_nums <- sub(paste0(pfx, "_"), "", ordered_rn, fixed = TRUE)  # "1","2","3","4"
  best_num     <- ordered_nums[1L]

  others_df    <- s1_df[-1L, , drop = FALSE]
  decisive     <- all(-others_df$elpd_diff > 2 * others_df$se_diff)

  # Tie-break candidates: models with BOTH structural pathways in response subs
  # Simplest first: 4 (no time) < 2 (full_med) < 1 (partial)
  # Model 3 (direct) is never a valid Stage 2 base — it lacks structure in responses
  both_paths <- c("4", "2", "1")

  if (decisive) {
    winner_num    <- best_num
    winner_reason <- "decisively best"
    if (!winner_num %in% both_paths)
      warning(pfx, ": decisive winner (Model ", winner_num,
              ") lacks both structural pathways; Stage 2 decomposition may be uninformative.")
  } else {
    tied_nums <- c(best_num,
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

  top_elpd_num   <- ordered_nums[1L]            # best model by raw elpd
  top_has_paths  <- top_elpd_num %in% both_paths # TRUE if it retains both structural paths

  winner_info <- data.frame(
    winner        = paste0(pfx, "_", winner_num),
    winner_number = winner_num,
    reason        = winner_reason,
    top_elpd_model             = top_elpd_num,
    top_elpd_has_both_pathways = top_has_paths,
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
  # Structure subs for Stage 2: from winner
  #   winner %in% {1,2,3} -> ~R_RegTime_s;  winner == 4 -> ~1
  winner_int   <- winner_num == "4"
  bf_s2_mean   <- if (winner_int) bf_mean_int  else bf_mean
  bf_s2_delta  <- if (winner_int) bf_delta_int else bf_delta
  sp_s2        <- struct_priors(intercept_only = winner_int)
  winner_fit   <- switch(winner_num, "1" = fit1, "2" = fit2, "3" = fit3, "4" = fit4)

  sfx5  <- paste0(winner_num, "_5")   # e.g. "2_5"
  sfx6  <- paste0(winner_num, "_6")   # e.g. "2_6"

  # H1_only: mean -> abundance -> richness (mediated pathway)
  # Keep only mean_s in abundance; keep only abundance_s in richness
  cat(pfx, "| Fitting Model", sfx5, "(H1_only)...\n")
  bf_a5 <- bff("abundance",  mean_s,        abun_family)
  bf_r5 <- bff("rr_rich_mn", "abundance_s", gaussian())
  fit5 <- brm(
    bf_s2_mean + bf_s2_delta + bf_a5 + bf_r5 + set_rescor(FALSE),
    data  = dat,
    prior = c(sp_s2, abun_priors(), rich_priors()),
    cores = cores, chains = chains, iter = iter
  )
  saveRDS(fit5, here::here(paste0("Output/Models/", pfx, "_", sfx5, ".rds")))
  cat("  -> saved", paste0(pfx, "_", sfx5, ".rds"), "\n")

  # H2_only: delta -> richness direct; abundance intercept-only (sampling control)
  cat(pfx, "| Fitting Model", sfx6, "(H2_only)...\n")
  bf_a6 <- bff("abundance",  "1",                             abun_family)
  bf_r6 <- bff("rr_rich_mn", paste(delta_s, "+ abundance_s"), gaussian())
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
  s2_comp <- loo_compare(winner_fit, fit5, fit6, model_names = s2_names)
  cat(pfx, "| === Stage 2 loo_compare ===\n"); print(s2_comp)

  s2_df <- as.data.frame(s2_comp)
  write.csv(cbind(model = rownames(s2_df), s2_df),
            here::here(paste0("Output/model_selection/", pfx, "_stage2_loo.csv")),
            row.names = FALSE)

  # ---- Bayes R2 for winner ------------------------------------------
  r2 <- bayes_R2(winner_fit)
  cat(pfx, "| Bayes R2 (winner Model", winner_num, "):\n"); print(r2)
  r2_df <- as.data.frame(r2)
  write.csv(cbind(response = rownames(r2_df), r2_df),
            here::here(paste0("Output/model_selection/", pfx, "_bayes_r2.csv")),
            row.names = FALSE)
  cat("  -> saved stage2 selection tables\n")

  # ---- Family consistency assertion ---------------------------------
  all_fits  <- list(fit1, fit2, fit3, fit4, fit5, fit6)
  fam_check <- vapply(all_fits,
                      function(f) f$family[[abun_resp]]$family,
                      character(1L))
  stopifnot("FAMILY INCONSISTENCY across models" = length(unique(fam_check)) == 1L)
  cat(pfx, "| Family consistency PASSED:", unique(fam_check), "\n")

  # ---- Summaries ----------------------------------------------------
  cat("\n=== Summary: winner Model", winner_num, "===\n"); print(summary(winner_fit))
  cat("\n=== Summary:", sfx5, "(H1_only) ===\n");          print(summary(fit5))
  cat("\n=== Summary:", sfx6, "(H2_only) ===\n");          print(summary(fit6))

  cat("\n===", pfx, "DONE ===\n")

  invisible(list(
    s1_fits  = list(fit_1 = fit1, fit_2 = fit2, fit_3 = fit3, fit_4 = fit4),
    winner   = winner_num,
    s2_fits  = list(winner = winner_fit, h1 = fit5, h2 = fit6),
    s1_comp  = s1_comp,
    s2_comp  = s2_comp,
    bayes_r2 = r2
  ))
}
