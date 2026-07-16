###############################################################
## 06_sem_pipeline_og.R                                      ##
## OG-only M4 pipeline (no RegTime variation)                ##
##                                                           ##
## run_sem_og()    — Section A: rr_rich_mn (Gaussian)        ##
## run_sem_og_rr() — Section B: raw_rich (count family)      ##
##                                                           ##
## Only M4 (structure_only) is fitted:                       ##
##   mean_var  ~ 1  (intercept-only structural sub-model)    ##
##   delta_var ~ 1                                           ##
##   abundance ~ OG_MeanIndex1_s + OG_DeltaIndex1_s         ##
##   richness  ~ OG_MeanIndex1_s + OG_DeltaIndex1_s         ##
##              + abundance_s                                ##
##                                                           ##
## Output                                                    ##
##   Output/Models_06/{taxon}_og_4.rds                       ##
##   Output/Models_06/{taxon}_og_rr_4.rds                    ##
##   Output/model_selection_06/{taxon}_og_stage1_winner.csv  ##
##   Output/model_selection_06/{taxon}_og_rr_stage1_winner.. ##
##   Output/model_selection_06/{taxon}_og_bayes_r2.csv       ##
##   Output/model_selection_06/{taxon}_og_rr_bayes_r2.csv    ##
###############################################################

# ---- Section A: rr_rich_mn ----------------------------------------

run_sem_og <- function(
    taxon_name,
    dat,
    abun_family,
    abun_shape_prior = "gamma(1, 1)",
    cores  = 2L,
    chains = 4L,
    iter   = 2000L
) {
  stopifnot(is.character(taxon_name), length(taxon_name) == 1L)

  mean_var <- "OG_MeanIndex1";  delta_var <- "OG_DeltaIndex1"
  mean_s   <- "OG_MeanIndex1_s"; delta_s  <- "OG_DeltaIndex1_s"
  mean_resp  <- "OGMeanIndex1";  delta_resp <- "OGDeltaIndex1"
  abun_resp  <- "abundance";     rich_resp  <- "rrrichmn"    # brms strips non-alnum from rr_rich_mn

  abun_fam_name <- abun_family$family
  pfx <- paste0(taxon_name, "_og")

  dir.create(here::here("Output/Models_06"),          showWarnings = FALSE, recursive = TRUE)
  dir.create(here::here("Output/model_selection_06"), showWarnings = FALSE, recursive = TRUE)

  rds_path <- function(suffix)
    here::here(paste0("Output/Models_06/",          pfx, "_", suffix, ".rds"))
  csv_path <- function(suffix)
    here::here(paste0("Output/model_selection_06/", pfx, "_", suffix, ".csv"))

  bff <- function(resp, rhs, fam)
    brms::bf(as.formula(paste(resp, "~", rhs)), family = fam)
  ps  <- function(dist, cls, resp = NULL) {
    args <- list(prior = dist, class = cls)
    if (!is.null(resp)) args[["resp"]] <- resp
    do.call(brms::prior_string, args)
  }

  # Structural submodels — intercept only
  bf_mean_int  <- bff(mean_var,  "1", gaussian())
  bf_delta_int <- bff(delta_var, "1", gaussian())

  struct_priors <- c(
    ps("normal(0, 1)",   "Intercept", mean_resp),
    ps("exponential(1)", "sigma",     mean_resp),
    ps("normal(0, 1)",   "Intercept", delta_resp),
    ps("exponential(1)", "sigma",     delta_resp)
  )

  abun_priors <- function() {
    p <- ps("normal(0, 1)", "b", abun_resp)
    if (abun_fam_name %in% c("negbinomial", "zero_inflated_negbinomial"))
      p <- c(p, ps(abun_shape_prior, "shape", abun_resp))
    if (abun_fam_name == "zero_inflated_negbinomial")
      p <- c(p, ps("beta(1, 1)", "zi", abun_resp))
    if (abun_fam_name %in% c("lognormal", "hurdle_lognormal"))
      p <- c(p, ps("exponential(1)", "sigma", abun_resp))
    p
  }

  rich_priors <- c(
    ps("normal(0, 1)",   "b",     rich_resp),
    ps("exponential(3)", "sigma", rich_resp)   # match 06_sem_pipeline.R convention
  )

  cat(sprintf("%s | abundance: %s | richness: gaussian (rr_rich_mn)\n",
              pfx, abun_fam_name))

  path <- rds_path("4")
  if (file.exists(path)) {
    cat(pfx, "| Model 4 already on disk — loading.\n")
    fit4 <- readRDS(path)
  } else {
    cat(pfx, "| Fitting Model 4 (M4-only, OG)...\n")
    bf_abun <- bff("abundance",  paste(mean_s, "+", delta_s), abun_family)
    bf_rich <- bff("rr_rich_mn", paste(mean_s, "+", delta_s, "+ abundance_s"), gaussian())
    fit4 <- brms::brm(
      bf_mean_int + bf_delta_int + bf_abun + bf_rich + brms::set_rescor(FALSE),
      data   = dat,
      prior  = c(struct_priors, abun_priors(), rich_priors),
      cores  = cores, chains = chains, iter = iter
    )
    saveRDS(fit4, path)
    cat("  -> saved", basename(path), "\n")
  }

  # Bayes R2
  r2 <- tryCatch(
    brms::bayes_R2(fit4, summary = TRUE),
    error = function(e) { cat("  Bayes R2 failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(r2)) {
    write.csv(cbind(response = rownames(as.data.frame(r2)), as.data.frame(r2)),
              csv_path("bayes_r2"), row.names = FALSE)
    cat("  -> saved bayes_r2\n")
  }

  # Winner CSV (M4 by design)
  winner_info <- data.frame(
    winner                         = paste0(pfx, "_4"),
    winner_number                  = "4",
    reason                         = "OG: only M4 fitted — no RegTime variation in OG plots",
    top_elpd_model                 = "4",
    top_elpd_has_both_pathways     = TRUE,
    stage1_winner_differs_from_top = FALSE,
    elpd_diff_vs_next              = NA_real_,
    se_diff_vs_next                = NA_real_
  )
  write.csv(winner_info, csv_path("stage1_winner"), row.names = FALSE)
  cat("  -> saved stage1_winner\n")
  cat("\n===", pfx, "DONE — M4 (OG-only) ===\n\n")

  invisible(list(winner = "4", fit = fit4))
}


# ---- Section B: raw_rich ------------------------------------------

run_sem_og_rr <- function(
    taxon_name,
    dat,
    abun_family,
    rich_family,
    abun_shape_prior = "gamma(1, 1)",
    rich_shape_prior = NULL,
    cores  = 2L,
    chains = 4L,
    iter   = 2000L
) {
  stopifnot(is.character(taxon_name), length(taxon_name) == 1L)

  mean_var <- "OG_MeanIndex1";  delta_var <- "OG_DeltaIndex1"
  mean_s   <- "OG_MeanIndex1_s"; delta_s  <- "OG_DeltaIndex1_s"
  mean_resp  <- "OGMeanIndex1";  delta_resp <- "OGDeltaIndex1"
  abun_resp  <- "abundance";     rich_resp  <- "rawrich"

  abun_fam_name <- abun_family$family
  rich_fam_name <- rich_family$family
  pfx <- paste0(taxon_name, "_og_rr")

  dir.create(here::here("Output/Models_06"),          showWarnings = FALSE, recursive = TRUE)
  dir.create(here::here("Output/model_selection_06"), showWarnings = FALSE, recursive = TRUE)

  rds_path <- function(suffix)
    here::here(paste0("Output/Models_06/",          pfx, "_", suffix, ".rds"))
  csv_path <- function(suffix)
    here::here(paste0("Output/model_selection_06/", pfx, "_", suffix, ".csv"))

  bff <- function(resp, rhs, fam)
    brms::bf(as.formula(paste(resp, "~", rhs)), family = fam)
  ps  <- function(dist, cls, resp = NULL) {
    args <- list(prior = dist, class = cls)
    if (!is.null(resp)) args[["resp"]] <- resp
    do.call(brms::prior_string, args)
  }

  bf_mean_int  <- bff(mean_var,  "1", gaussian())
  bf_delta_int <- bff(delta_var, "1", gaussian())

  struct_priors <- c(
    ps("normal(0, 1)",   "Intercept", mean_resp),
    ps("exponential(1)", "sigma",     mean_resp),
    ps("normal(0, 1)",   "Intercept", delta_resp),
    ps("exponential(1)", "sigma",     delta_resp)
  )

  abun_priors <- function() {
    p <- ps("normal(0, 1)", "b", abun_resp)
    if (abun_fam_name %in% c("negbinomial", "zero_inflated_negbinomial"))
      p <- c(p, ps(abun_shape_prior, "shape", abun_resp))
    if (abun_fam_name == "zero_inflated_negbinomial")
      p <- c(p, ps("beta(1, 1)", "zi", abun_resp))
    if (abun_fam_name %in% c("lognormal", "hurdle_lognormal"))
      p <- c(p, ps("exponential(1)", "sigma", abun_resp))
    p
  }

  rich_priors <- function() {
    p <- ps("normal(0, 1)", "b", rich_resp)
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
    p
  }

  cat(sprintf("%s | abundance: %s | richness: %s\n",
              pfx, abun_fam_name, rich_fam_name))

  path <- rds_path("4")
  if (file.exists(path)) {
    cat(pfx, "| Model 4 already on disk — loading.\n")
    fit4 <- readRDS(path)
  } else {
    cat(pfx, "| Fitting Model 4 (M4-only, OG)...\n")
    bf_abun <- bff("abundance", paste(mean_s, "+", delta_s), abun_family)
    bf_rich <- bff("raw_rich",  paste(mean_s, "+", delta_s, "+ abundance_s"), rich_family)
    fit4 <- brms::brm(
      bf_mean_int + bf_delta_int + bf_abun + bf_rich + brms::set_rescor(FALSE),
      data   = dat,
      prior  = c(struct_priors, abun_priors(), rich_priors()),
      cores  = cores, chains = chains, iter = iter
    )
    saveRDS(fit4, path)
    cat("  -> saved", basename(path), "\n")
  }

  # Bayes R2
  r2 <- tryCatch(
    brms::bayes_R2(fit4, summary = TRUE),
    error = function(e) { cat("  Bayes R2 failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(r2)) {
    write.csv(cbind(response = rownames(as.data.frame(r2)), as.data.frame(r2)),
              csv_path("bayes_r2"), row.names = FALSE)
    cat("  -> saved bayes_r2\n")
  }

  # Winner CSV (M4 by design)
  winner_info <- data.frame(
    winner                         = paste0(pfx, "_4"),
    winner_number                  = "4",
    reason                         = "OG: only M4 fitted — no RegTime variation in OG plots",
    top_elpd_model                 = "4",
    top_elpd_has_both_pathways     = TRUE,
    stage1_winner_differs_from_top = FALSE,
    elpd_diff_vs_next              = NA_real_,
    se_diff_vs_next                = NA_real_
  )
  write.csv(winner_info, csv_path("stage1_winner"), row.names = FALSE)
  cat("  -> saved stage1_winner\n")
  cat("\n===", pfx, "DONE — M4 (OG-only) ===\n\n")

  invisible(list(winner = "4", fit = fit4))
}
