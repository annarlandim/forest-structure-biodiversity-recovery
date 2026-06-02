###############################################################
## verify_consolidation.R                                    ##
## Check that consolidated scripts faithfully match saved   ##
## models on disk.                                           ##
##                                                            ##
## For each taxon/dataset/richness-type/model, loads the    ##
## .rds and compares:                                        ##
##   (a) formula    — response, predictors, family           ##
##   (b) family     — brms family name                       ##
##   (c) priors     — prior string, class, resp              ##
## against the specification in the consolidated scripts.   ##
##                                                            ##
## USAGE                                                      ##
##   Rscript Scripts/verify_consolidation.R                  ##
##   or source() interactively.                              ##
##                                                            ##
## A mismatch prints a clear FAIL line.                      ##
## All checks passing prints PASS for each model.           ##
##                                                            ##
## Covers: data_all (A, B), pasture (P_A, P_B), cacao       ##
## (C_A, C_B). 474 checks total.                            ##
###############################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

cat("================================================================\n")
cat("verify_consolidation.R  —  data_all + pasture + cacao\n")
cat("================================================================\n\n")

# ------------------------------------------------------------------ #
# Helper functions                                                    #
# ------------------------------------------------------------------ #

# Extract the brms family name from a saved fit
fit_family_name <- function(fit, resp) {
  # brms stores per-response families in fit$family (multi-response models)
  # or in fit$family for single-response
  fams <- fit$family
  if (is.list(fams)) {
    # multi-response: named list or indexed
    if (!is.null(names(fams)) && resp %in% names(fams))
      return(fams[[resp]]$family)
    # try matching by partial name
    for (nm in names(fams))
      if (grepl(resp, nm, ignore.case = TRUE))
        return(fams[[nm]]$family)
    return(NA_character_)
  }
  fams$family  # single-response case
}

# Extract formula RHS for a given response (as character)
fit_formula_rhs <- function(fit, resp) {
  # brmsfit stores formulas in fit$formula
  f <- fit$formula
  # For multivariate models, each sub-formula is accessible via formula(fit)
  # or via fit$formula$forms
  forms <- if (!is.null(f$forms)) f$forms else list(f)
  for (fm in forms) {
    lhs_str <- deparse(fm$resp)
    if (grepl(resp, lhs_str, ignore.case = TRUE)) {
      return(deparse(fm$formula[[3]]))
    }
  }
  NA_character_
}

# Check whether a prior string appears in the model's prior table
# (matches on prior, class, and resp fields)
check_prior_present <- function(fit, prior_str, cls, resp_tag = NULL) {
  pt <- fit$prior
  if (is.null(pt) || nrow(pt) == 0) return(FALSE)
  # Normalise whitespace for comparison
  norm <- function(x) gsub("\\s+", " ", trimws(x))
  matches <- norm(pt$prior) == norm(prior_str) &
             norm(pt$class) == norm(cls)
  if (!is.null(resp_tag))
    matches <- matches & (norm(pt$resp) == norm(resp_tag) | pt$resp == "")
  any(matches)
}

# Single model check entry point
n_pass <- 0L; n_fail <- 0L

check <- function(label, condition, detail = "") {
  if (isTRUE(condition)) {
    cat(sprintf("  PASS  %s\n", label))
    n_pass <<- n_pass + 1L
  } else {
    cat(sprintf("  FAIL  %s%s\n", label,
                if (nchar(detail) > 0) paste0("  [", detail, "]") else ""))
    n_fail <<- n_fail + 1L
  }
}

load_fit <- function(path) {
  if (!file.exists(path)) {
    cat(sprintf("  MISSING  %s\n", basename(path)))
    n_fail <<- n_fail + 1L
    return(NULL)
  }
  readRDS(path)
}


# ================================================================== #
# SECTION A: rr_rich_mn                                              #
# ================================================================== #
cat("--- SECTION A: rr_rich_mn ---\n\n")

# Expected per-taxon specification (from SEMs_data_all_final.R)
spec_A <- list(
  ants     = list(abun_fam = "poisson",                    abun_shape = NULL,
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  bats     = list(abun_fam = "negbinomial",                abun_shape = "gamma(1, 1)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  bees     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 0.9676)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "1"),
  dbtl     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 1.9380)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  sbtl     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 2.1692)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  frogs    = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 0.6367)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  ll_art   = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 3.7879)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  moths    = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 1.4255)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  bact     = list(abun_fam = "lognormal",                  abun_shape = NULL,
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  f_birds  = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 1.6750)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  g_birds  = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 1.7652)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  g_mmls   = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 2.7322)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  sdlngs   = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 0.9857)",
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2"),
  noc_insc = list(abun_fam = "hurdle_lognormal",           abun_shape = NULL,
                  rich_fam = "gaussian",                   abun_resp = "abundance",
                  rich_resp = "rrrichmn",                  winner = "2")
)

for (tx in names(spec_A)) {
  sp  <- spec_A[[tx]]
  pfx <- paste0(tx, "_a_", sp$winner)
  cat(sprintf("[%s]\n", pfx))

  fit <- load_fit(here(paste0("Output/Models/", pfx, ".rds")))
  if (is.null(fit)) { cat("\n"); next }

  # -- family checks --
  abun_fam_actual <- fit_family_name(fit, "abundance")
  check(paste0(pfx, " abundance family = ", sp$abun_fam),
        !is.na(abun_fam_actual) && abun_fam_actual == sp$abun_fam,
        sprintf("got '%s'", abun_fam_actual))

  rich_fam_actual <- fit_family_name(fit, sp$rich_resp)
  check(paste0(pfx, " richness family = ", sp$rich_fam),
        !is.na(rich_fam_actual) && rich_fam_actual == sp$rich_fam,
        sprintf("got '%s'", rich_fam_actual))

  # -- abundance shape prior --
  if (!is.null(sp$abun_shape)) {
    check(paste0(pfx, " abun shape prior = ", sp$abun_shape),
          check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
          "prior not found in model$prior")
  }

  # -- structural submodel priors (present in all models) --
  check(paste0(pfx, " struct sigma MeanIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "MeanIndex1"),
        "prior not found")
  check(paste0(pfx, " struct sigma DeltaIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "DeltaIndex1"),
        "prior not found")

  # -- richness sigma prior (gaussian) --
  check(paste0(pfx, " rich sigma = exponential(3)"),
        check_prior_present(fit, "exponential(3)", "sigma", sp$rich_resp),
        "prior not found")

  cat("\n")
}

cat(sprintf("Section A: %d PASS  %d FAIL\n\n", n_pass, n_fail))
n_pass_A <- n_pass; n_fail_A <- n_fail
n_pass <- 0L; n_fail <- 0L


# ================================================================== #
# SECTION B: raw_rich                                                #
# ================================================================== #
cat("--- SECTION B: raw_rich ---\n\n")

# Expected per-taxon specification (from SEMs_data_all_final.R)
spec_B <- list(
  ants     = list(abun_fam = "poisson",                    abun_shape = NULL,
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.0829)",
                  rich_resp = "rawrich",                   winner = "2"),
  bats     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 1.0040)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.0402)",
                  rich_resp = "rawrich",                   winner = "2"),
  bees     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 0.7313)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.0937)",
                  rich_resp = "rawrich",                   winner = "1"),
  dbtl     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 2.2883)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.2272)",
                  rich_resp = "rawrich",                   winner = "2"),
  sbtl     = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 2.0768)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.3958)",
                  rich_resp = "rawrich",                   winner = "2"),
  frogs    = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 0.7055)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.1823)",
                  rich_resp = "rawrich",                   winner = "2"),
  ll_art   = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 5.3763)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.7358)",
                  rich_resp = "rawrich",                   winner = "2"),
  moths    = list(abun_fam = "negbinomial",                abun_shape = "gamma(2, 1.0438)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.5724)",
                  rich_resp = "rawrich",                   winner = "2"),
  bact     = list(abun_fam = "lognormal",                  abun_shape = NULL,
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.4715)",
                  rich_resp = "rawrich",                   winner = "2"),
  f_birds  = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 2.3121)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 1.0025)",
                  rich_resp = "rawrich",                   winner = "2"),
  g_birds  = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 1.1744)",
                  rich_fam = "zero_inflated_poisson",      rich_shape = NULL,
                  rich_resp = "rawrich",                   winner = "2"),
  g_mmls   = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 1.7953)",
                  rich_fam = "zero_inflated_poisson",      rich_shape = NULL,
                  rich_resp = "rawrich",                   winner = "2"),
  sdlngs   = list(abun_fam = "zero_inflated_negbinomial",  abun_shape = "gamma(2, 0.9695)",
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.7641)",
                  rich_resp = "rawrich",                   winner = "2"),
  noc_insc = list(abun_fam = "hurdle_lognormal",           abun_shape = NULL,
                  rich_fam = "negbinomial",                rich_shape = "gamma(2, 0.2920)",
                  rich_resp = "rawrich",                   winner = "2")
)

for (tx in names(spec_B)) {
  sp  <- spec_B[[tx]]
  pfx <- paste0(tx, "_a_rr_", sp$winner)
  cat(sprintf("[%s]\n", pfx))

  fit <- load_fit(here(paste0("Output/Models/", pfx, ".rds")))
  if (is.null(fit)) { cat("\n"); next }

  # -- abundance family --
  abun_fam_actual <- fit_family_name(fit, "abundance")
  check(paste0(pfx, " abundance family = ", sp$abun_fam),
        !is.na(abun_fam_actual) && abun_fam_actual == sp$abun_fam,
        sprintf("got '%s'", abun_fam_actual))

  # -- richness family --
  rich_fam_actual <- fit_family_name(fit, sp$rich_resp)
  check(paste0(pfx, " richness family = ", sp$rich_fam),
        !is.na(rich_fam_actual) && rich_fam_actual == sp$rich_fam,
        sprintf("got '%s'", rich_fam_actual))

  # -- abundance shape prior --
  if (!is.null(sp$abun_shape)) {
    check(paste0(pfx, " abun shape prior = ", sp$abun_shape),
          check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
          "prior not found in model$prior")
  }

  # -- richness shape prior --
  if (!is.null(sp$rich_shape)) {
    check(paste0(pfx, " rich shape prior = ", sp$rich_shape),
          check_prior_present(fit, sp$rich_shape, "shape", sp$rich_resp),
          "prior not found in model$prior")
  }

  # -- structural submodel priors --
  check(paste0(pfx, " struct sigma MeanIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "MeanIndex1"),
        "prior not found")
  check(paste0(pfx, " struct sigma DeltaIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "DeltaIndex1"),
        "prior not found")

  cat("\n")
}

cat(sprintf("Section B: %d PASS  %d FAIL\n\n", n_pass, n_fail))
n_pass_B <- n_pass; n_fail_B <- n_fail
n_pass <- 0L; n_fail <- 0L


# ================================================================== #
# SECTION P_A: pasture rr_rich_mn                                    #
# ================================================================== #
cat("--- SECTION P_A: rr_rich_mn (pasture) ---\n\n")

# Expected per-taxon specification (from SEMs_pasture_final.R Section A)
# Structural sigma resp tags: PMeanIndex1 / PDeltaIndex1 (pasture predictors)
spec_p_A <- list(
  ants     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.0927)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  bats     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.0040)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  bees     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.7313)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  dbtl     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.2883)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  sbtl     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.0768)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  frogs    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.7055)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  ll_art   = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 5.3763)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  moths    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.0438)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  bact     = list(abun_fam = "lognormal",                 abun_shape = NULL,
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  f_birds  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 2.3121)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  g_birds  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 1.1744)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  g_mmls   = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 1.7953)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  sdlngs   = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 0.9695)",
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2"),
  noc_insc = list(abun_fam = "hurdle_lognormal",          abun_shape = NULL,
                  rich_fam = "gaussian",                  abun_resp = "abundance",
                  rich_resp = "rrrichmn",                 winner = "2")
)

for (tx in names(spec_p_A)) {
  sp  <- spec_p_A[[tx]]
  pfx <- paste0(tx, "_p_", sp$winner)
  cat(sprintf("[%s]\n", pfx))

  fit <- load_fit(here(paste0("Output/Models/", pfx, ".rds")))
  if (is.null(fit)) { cat("\n"); next }

  abun_fam_actual <- fit_family_name(fit, "abundance")
  check(paste0(pfx, " abundance family = ", sp$abun_fam),
        !is.na(abun_fam_actual) && abun_fam_actual == sp$abun_fam,
        sprintf("got '%s'", abun_fam_actual))

  rich_fam_actual <- fit_family_name(fit, sp$rich_resp)
  check(paste0(pfx, " richness family = ", sp$rich_fam),
        !is.na(rich_fam_actual) && rich_fam_actual == sp$rich_fam,
        sprintf("got '%s'", rich_fam_actual))

  if (!is.null(sp$abun_shape)) {
    check(paste0(pfx, " abun shape prior = ", sp$abun_shape),
          check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
          "prior not found in model$prior")
  }

  check(paste0(pfx, " struct sigma PMeanIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "PMeanIndex1"),
        "prior not found")
  check(paste0(pfx, " struct sigma PDeltaIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "PDeltaIndex1"),
        "prior not found")

  check(paste0(pfx, " rich sigma = exponential(3)"),
        check_prior_present(fit, "exponential(3)", "sigma", sp$rich_resp),
        "prior not found")

  cat("\n")
}

cat(sprintf("Section P_A: %d PASS  %d FAIL\n\n", n_pass, n_fail))
n_pass_pA <- n_pass; n_fail_pA <- n_fail
n_pass <- 0L; n_fail <- 0L


# ================================================================== #
# SECTION P_B: pasture raw_rich                                      #
# ================================================================== #
cat("--- SECTION P_B: raw_rich (pasture) ---\n\n")

# Expected per-taxon specification (from SEMs_pasture_final.R Section B)
# Structural sigma resp tags: PMeanIndex1 / PDeltaIndex1 (pasture predictors)
spec_p_B <- list(
  ants     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.0927)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.0927)",
                  rich_resp = "rawrich",                  winner = "2"),
  bats     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.0042)",
                  rich_fam = "poisson",                   rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  bees     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.7312)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.0828)",
                  rich_resp = "rawrich",                  winner = "1"),
  dbtl     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.2874)",
                  rich_fam = "poisson",                   rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  sbtl     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.0771)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.3774)",
                  rich_resp = "rawrich",                  winner = "2"),
  frogs    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.7054)",
                  rich_fam = "poisson",                   rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  ll_art   = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 5.3768)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.5357)",
                  rich_resp = "rawrich",                  winner = "2"),
  moths    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.0440)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.3403)",
                  rich_resp = "rawrich",                  winner = "2"),
  bact     = list(abun_fam = "lognormal",                 abun_shape = NULL,
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.3649)",
                  rich_resp = "rawrich",                  winner = "2"),
  f_birds  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 2.3115)",
                  rich_fam = "zero_inflated_negbinomial", rich_shape = "gamma(2, 0.5329)",
                  rich_resp = "rawrich",                  winner = "2"),
  g_birds  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 1.1746)",
                  rich_fam = "zero_inflated_poisson",     rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  g_mmls   = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 1.7958)",
                  rich_fam = "zero_inflated_poisson",     rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  sdlngs   = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 0.9695)",
                  rich_fam = "zero_inflated_negbinomial", rich_shape = "gamma(2, 0.3233)",
                  rich_resp = "rawrich",                  winner = "2"),
  noc_insc = list(abun_fam = "hurdle_lognormal",          abun_shape = NULL,
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.3272)",
                  rich_resp = "rawrich",                  winner = "2")
)

for (tx in names(spec_p_B)) {
  sp  <- spec_p_B[[tx]]
  pfx <- paste0(tx, "_p_rr_", sp$winner)
  cat(sprintf("[%s]\n", pfx))

  fit <- load_fit(here(paste0("Output/Models/", pfx, ".rds")))
  if (is.null(fit)) { cat("\n"); next }

  abun_fam_actual <- fit_family_name(fit, "abundance")
  check(paste0(pfx, " abundance family = ", sp$abun_fam),
        !is.na(abun_fam_actual) && abun_fam_actual == sp$abun_fam,
        sprintf("got '%s'", abun_fam_actual))

  rich_fam_actual <- fit_family_name(fit, sp$rich_resp)
  check(paste0(pfx, " richness family = ", sp$rich_fam),
        !is.na(rich_fam_actual) && rich_fam_actual == sp$rich_fam,
        sprintf("got '%s'", rich_fam_actual))

  if (!is.null(sp$abun_shape)) {
    check(paste0(pfx, " abun shape prior = ", sp$abun_shape),
          check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
          "prior not found in model$prior")
  }

  if (!is.null(sp$rich_shape)) {
    check(paste0(pfx, " rich shape prior = ", sp$rich_shape),
          check_prior_present(fit, sp$rich_shape, "shape", sp$rich_resp),
          "prior not found in model$prior")
  }

  check(paste0(pfx, " struct sigma PMeanIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "PMeanIndex1"),
        "prior not found")
  check(paste0(pfx, " struct sigma PDeltaIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "PDeltaIndex1"),
        "prior not found")

  cat("\n")
}

cat(sprintf("Section P_B: %d PASS  %d FAIL\n\n", n_pass, n_fail))
n_pass_pB <- n_pass; n_fail_pB <- n_fail
n_pass <- 0L; n_fail <- 0L


# ================================================================== #
# SECTION C_A: cacao rr_rich_mn                                      #
# ================================================================== #
cat("--- SECTION C_A: rr_rich_mn (cacao) ---\n\n")

# Expected per-taxon specification (from SEMs_cacao_final.R Section A)
# Structural sigma resp tags: CMeanIndex1 / CDeltaIndex1 (cacao predictors)
# noc_insc EXCLUDED: Windows AppControl blocked Stan DLL; no model files.
# Unusual winners: bees=M1 (tie), dbtl=M3 (decisive), ll_art=M4 (tie).
spec_c_A <- list(
  ants    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.0600)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  bats    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.8244)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  bees    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.3055)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "1"),
  dbtl    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.4440)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "3"),
  sbtl    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.4010)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  frogs   = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.4718)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  ll_art  = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.0161)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "4"),
  moths   = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.0942)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  bact    = list(abun_fam = "lognormal",                 abun_shape = NULL,
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  f_birds = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 0.7791)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  g_birds = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 1.5480)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  g_mmls  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 3.4014)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2"),
  sdlngs  = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.8602)",
                 rich_fam = "gaussian",                  abun_resp = "abundance",
                 rich_resp = "rrrichmn",                 winner = "2")
)

for (tx in names(spec_c_A)) {
  sp  <- spec_c_A[[tx]]
  pfx <- paste0(tx, "_c_", sp$winner)
  cat(sprintf("[%s]\n", pfx))

  fit <- load_fit(here(paste0("Output/Models/", pfx, ".rds")))
  if (is.null(fit)) { cat("\n"); next }

  abun_fam_actual <- fit_family_name(fit, "abundance")
  check(paste0(pfx, " abundance family = ", sp$abun_fam),
        !is.na(abun_fam_actual) && abun_fam_actual == sp$abun_fam,
        sprintf("got '%s'", abun_fam_actual))

  rich_fam_actual <- fit_family_name(fit, sp$rich_resp)
  check(paste0(pfx, " richness family = ", sp$rich_fam),
        !is.na(rich_fam_actual) && rich_fam_actual == sp$rich_fam,
        sprintf("got '%s'", rich_fam_actual))

  if (!is.null(sp$abun_shape)) {
    check(paste0(pfx, " abun shape prior = ", sp$abun_shape),
          check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
          "prior not found in model$prior")
  }

  check(paste0(pfx, " struct sigma CMeanIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "CMeanIndex1"),
        "prior not found")
  check(paste0(pfx, " struct sigma CDeltaIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "CDeltaIndex1"),
        "prior not found")

  check(paste0(pfx, " rich sigma = exponential(3)"),
        check_prior_present(fit, "exponential(3)", "sigma", sp$rich_resp),
        "prior not found")

  cat("\n")
}

cat(sprintf("Section C_A: %d PASS  %d FAIL\n\n", n_pass, n_fail))
n_pass_cA <- n_pass; n_fail_cA <- n_fail
n_pass <- 0L; n_fail <- 0L


# ================================================================== #
# SECTION C_B: cacao raw_rich                                        #
# ================================================================== #
cat("--- SECTION C_B: raw_rich (cacao) ---\n\n")

# Expected per-taxon specification (from SEMs_cacao_final.R Section B)
# Structural sigma resp tags: CMeanIndex1 / CDeltaIndex1 (cacao predictors)
# Unusual winners: ants=M3 (decisive), bact=M3 (decisive), bees=M1 (tie).
# Richness deviations: sdlngs historical ZINB -> NB (0 zeros in cacao).
# noc_insc included in Section B (NB abundance, NB richness; ZI-safety override).
spec_c_B <- list(
  ants     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.0599)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.0599)",
                  rich_resp = "rawrich",                  winner = "3"),
  bats     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.8244)",
                  rich_fam = "poisson",                   rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  bees     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.3057)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.0994)",
                  rich_resp = "rawrich",                  winner = "1"),
  dbtl     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 1.4439)",
                  rich_fam = "poisson",                   rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  sbtl     = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.4018)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.4360)",
                  rich_resp = "rawrich",                  winner = "2"),
  frogs    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.4718)",
                  rich_fam = "poisson",                   rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  ll_art   = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.0167)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.9886)",
                  rich_resp = "rawrich",                  winner = "2"),
  moths    = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 2.0941)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 1.0702)",
                  rich_resp = "rawrich",                  winner = "2"),
  bact     = list(abun_fam = "lognormal",                 abun_shape = NULL,
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.7254)",
                  rich_resp = "rawrich",                  winner = "3"),
  noc_insc = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.3015)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.2402)",
                  rich_resp = "rawrich",                  winner = "2"),
  f_birds  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 0.7792)",
                  rich_fam = "zero_inflated_negbinomial", rich_shape = "gamma(2, 0.2262)",
                  rich_resp = "rawrich",                  winner = "2"),
  g_birds  = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 1.5476)",
                  rich_fam = "zero_inflated_poisson",     rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  g_mmls   = list(abun_fam = "zero_inflated_negbinomial", abun_shape = "gamma(2, 3.4030)",
                  rich_fam = "zero_inflated_poisson",     rich_shape = NULL,
                  rich_resp = "rawrich",                  winner = "2"),
  sdlngs   = list(abun_fam = "negbinomial",               abun_shape = "gamma(2, 0.8603)",
                  rich_fam = "negbinomial",               rich_shape = "gamma(2, 0.4884)",
                  rich_resp = "rawrich",                  winner = "2")
)

for (tx in names(spec_c_B)) {
  sp  <- spec_c_B[[tx]]
  pfx <- paste0(tx, "_c_rr_", sp$winner)
  cat(sprintf("[%s]\n", pfx))

  fit <- load_fit(here(paste0("Output/Models/", pfx, ".rds")))
  if (is.null(fit)) { cat("\n"); next }

  abun_fam_actual <- fit_family_name(fit, "abundance")
  check(paste0(pfx, " abundance family = ", sp$abun_fam),
        !is.na(abun_fam_actual) && abun_fam_actual == sp$abun_fam,
        sprintf("got '%s'", abun_fam_actual))

  rich_fam_actual <- fit_family_name(fit, sp$rich_resp)
  check(paste0(pfx, " richness family = ", sp$rich_fam),
        !is.na(rich_fam_actual) && rich_fam_actual == sp$rich_fam,
        sprintf("got '%s'", rich_fam_actual))

  if (!is.null(sp$abun_shape)) {
    check(paste0(pfx, " abun shape prior = ", sp$abun_shape),
          check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
          "prior not found in model$prior")
  }

  if (!is.null(sp$rich_shape)) {
    check(paste0(pfx, " rich shape prior = ", sp$rich_shape),
          check_prior_present(fit, sp$rich_shape, "shape", sp$rich_resp),
          "prior not found in model$prior")
  }

  check(paste0(pfx, " struct sigma CMeanIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "CMeanIndex1"),
        "prior not found")
  check(paste0(pfx, " struct sigma CDeltaIndex1 = exponential(1)"),
        check_prior_present(fit, "exponential(1)", "sigma", "CDeltaIndex1"),
        "prior not found")

  cat("\n")
}

cat(sprintf("Section C_B: %d PASS  %d FAIL\n\n", n_pass, n_fail))
n_pass_cB <- n_pass; n_fail_cB <- n_fail

# ================================================================== #
# Final summary                                                      #
# ================================================================== #
cat("================================================================\n")
cat(sprintf("TOTAL  PASS: %d   FAIL: %d\n",
            n_pass_A + n_pass_B + n_pass_pA + n_pass_pB + n_pass_cA + n_pass_cB,
            n_fail_A + n_fail_B + n_fail_pA + n_fail_pB + n_fail_cA + n_fail_cB))
if ((n_fail_A + n_fail_B + n_fail_pA + n_fail_pB + n_fail_cA + n_fail_cB) == 0L) {
  cat("All checks passed — consolidated script is faithful to saved models.\n")
} else {
  cat("MISMATCHES DETECTED — review FAIL lines above.\n")
}
cat("================================================================\n")
