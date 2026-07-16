###############################################################
## 06_verify_consolidation_06.R                              ##
## Check that step-06 consolidated scripts faithfully match ##
## saved models on disk.                                     ##
##                                                            ##
## For each taxon/dataset/richness-type, loads the winner   ##
## .rds and compares:                                        ##
##   (a) family    — brms family name for abundance + rich  ##
##   (b) priors    — shape prior string, class, resp         ##
##   (c) structure — structural sigma priors (resp tags)     ##
##                                                            ##
## Covers: rec_combined (A, B), rec_pasture (A, B),         ##
##         rec_cacao (A, B), og (A, B)                       ##
##                                                            ##
## OG: only M4 exists. Checks verify M4 fits and winner     ##
##     CSVs; no LOO comparison (by design).                  ##
##                                                            ##
## USAGE                                                      ##
##   Rscript Scripts/06_verify_consolidation_06.R            ##
##   or source() interactively.                              ##
###############################################################

setwd("C:/Users/arebe/Senckenberg Dropbox/Anna Rebello Landim/GitHub/HH_synthesis")
source("renv/activate.R")

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

cat("================================================================\n")
cat("06_verify_consolidation_06.R  — step-06 all datasets\n")
cat("================================================================\n\n")

# ------------------------------------------------------------------ #
# Helpers (identical pattern to 05_verify_consolidation.R)          #
# ------------------------------------------------------------------ #

fit_family_name <- function(fit, resp) {
  fams <- fit$family
  if (is.list(fams)) {
    if (!is.null(names(fams)) && resp %in% names(fams))
      return(fams[[resp]]$family)
    for (nm in names(fams))
      if (grepl(resp, nm, ignore.case = TRUE))
        return(fams[[nm]]$family)
    return(NA_character_)
  }
  fams$family
}

check_prior_present <- function(fit, prior_str, cls, resp_tag = NULL) {
  pt <- fit$prior
  if (is.null(pt) || nrow(pt) == 0) return(FALSE)
  norm <- function(x) gsub("\\s+", " ", trimws(x))
  matches <- norm(pt$prior) == norm(prior_str) &
             norm(pt$class) == norm(cls)
  if (!is.null(resp_tag))
    matches <- matches & (norm(pt$resp) == norm(resp_tag) | pt$resp == "")
  any(matches)
}

n_pass <- 0L; n_fail <- 0L

check <- function(label, condition, detail = "") {
  if (isTRUE(condition)) {
    cat(sprintf("  PASS  %s\n", label)); n_pass <<- n_pass + 1L
  } else {
    cat(sprintf("  FAIL  %s%s\n", label,
                if (nchar(detail) > 0) paste0("  [", detail, "]") else ""))
    n_fail <<- n_fail + 1L
  }
}

load_fit <- function(path) {
  if (!file.exists(path)) {
    cat(sprintf("  MISSING  %s\n", basename(path)))
    n_fail <<- n_fail + 1L; return(NULL)
  }
  readRDS(path)
}

check_winner_csv <- function(path, expected_num) {
  if (!file.exists(path)) {
    cat(sprintf("  MISSING winner CSV  %s\n", basename(path)))
    n_fail <<- n_fail + 1L; return(FALSE)
  }
  w <- read.csv(path)
  check(paste0("winner_number == ", expected_num, " in ", basename(path)),
        as.character(w$winner_number[1]) == as.character(expected_num))
  TRUE
}

section_totals <- list()

run_section <- function(sec_label, specs, model_dir, sel_dir,
                        pfx_fun, rds_suffix_fun, winner_suffix,
                        struct_mean_resp, struct_delta_resp,
                        is_og = FALSE) {
  cat(sprintf("--- %s ---\n\n", sec_label))
  n_p <- 0L; n_f <- 0L

  for (tx in names(specs)) {
    sp  <- specs[[tx]]
    pfx <- pfx_fun(tx, sp)
    cat(sprintf("[%s]\n", pfx))

    rds <- file.path(model_dir, paste0(pfx, ".rds"))
    fit <- load_fit(rds)
    if (is.null(fit)) { cat("\n"); n_f <- n_f + 1L; next }

    # family checks
    af <- fit_family_name(fit, "abundance")
    check(paste0(pfx, " abun family = ",   sp$abun_fam),
          !is.na(af) && af == sp$abun_fam, sprintf("got '%s'", af))

    rf <- fit_family_name(fit, sp$rich_resp)
    check(paste0(pfx, " rich family = ",   sp$rich_fam),
          !is.na(rf) && rf == sp$rich_fam, sprintf("got '%s'", rf))

    # shape priors
    if (!is.null(sp$abun_shape))
      check(paste0(pfx, " abun shape = ", sp$abun_shape),
            check_prior_present(fit, sp$abun_shape, "shape", "abundance"),
            "prior not found")

    if (!is.null(sp[["rich_shape"]]) && !is.null(sp$rich_shape))
      check(paste0(pfx, " rich shape = ", sp$rich_shape),
            check_prior_present(fit, sp$rich_shape, "shape", sp$rich_resp),
            "prior not found")

    # structural sigma priors
    if (!is_og) {
      # RegTime models: structural submodels have sigma
      check(paste0(pfx, " struct sigma ", struct_mean_resp,  " = exponential(1)"),
            check_prior_present(fit, "exponential(1)", "sigma", struct_mean_resp),
            "prior not found")
      check(paste0(pfx, " struct sigma ", struct_delta_resp, " = exponential(1)"),
            check_prior_present(fit, "exponential(1)", "sigma", struct_delta_resp),
            "prior not found")
    } else {
      # OG: intercept-only structural submodels — sigma still present
      check(paste0(pfx, " struct sigma ", struct_mean_resp,  " = exponential(1)"),
            check_prior_present(fit, "exponential(1)", "sigma", struct_mean_resp),
            "prior not found")
      check(paste0(pfx, " struct sigma ", struct_delta_resp, " = exponential(1)"),
            check_prior_present(fit, "exponential(1)", "sigma", struct_delta_resp),
            "prior not found")
    }

    # richness sigma for Gaussian (Section A only)
    if (sp$rich_fam == "gaussian")
      check(paste0(pfx, " rich sigma = exponential(3)"),
            check_prior_present(fit, "exponential(3)", "sigma", sp$rich_resp),
            "prior not found")

    # winner CSV
    # Strip trailing _<winner> to get base name, then append _stage1_winner.csv
    base <- sub(paste0("_", sp$winner, "$"), "", pfx)
    wcsv <- file.path(sel_dir, paste0(base, "_stage1_winner.csv"))
    check_winner_csv(wcsv, sp$winner)

    # update local counts
    n_p <- n_p + n_pass; n_f <- n_f + n_fail
    n_pass <<- 0L; n_fail <<- 0L

    cat("\n")
  }

  cat(sprintf("%s: %d PASS  %d FAIL\n\n", sec_label, n_p, n_f))
  section_totals[[sec_label]] <<- c(pass = n_p, fail = n_f)
  n_pass <<- 0L; n_fail <<- 0L
}

models_dir <- here("Output/Models_06")
sel_dir    <- here("Output/model_selection_06")


# ================================================================== #
# rec_combined  Section A  rr_rich_mn                                #
# ================================================================== #

spec_rec_A <- list(
  ants     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.0870)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8333)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="3"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.9091)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="1"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.6667)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.5385)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.6452)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.8182)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 2.2222)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  g_mmls   = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 4.0000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.5000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.2222)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  noc_insc = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.3571)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2")
)

run_section("rec_combined Section A (rr_rich_mn)", spec_rec_A,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_rec_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "RecMeanIndex1",
  struct_delta_resp= "RecDeltaIndex1")


# ================================================================== #
# rec_combined  Section B  raw_rich                                  #
# ================================================================== #

spec_rec_B <- list(
  ants     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.0870)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.0870)",
                  rich_resp="rawrich", winner="2"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8333)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.5556)",
                  rich_resp="rawrich", winner="2"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.9091)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1493)",
                  rich_resp="rawrich", winner="1"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.6667)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1667)",
                  rich_resp="rawrich", winner="2"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.5385)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.2667)",
                  rich_resp="rawrich", winner="2"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.6452)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.8182)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.4167)",
                  rich_resp="rawrich", winner="2"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 2.2222)",
                  rich_fam="zero_inflated_poisson",     rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  g_mmls   = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 4.0000)",
                  rich_fam="zero_inflated_poisson",     rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.5000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.8696)",
                  rich_resp="rawrich", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.2222)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.9091)",
                  rich_resp="rawrich", winner="2"),
  noc_insc = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.3571)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.4348)",
                  rich_resp="rawrich", winner="2"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.4348)",
                  rich_resp="rawrich", winner="2")
)

run_section("rec_combined Section B (raw_rich)", spec_rec_B,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_rec_rr_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "RecMeanIndex1",
  struct_delta_resp= "RecDeltaIndex1")


# ================================================================== #
# rec_pasture  Section A  rr_rich_mn                                 #
# ================================================================== #

spec_recP_A <- list(
  ants     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.1600)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8696)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.6250)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 3.3333)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.0526)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.3333)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.5000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 1.8182)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  g_mmls   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.0000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.8571)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.0000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  noc_insc = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.4082)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.8182)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4")
)

run_section("rec_pasture Section A (rr_rich_mn)", spec_recP_A,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_recP_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "RecPMeanIndex1",
  struct_delta_resp= "RecPDeltaIndex1")


# ================================================================== #
# rec_pasture  Section B  raw_rich                                   #
# ================================================================== #

spec_recP_B <- list(
  ants     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.1600)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1600)",
                  rich_resp="rawrich", winner="2"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8696)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.3571)",
                  rich_resp="rawrich", winner="4"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.6250)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1905)",
                  rich_resp="rawrich", winner="2"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 3.3333)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.5882)",
                  rich_resp="rawrich", winner="2"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.0526)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.2381)",
                  rich_resp="rawrich", winner="2"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.3333)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.5000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.6667)",
                  rich_resp="rawrich", winner="2"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 1.8182)",
                  rich_fam="zero_inflated_poisson",     rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  g_mmls   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.0000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 1.5385)",
                  rich_resp="rawrich", winner="2"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.8571)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.4651)",
                  rich_resp="rawrich", winner="1"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.0000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.5882)",
                  rich_resp="rawrich", winner="2"),
  noc_insc = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.4082)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.5556)",
                  rich_resp="rawrich", winner="2"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.8182)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 1.0526)",
                  rich_resp="rawrich", winner="4")
)

run_section("rec_pasture Section B (raw_rich)", spec_recP_B,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_recP_rr_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "RecPMeanIndex1",
  struct_delta_resp= "RecPDeltaIndex1")


# ================================================================== #
# rec_cacao  Section A  rr_rich_mn                                   #
# ================================================================== #

spec_recC_A <- list(
  ants     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.0277)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.7692)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="1"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.2500)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="1"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.9524)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.6667)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.1802)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.9524)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 2.5000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  g_mmls   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 4.0000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.5000)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.2222)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  noc_insc = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.3279)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.2632)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="2")
)

run_section("rec_cacao Section A (rr_rich_mn)", spec_recC_A,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_recC_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "RecCMeanIndex1",
  struct_delta_resp= "RecCDeltaIndex1")


# ================================================================== #
# rec_cacao  Section B  raw_rich                                     #
# ================================================================== #

spec_recC_B <- list(
  ants     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.0277)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.0277)",
                  rich_resp="rawrich", winner="3"),   # *** DECISIVE M3 ***
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.7692)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.8333)",
                  rich_resp="rawrich", winner="1"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.2500)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1227)",
                  rich_resp="rawrich", winner="2"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.9524)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.6667)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.3030)",
                  rich_resp="rawrich", winner="2"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.1802)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="2"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.9524)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.2667)",
                  rich_resp="rawrich", winner="2"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 2.5000)",
                  rich_fam="zero_inflated_poisson",     rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  g_mmls   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 4.0000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.0556)",
                  rich_resp="rawrich", winner="2"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.5000)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 1.2500)",
                  rich_resp="rawrich", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 2.2222)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 1.3333)",
                  rich_resp="rawrich", winner="4"),
  noc_insc = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.3279)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.3125)",
                  rich_resp="rawrich", winner="4"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.2632)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.0725)",
                  rich_resp="rawrich", winner="2")
)

run_section("rec_cacao Section B (raw_rich)", spec_recC_B,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_recC_rr_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "RecCMeanIndex1",
  struct_delta_resp= "RecCDeltaIndex1")


# ================================================================== #
# og  Section A  rr_rich_mn  (M4 only by design)                    #
# ================================================================== #

spec_og_A <- list(
  ants     = list(abun_fam="poisson",                   abun_shape=NULL,
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8696)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.2985)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.1111)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.6667)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.0308)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.5385)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 0.0806)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  g_mmls   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.4286)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.5263)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.4444)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  noc_insc = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.6250)",
                  rich_fam="gaussian",                  rich_resp="rrrichmn", winner="4")
)

run_section("og Section A (rr_rich_mn, M4-only)", spec_og_A,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_og_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "OGMeanIndex1",
  struct_delta_resp= "OGDeltaIndex1",
  is_og            = TRUE)


# ================================================================== #
# og  Section B  raw_rich  (M4 only by design)                      #
# ================================================================== #

spec_og_B <- list(
  ants     = list(abun_fam="poisson",                   abun_shape=NULL,
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  bats     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.8696)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  bact     = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.4000)",
                  rich_resp="rawrich", winner="4"),
  bees     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.2985)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.0127)",
                  rich_resp="rawrich", winner="4"),
  dbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.1111)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  sbtl     = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.6667)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.2469)",
                  rich_resp="rawrich", winner="4"),
  frogs    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.0308)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  f_birds  = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.5385)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.5128)",
                  rich_resp="rawrich", winner="4"),
  g_birds  = list(abun_fam="zero_inflated_negbinomial", abun_shape="gamma(2, 0.0806)",
                  rich_fam="zero_inflated_poisson",     rich_shape=NULL,
                  rich_resp="rawrich", winner="4"),
  g_mmls   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 1.4286)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.3279)",
                  rich_resp="rawrich", winner="4"),
  ll_art   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.5263)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.3636)",
                  rich_resp="rawrich", winner="4"),
  moths    = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.4444)",
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1183)",
                  rich_resp="rawrich", winner="4"),
  noc_insc = list(abun_fam="lognormal",                 abun_shape=NULL,
                  rich_fam="negbinomial",               rich_shape="gamma(2, 0.1170)",
                  rich_resp="rawrich", winner="4"),
  sdlngs   = list(abun_fam="negbinomial",               abun_shape="gamma(2, 0.6250)",
                  rich_fam="poisson",                   rich_shape=NULL,
                  rich_resp="rawrich", winner="4")
)

run_section("og Section B (raw_rich, M4-only)", spec_og_B,
  models_dir, sel_dir,
  pfx_fun          = function(tx, sp) paste0(tx, "_og_rr_", sp$winner),
  rds_suffix_fun   = NULL,
  winner_suffix    = NULL,
  struct_mean_resp = "OGMeanIndex1",
  struct_delta_resp= "OGDeltaIndex1",
  is_og            = TRUE)


# ================================================================== #
# Final summary                                                      #
# ================================================================== #
cat("================================================================\n")
total_pass <- sum(sapply(section_totals, `[[`, "pass"))
total_fail <- sum(sapply(section_totals, `[[`, "fail"))
cat(sprintf("TOTAL  PASS: %d   FAIL: %d\n", total_pass, total_fail))
if (total_fail == 0L) {
  cat("All checks passed — step-06 consolidated scripts faithful to saved models.\n")
} else {
  cat("MISMATCHES DETECTED — review FAIL lines above.\n")
}
cat("================================================================\n")
