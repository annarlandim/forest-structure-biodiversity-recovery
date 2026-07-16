###############################################################################
## step07R_gate_sdlngs.R
## Restricted (confirmatory) SEM — gate cell: sdlngs | rec | Section B
##
## Stress-test cell: saturated M1 shows credible mean→raw_rich direct path
## (+0.39 [0.12, 0.77]). Tests whether removing that non-hypothesis path
## reallocates variance to the hypothesis paths (H1-upstream, H2, H3) or
## distorts the posterior.
##
## Restricted path structure (a priori hypothesized only):
##   richness  ~ R_RegTime_s + delta_s + abundance_s   (H3, H2, H1-downstream)
##   abundance ~ mean_s                                 (H1-upstream only)
##   mean_var  ~ R_RegTime_s                            (H4-mean)
##   delta_var ~ R_RegTime_s                            (H4-delta)
##
## Explicitly excluded vs saturated M1:
##   1. mean -> richness direct  (mean_s absent from rich submodel RHS)
##   2. delta -> abundance       (delta_s absent from abun submodel RHS)
##   3. abundance ~ R_RegTime_s  (R_RegTime_s absent from abun submodel RHS)
##
## Variable names from: 06_SEMs_rec_combined_final.R (dataset_code "rec")
## Family assignments from: 06_SEMs_rec_combined_final.R Section B
## Prior logic from: 06_sem_pipeline_rr.R
##
## GATE ONLY — prints outputs and halts. Do NOT loop.
###############################################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

## ── Print exclusions (on the record) ────────────────────────────────────────
cat("=== RESTRICTED MODEL — EXCLUDED PATHS (vs saturated M1) ===\n")
cat("  1. mean -> richness direct  : mean_s ABSENT from rich submodel RHS\n")
cat("  2. delta -> abundance       : delta_s ABSENT from abun submodel RHS\n")
cat("  3. abundance ~ R_RegTime_s  : R_RegTime_s ABSENT from abun submodel RHS\n")
cat("None of these three paths is proposed by H1-H4.\n\n")

## ── Output directories ───────────────────────────────────────────────────────
out_dir  <- here("Output/model_selection_07")
rest_dir <- here("Output/Models/restricted")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(rest_dir, showWarnings = FALSE, recursive = TRUE)

## ── Cell spec ────────────────────────────────────────────────────────────────
taxon_name   <- "sdlngs"
dataset_code <- "rec"
section      <- "B"    # raw_rich, per-taxon count family

## ── Variable names for dataset_code = "rec"
## Source: 06_SEMs_rec_combined_final.R data_rec construction +
##         06_sem_pipeline_rr.R vars switch("rec")
mean_var  <- "Rec_MeanIndex1"
delta_var <- "Rec_DeltaIndex1"
mean_s    <- "Rec_MeanIndex1_s"
delta_s   <- "Rec_DeltaIndex1_s"

strip_resp <- function(x) gsub("[^[:alnum:]]", "", x)
mean_resp  <- strip_resp(mean_var)    # "RecMeanIndex1"
delta_resp <- strip_resp(delta_var)   # "RecDeltaIndex1"
abun_resp  <- "abundance"
rich_resp  <- "rawrich"               # brms tag for raw_rich (Section B)

cat(sprintf("Cell: %s | %s | Section %s\n", taxon_name, dataset_code, section))
cat(sprintf("mean_var=%s  delta_var=%s\n", mean_var, delta_var))
cat(sprintf("mean_resp=%s  delta_resp=%s  abun_resp=%s  rich_resp=%s\n\n",
            mean_resp, delta_resp, abun_resp, rich_resp))

## ── Families
## Source: 06_SEMs_rec_combined_final.R
##   abun_families_A: sdlngs = negbinomial()  (no ZI zeros)
##   abun_shape_priors_A: sdlngs = "gamma(2, 0.8000)"  phi_all=2.5
##   rich_families_B: sdlngs = negbinomial()
##   rich_shape_priors_B: sdlngs = "gamma(2, 0.7641)"  phi=2.62 (from 15bc rerun)
abun_family      <- negbinomial()
abun_shape_prior <- "gamma(2, 0.8000)"
rich_family      <- negbinomial()
rich_shape_prior <- "gamma(2, 0.7641)"

abun_fam_name <- abun_family$family
rich_fam_name <- rich_family$family

cat(sprintf("Abundance family: %s  shape_prior: %s\n", abun_fam_name, abun_shape_prior))
cat(sprintf("Richness  family: %s  shape_prior: %s\n\n", rich_fam_name, rich_shape_prior))

## ── Data loading
## Source: 06_SEMs_rec_combined_final.R Section 0 (verbatim)
resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all_rt <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime   = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))

rec_treatments <- c("pasture regeneration early", "pasture regeneration late",
                    "cacao regeneration early",   "cacao regeneration late")

data_rec_raw <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data06, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
    left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
    filter(Treatment2 %in% rec_treatments)
}, resp_data, names(resp_data))

data_rec <- lapply(data_rec_raw, function(df) {
  df %>% mutate(
    R_RegTime_s       = scale(R_RegTime)[, 1],
    Rec_MeanIndex1_s  = scale(Rec_MeanIndex1)[, 1],
    Rec_DeltaIndex1_s = scale(Rec_DeltaIndex1)[, 1],
    abundance_s       = scale(abundance)[, 1]
  )
})

dat <- data_rec[[taxon_name]]
cat(sprintf("Data loaded: n=%d rows for %s\n\n", nrow(dat), taxon_name))

## ── Prior helpers — matching 06_sem_pipeline_rr.R exactly ───────────────────
ps <- function(dist, cls, resp = NULL) {
  args <- list(prior = dist, class = cls)
  if (!is.null(resp)) args[["resp"]] <- resp
  do.call(brms::prior_string, args)
}

struct_priors <- c(
  ps("normal(0, 1)",   "b",     mean_resp),
  ps("exponential(1)", "sigma", mean_resp),
  ps("normal(0, 1)",   "b",     delta_resp),
  ps("exponential(1)", "sigma", delta_resp)
)

abun_priors <- c(
  ps("normal(0, 1)",   "b",     abun_resp),
  ps(abun_shape_prior, "shape", abun_resp)
)

rich_priors <- c(
  ps("normal(0, 1)",   "b",     rich_resp),
  ps(rich_shape_prior, "shape", rich_resp)
)

all_priors <- c(struct_priors, abun_priors, rich_priors)

## ── bf() formulas ────────────────────────────────────────────────────────────
cat("=== RESTRICTED MODEL — bf() FORMULAS ===\n")

bf_mean  <- bf(as.formula(paste(mean_var,  "~ R_RegTime_s")), family = gaussian())
bf_delta <- bf(as.formula(paste(delta_var, "~ R_RegTime_s")), family = gaussian())
bf_abun  <- bf(abundance ~ Rec_MeanIndex1_s,                  family = abun_family)
bf_rich  <- bf(raw_rich  ~ R_RegTime_s + Rec_DeltaIndex1_s + abundance_s,
               family = rich_family)

cat("bf_mean  :"); print(bf_mean$formula)
cat("bf_delta :"); print(bf_delta$formula)
cat("bf_abun  :"); print(bf_abun$formula)
cat("bf_rich  :"); print(bf_rich$formula)
cat(sprintf("Families: mean=gaussian  delta=gaussian  abun=%s  rich=%s\n\n",
            abun_fam_name, rich_fam_name))

## ── Print full prior set ─────────────────────────────────────────────────────
cat("=== FULL PRIOR SET ===\n")
print(all_priors)
cat("\n")

## ── Fit restricted model ─────────────────────────────────────────────────────
rds_R <- here(paste0("Output/Models/restricted/",
                     taxon_name, "_", dataset_code, "_rr_R.rds"))

if (file.exists(rds_R)) {
  cat("Restricted model already on disk — loading:", basename(rds_R), "\n")
  fit_R <- readRDS(rds_R)
} else {
  cat("Fitting restricted model...\n")
  gc()
  fit_R <- brm(
    bf_mean + bf_delta + bf_abun + bf_rich + set_rescor(FALSE),
    data   = dat,
    prior  = all_priors,
    cores  = 2L, chains = 4L, iter = 2000L,
    seed   = 42L
  )
  saveRDS(fit_R, rds_R)
  cat("  -> saved", basename(rds_R), "\n")
}

## ── summary(fit_R) ───────────────────────────────────────────────────────────
cat("\n=== summary(fit_R) ===\n")
print(summary(fit_R))

## ── Load saturated M1 ────────────────────────────────────────────────────────
rds_sat <- here(paste0("Output/Models_06/",
                       taxon_name, "_", dataset_code, "_rr_1.rds"))
cat("\n=== Loading saturated M1 ===\n")
cat("Path:", rds_sat, "\n")
if (!file.exists(rds_sat)) stop("Saturated M1 not found: ", rds_sat)
fit_sat <- readRDS(rds_sat)
cat("Saturated model loaded.\n")

## ── LOO comparison ───────────────────────────────────────────────────────────
cat("\n=== LOO COMPARISON: restricted vs saturated M1 ===\n")
cat("Computing LOO for restricted model...\n")
fit_R   <- add_criterion(fit_R,   "loo", moment_match = TRUE)
cat("Computing LOO for saturated model...\n")
fit_sat <- add_criterion(fit_sat, "loo", moment_match = TRUE)

nobs_check <- c(nobs(fit_R), nobs(fit_sat))
cat("nobs check (must match):", paste(nobs_check, collapse = " "), "\n")
if (length(unique(nobs_check)) != 1L)
  warning("nobs MISMATCH between restricted and saturated models")

rest_nm <- paste0(taxon_name, "_", dataset_code, "_rr_R")
sat_nm  <- paste0(taxon_name, "_", dataset_code, "_rr_1")

loo_comp <- loo_compare(fit_R, fit_sat, model_names = c(rest_nm, sat_nm))
cat("\nloo_compare result:\n")
print(loo_comp)

## Compute saturated_better flag
lc_df      <- as.data.frame(loo_comp)
best_model <- rownames(lc_df)[1]
cat(sprintf("\nBest model by ELPD: %s\n", best_model))

if (best_model == sat_nm) {
  elpd_sat_vs_rest <- -lc_df[rest_nm, "elpd_diff"]
  se_sat_vs_rest   <-  lc_df[rest_nm, "se_diff"]
} else {
  elpd_sat_vs_rest <- lc_df[sat_nm, "elpd_diff"]
  se_sat_vs_rest   <- lc_df[sat_nm, "se_diff"]
}
saturated_better <- (elpd_sat_vs_rest > 2 * se_sat_vs_rest)

cat(sprintf("\nelpd(sat) - elpd(restricted) = %.2f  (se = %.2f)\n",
            elpd_sat_vs_rest, se_sat_vs_rest))
cat(sprintf("saturated_better (elpd_diff > 2*se_diff) = %s\n", saturated_better))
if (saturated_better) {
  cat("  >> Interpretation: excluded paths carry real predictive signal; restriction loses something.\n")
} else {
  cat("  >> Interpretation: restriction does not meaningfully hurt fit.\n")
}

## ── Variance-reallocation check ──────────────────────────────────────────────
## 2-row table comparing saturated vs restricted for:
##   (1) abundance -> raw_rich  (H1-downstream: b_rawrich_abundance_s)
##   (2) mean -> abundance      (H1-upstream:   b_abundance_RecMeanIndex1_s)
##
## If restriction reallocates mean->richness variance to mean->abundance->richness,
## we expect both to shift — abundance_s coef may increase, mean coef may increase.
cat("\n=== VARIANCE-REALLOCATION CHECK ===\n")
cat("Comparing saturated M1 vs restricted for H1 paths:\n\n")

draws_R   <- as_draws_df(fit_R)
draws_sat <- as_draws_df(fit_sat)

p_abun_rich_R   <- "b_rawrich_abundance_s"
p_abun_rich_sat <- "b_rawrich_abundance_s"
p_mean_abun_R   <- paste0("b_abundance_", mean_s)    # b_abundance_Rec_MeanIndex1_s
p_mean_abun_sat <- paste0("b_abundance_", mean_s)

## Compute summaries
summ_param <- function(draws_df, pname, label) {
  if (!pname %in% names(draws_df)) {
    cat(sprintf("  MISSING param: %s in %s\n", pname, label))
    return(data.frame(param=pname, model=label,
                      median=NA_real_, q2.5=NA_real_, q97.5=NA_real_))
  }
  x <- draws_df[[pname]]
  data.frame(param  = pname,
             model  = label,
             median = round(median(x), 3),
             q2.5   = round(quantile(x, 0.025), 3),
             q97.5  = round(quantile(x, 0.975), 3),
             stringsAsFactors = FALSE)
}

check_rows <- rbind(
  summ_param(draws_sat, p_abun_rich_sat, "saturated M1"),
  summ_param(draws_R,   p_abun_rich_R,   "restricted"),
  summ_param(draws_sat, p_mean_abun_sat, "saturated M1"),
  summ_param(draws_R,   p_mean_abun_R,   "restricted")
)
rownames(check_rows) <- NULL
print(check_rows, row.names = FALSE)

cat("\nNote: if mean→richness path was absorbing signal (collinear with H1 chain),\n")
cat("expect restricted b_rawrich_abundance_s to shift toward 0 or widen,\n")
cat("and b_abundance_Rec_MeanIndex1_s to increase (path freed from collinear competition).\n")
cat("If restricted H1 paths shift substantially, inspect the LOO flag.\n")

## ── Write LOO CSV ─────────────────────────────────────────────────────────────
loo_row <- data.frame(
  taxon                 = taxon_name,
  step                  = "06",
  subset                = dataset_code,
  section               = section,
  elpd_diff_sat_vs_rest = round(elpd_sat_vs_rest, 3),
  se_diff               = round(se_sat_vs_rest, 3),
  saturated_better      = saturated_better,
  stringsAsFactors = FALSE
)
loo_csv <- here("Output/model_selection_07/step07R_loo_vs_saturated_gate_sdlngs.csv")
write.csv(loo_row, loo_csv, row.names = FALSE)
cat("\nLOO comparison written to:", basename(loo_csv), "\n")

cat("\n=== GATE COMPLETE — sdlngs | rec | Section B ===\n")
cat("Awaiting approval before full loop.\n")
