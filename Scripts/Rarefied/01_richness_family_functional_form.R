##########################################################################
## Rarefied-richness robustness rerun -- Step 1: family + functional-form
## retesting for the richness equation (rr_rich_mn)
##########################################################################

library(here)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical construction to current 05B/07B) ---------------------

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

resp_data$noc_insc <- resp_data$noc_insc %>%
  mutate(across(c(abundance, raw_rich, rr_rich_mn, rr_rich_sd),
                ~ if_else(plot %in% c("CR09", "PR29"), NA_real_, .)))

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(pca_ind_rec %>% select(-R_RegTime), by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime,
           MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
              by = "Plot_ID") %>%
    filter(!is.na(MeanIndex1))
}, resp_data, names(resp_data))

data_rec$noc_insc <- data_rec$noc_insc %>% filter(!is.na(abundance))

# ---- Checkpointing / helpers -----------------------------------------------

out_dir  <- here("Output/Rarefied/Step1_results")
ckpt_dir <- here("Output/Rarefied/Step1_results/checkpoints")
ckpt_path <- function(...) file.path(ckpt_dir, paste0(paste(..., sep = "_"), ".rds"))

checkpoint <- function(path, expr) {
  if (file.exists(path)) {
    message("Checkpoint found, loading: ", path)
    return(readRDS(path))
  }
  result <- expr
  saveRDS(result, path)
  result
}

safe_brm <- function(...) {
  tryCatch(brm(...), error = function(e) { message("FIT FAILED: ", conditionMessage(e)); NULL })
}
# cores = 1 (checked: not a parallel-dispatch race -- cores = 1 reproduces
# the exact same failures as cores = 4, just with a cleaner error).
# moment_match = TRUE's refit genuinely produces NA log-likelihoods for a
# recurring subset of taxa/models (skew_normal/gaussian fits with many
# duplicate/near-zero rr_rich_mn values are prone to near-singular sigma
# draws whose importance-ratio refit blows up to NaN). Falls back to plain
# PSIS-LOO (no moment matching) when the moment-matched refit fails, so a
# comparison is still possible -- flagged via the loo_fallback attribute so
# callers can note reduced pareto-k reliability rather than silently trusting it.
safe_add_loo <- function(fit, ...) {
  result <- tryCatch(add_criterion(fit, "loo", ..., cores = 1), error = function(e) {
    message("add_criterion LOO (moment-matched) FAILED: ", conditionMessage(e))
    NULL
  })
  if (is.null(result)) {
    message("Retrying with plain PSIS-LOO (no moment matching) as fallback...")
    result <- tryCatch(add_criterion(fit, "loo", cores = 1), error = function(e) {
      message("add_criterion LOO (plain, fallback) FAILED too: ", conditionMessage(e))
      NULL
    })
    if (!is.null(result)) attr(result, "loo_fallback") <- TRUE
  }
  result
}

fam_fun <- function(name) switch(name,
  gaussian = gaussian(), lognormal = lognormal(),
  Gamma = Gamma(link = "log"), skew_normal = skew_normal())

##############################################################################
## PART 1: RICHNESS FAMILY SCREENING + TESTING (rr_rich_mn is continuous --
## only continuous families are candidates: gaussian, lognormal, Gamma,
## skew_normal. lognormal/Gamma are inapplicable at exact zero, so only
## taxa with zero-free rr_rich_mn get all 4 candidates; the other taxa
## (including the zero-heavy ants/g_birds/trmt, flagged low-confidence in
## STATUS_TABLE.md) get gaussian/skew_normal only -- uniform scoping, no
## hurdle-family variant, per user's explicit choice.
##############################################################################

screening_dir <- file.path(out_dir, "screening")
dir.create(screening_dir, recursive = TRUE, showWarnings = FALSE)

plot_relationship <- function(xvar, xlab) {
  df <- map_dfr(names(data_rec), function(tx) {
    d <- data_rec[[tx]]
    tibble(taxon = tx, x = d[[xvar]], y = d[["rr_rich_mn"]])
  })
  p <- ggplot(df, aes(x = x, y = y)) +
    geom_point(alpha = 0.5) +
    geom_smooth(method = "loess", se = TRUE) +
    facet_wrap(~taxon, scales = "free") +
    labs(x = xlab, y = "rr_rich_mn") +
    theme_bw()
  ggsave(file.path(screening_dir, paste0("rrrichmn_vs_", gsub("[^a-zA-Z0-9]", "", xvar), ".png")),
         p, width = 12, height = 9)
}

plot_relationship("R_RegTime", "R_RegTime")
plot_relationship("MeanIndex1", "MeanIndex1")
plot_relationship("DeltaIndex1", "DeltaIndex1")
for (tx in names(data_rec)) data_rec[[tx]]$log_abund <- log(data_rec[[tx]]$abundance + 1)
plot_relationship("log_abund", "log(abundance + 1)")

zero_free_taxa <- c("bats", "bees", "frogs", "ll_art", "noc_insc")
all_taxa <- names(data_rec)
family_candidates <- setNames(
  lapply(all_taxa, function(tx) if (tx %in% zero_free_taxa)
    c("gaussian", "lognormal", "Gamma", "skew_normal") else c("gaussian", "skew_normal")),
  all_taxa
)

richness_base_formula <- rr_rich_mn ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) + scale(abundance)

run_family_test <- function(taxon_name) {
  taxon_data <- data_rec[[taxon_name]]
  cand_names <- family_candidates[[taxon_name]]
  fits <- setNames(lapply(cand_names, function(fam_name) {
    checkpoint(ckpt_path("family", taxon_name, fam_name),
               safe_add_loo(
                 safe_brm(bf(richness_base_formula, family = fam_fun(fam_name)),
                          data = taxon_data, cores = 4, chains = 4,
                          control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE),
                          refresh = 0, silent = 2),
                 moment_match = TRUE))
  }), cand_names)
  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (length(fits) < 2) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA,
                   ratio = NA, decisive = NA, n_candidates_fit = length(fits)))
  }
  comp <- do.call(loo_compare, c(unname(fits), list(model_names = names(fits))))
  tibble(taxon = taxon_name, best = rownames(comp)[1],
         elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
         ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
         decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
         n_candidates_fit = length(fits))
}

family_results <- checkpoint(file.path(ckpt_dir, "family_results_table.rds"),
                              map_dfr(all_taxa, run_family_test))
cat("\n=== Richness family test results (all 14 taxa) ===\n")
print(as.data.frame(family_results))
saveRDS(family_results, file.path(out_dir, "family_results.rds"))

# Final family per taxon: winner if decisive, else fall back to the simpler
# gaussian (matches this pipeline's established "if non-decisive, keep
# simpler" convention).
rich_family <- setNames(
  ifelse(coalesce(family_results$decisive, FALSE), family_results$best, "gaussian"),
  family_results$taxon
)
cat("\n=== Final richness family per taxon ===\n")
print(rich_family)

##############################################################################
## PART 2: FUNCTIONAL FORM (R_RegTime, MeanIndex1) and PART 3: MEDIATOR FORM
## Candidates chosen from the visual screen (Output/Rarefied/Step1_results/
## screening/) -- not exhaustive, matching this pipeline's established
## convention of testing only visually-credible candidates given historical
## precedent that most curvature does not survive the 2*se_diff threshold.
## DeltaIndex1 screened flat/noisy for every taxon -- no formal test
## triggered, stays linear by default.
##############################################################################

test_transformation <- function(taxon_name, explanatory_var, transform_type = c("quadratic", "log"),
                                base_predictors, adapt_delta_val = 0.95) {
  transform_type <- match.arg(transform_type)
  taxon_data <- data_rec[[taxon_name]]
  fam <- fam_fun(rich_family[[taxon_name]])
  form_linear <- as.formula(paste("rr_rich_mn ~", paste(base_predictors, collapse = " + ")))

  if (transform_type == "quadratic") {
    predictors_alt <- c(base_predictors, paste0("I(", explanatory_var, "^2)"))
  } else {
    log_var_name <- paste0("log_", gsub("[^a-zA-Z0-9]", "", explanatory_var))
    raw_var <- sub("^scale\\((.*)\\)$", "\\1", explanatory_var)
    taxon_data[[log_var_name]] <- log(taxon_data[[raw_var]] + 1)
    predictors_alt <- c(setdiff(base_predictors, explanatory_var), paste0("scale(", log_var_name, ")"))
  }
  form_alt <- as.formula(paste("rr_rich_mn ~", paste(predictors_alt, collapse = " + ")))

  fit_linear <- safe_brm(bf(form_linear, family = fam), data = taxon_data, cores = 4, chains = 4,
                         control = list(adapt_delta = adapt_delta_val), save_pars = save_pars(all = TRUE),
                         refresh = 0, silent = 2)
  fit_alt    <- safe_brm(bf(form_alt, family = fam), data = taxon_data, cores = 4, chains = 4,
                         control = list(adapt_delta = adapt_delta_val), save_pars = save_pars(all = TRUE),
                         refresh = 0, silent = 2)
  if (is.null(fit_linear) || is.null(fit_alt)) {
    return(tibble(taxon = taxon_name, explanatory = explanatory_var, transform = transform_type,
                   best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, loo_fallback = NA))
  }
  fit_linear <- safe_add_loo(fit_linear, moment_match = TRUE)
  fit_alt    <- safe_add_loo(fit_alt,    moment_match = TRUE)
  if (is.null(fit_linear) || is.null(fit_alt)) {
    return(tibble(taxon = taxon_name, explanatory = explanatory_var, transform = transform_type,
                   best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, loo_fallback = NA))
  }
  used_fallback <- isTRUE(attr(fit_linear, "loo_fallback")) ||
    isTRUE(attr(fit_alt, "loo_fallback"))
  tryCatch({
    comp <- do.call(loo_compare, list(fit_linear, fit_alt, model_names = c("linear", transform_type)))
    tibble(taxon = taxon_name, explanatory = explanatory_var, transform = transform_type,
           best = rownames(comp)[1],
           elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
           ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
           decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
           loo_fallback = used_fallback)
  }, error = function(e) {
    message("compare FAILED for ", taxon_name, "/", explanatory_var, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, explanatory = explanatory_var, transform = transform_type,
           best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, loo_fallback = used_fallback)
  })
}

base_vec <- c("scale(R_RegTime)", "scale(MeanIndex1)", "scale(DeltaIndex1)", "scale(log(abundance + 1))")

# ---- R_RegTime quadratic candidates (visual hump/dip: f_birds, moths,
# ll_art, sdlngs, trmt) -------------------------------------------------------
regtime_quad_taxa <- c("f_birds", "moths", "ll_art", "sdlngs", "trmt")
regtime_results <- map_dfr(regtime_quad_taxa, function(tx) {
  checkpoint(ckpt_path("form", tx, "regtime_quad"),
             test_transformation(tx, "scale(R_RegTime)", "quadratic", base_vec))
})
cat("\n=== R_RegTime functional form (richness equation) ===\n")
print(as.data.frame(regtime_results))
saveRDS(regtime_results, file.path(out_dir, "regtime_form_results.rds"))

# ---- MeanIndex1 candidates (f_birds, sdlngs: both quadratic -- MeanIndex1 is
# a signed PCA score, so a literal log(x+1) transform is invalid whenever
# x <= -1 (true for 9/45 f_birds rows); quadratic captures the same
# saturating-curvature hypothesis without requiring positivity) ---------
meanindex_results <- bind_rows(
  checkpoint(ckpt_path("form", "f_birds", "mean_quad"),
             test_transformation("f_birds", "scale(MeanIndex1)", "quadratic", base_vec)),
  checkpoint(ckpt_path("form", "sdlngs", "mean_quad"),
             test_transformation("sdlngs", "scale(MeanIndex1)", "quadratic", base_vec))
)
cat("\n=== MeanIndex1 functional form (richness equation) ===\n")
print(as.data.frame(meanindex_results))
saveRDS(meanindex_results, file.path(out_dir, "meanindex_form_results.rds"))

##############################################################################
## PART 3: MEDIATOR FORM (abundance -> richness)
## Screen showed a much stronger/more widespread pattern than R_RegTime/
## MeanIndex1: clear HUMP shapes (rise then decline), not just saturating,
## for 9 of 14 taxa -- log(abundance+1) alone is not obviously sufficient
## here the way it often was for raw richness. Testing quadratic
## log(abundance+1) for the hump taxa; log vs linear (untransformed
## abundance) for the taxa that looked monotonic-saturating; no formal
## test for noc_insc (screen flat, default linear log-abundance).
##############################################################################

hump_taxa <- c("ants", "bats", "bees", "dbtl", "g_birds", "g_mmls", "ll_art", "sbtl", "trmt")
mediator_quad_results <- map_dfr(hump_taxa, function(tx) {
  checkpoint(ckpt_path("mediator", tx, "quad"),
             test_transformation(tx, "scale(log(abundance + 1))", "quadratic", base_vec))
})
cat("\n=== Mediator functional form: quadratic log(abundance+1) (hump-shaped taxa) ===\n")
print(as.data.frame(mediator_quad_results))
saveRDS(mediator_quad_results, file.path(out_dir, "mediator_quad_results.rds"))

# log(abundance+1) vs raw abundance, for the monotonic-saturating taxa
test_mediator_log_vs_linear <- function(taxon_name) {
  taxon_data <- data_rec[[taxon_name]]
  fam <- fam_fun(rich_family[[taxon_name]])
  base_no_med <- "scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1)"
  form_lin <- as.formula(paste("rr_rich_mn ~", base_no_med, "+ scale(abundance)"))
  form_log <- as.formula(paste("rr_rich_mn ~", base_no_med, "+ scale(log(abundance + 1))"))

  fit_lin <- safe_brm(bf(form_lin, family = fam), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  fit_log <- safe_brm(bf(form_log, family = fam), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, loo_fallback = NA))
  }
  fit_lin <- safe_add_loo(fit_lin, moment_match = TRUE)
  fit_log <- safe_add_loo(fit_log, moment_match = TRUE)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, loo_fallback = NA))
  }
  used_fallback <- isTRUE(attr(fit_lin, "loo_fallback")) || isTRUE(attr(fit_log, "loo_fallback"))
  tryCatch({
    comp <- do.call(loo_compare, list(fit_lin, fit_log, model_names = c("linear", "log")))
    tibble(taxon = taxon_name, best = rownames(comp)[1],
           elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
           ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
           decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
           loo_fallback = used_fallback)
  }, error = function(e) {
    message("mediator log-vs-linear compare FAILED for ", taxon_name, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, loo_fallback = used_fallback)
  })
}

saturating_taxa <- c("f_birds", "frogs", "moths", "sdlngs")
mediator_logvlin_results <- map_dfr(saturating_taxa, function(tx) {
  checkpoint(ckpt_path("mediator", tx, "logvlin"), test_mediator_log_vs_linear(tx))
})
cat("\n=== Mediator functional form: log vs linear abundance (saturating taxa) ===\n")
print(as.data.frame(mediator_logvlin_results))
saveRDS(mediator_logvlin_results, file.path(out_dir, "mediator_logvlin_results.rds"))

cat("\n\n#####################################################\n")
cat("STEP 1 (family + functional form + mediator) COMPLETE.\n")
cat("#####################################################\n")
