##########################################################################
## VVH pipeline -- Step 2 (ants + trmt): functional-form retesting
##
## ants: no longer the data-bug placeholder -- recomputed from the
## dead-wood emergence subset (abundance != raw_rich now). Family
## SETTLED (not retested, precedent from other taxa): negbinomial
## abundance, Poisson richness.
##
## trmt: new 14th taxon, same dead-wood emergence structure as ants.
## Family SETTLED: zero_inflated_negbinomial abundance, zero_inflated_
## poisson richness (confirmed via LOO, elpd_diff -14.8 vs hurdle_poisson).
## Mediator form SETTLED: log(abundance+1) (confirmed via LOO, elpd_diff
## -7.98 vs linear, -4.8 vs quadratic).
##
## NOT settled, tested fresh here: whether mean_vvh, delta_vvh, R_RegTime
## need a transformed (log/quadratic) functional form as PREDICTORS in
## the abundance/richness equations for ants and trmt -- this is
## taxon-specific and neither taxon has been tested under any framework.
## ants' abundance-mediator form (log vs linear in richness eqn) is also
## untested (unlike trmt, where it was already settled) -- tested here.
##
## VVH-mean/VVH-delta EQUATIONS (mean_vvh ~ log(R_RegTime), delta_vvh ~
## R_RegTime) are shared plot-level relationships already established
## once for all taxa in the original Step 2 -- NOT retested per-taxon,
## same bf_mean/bf_delta reused for ants/trmt as for the other 12.
##########################################################################

library(here)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(brms)
library(loo)
library(tibble)

set.seed(1)

# ---- Load data -------------------------------------------------------------

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))

global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))
exp_data <- exp_data %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data[c("ants", "trmt")], c("ants", "trmt"))

data_rec_long <- bind_rows(data_rec) %>%
  mutate(log_abund = log1p(abundance), log_rich = log1p(raw_rich))

cat("=== N plots, ants / trmt (Recovery-only VVH) ===\n")
print(map_dfr(names(data_rec), ~ tibble(taxon = .x, n_plots = nrow(data_rec[[.x]]))))

cat("\n=== Descriptive check (family already settled, informational only) ===\n")
print(as.data.frame(data_rec_long %>% group_by(group) %>%
  summarise(mean_abund = mean(abundance), var_abund = var(abundance), ratio_abund = var_abund/mean_abund,
            pct_zero_abund = mean(abundance == 0),
            mean_rich = mean(raw_rich), var_rich = var(raw_rich), ratio_rich = var_rich/mean_rich,
            pct_zero_rich = mean(raw_rich == 0))))

# ---- Visual screen ---------------------------------------------------------

plot_relationship <- function(data, response, predictor) {
  ggplot(data, aes(x = .data[[predictor]], y = .data[[response]])) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_smooth(method = "loess", se = TRUE, span = 1.5, linewidth = 0.6) +
    facet_wrap(~ group, scales = "free") +
    labs(title = paste(response, "~", predictor)) +
    theme_classic(base_size = 10)
}

dir.create(here("Output/VVH/Step2c_results/screening"), showWarnings = FALSE, recursive = TRUE)

for (resp in c("log_abund", "log_rich")) {
  for (pred in c("R_RegTime", "mean_vvh", "delta_vvh")) {
    ggsave(here(paste0("Output/VVH/Step2c_results/screening/", resp, "_vs_", pred, ".png")),
           plot_relationship(data_rec_long, resp, pred), width = 8, height = 5, dpi = 150)
  }
}
ggsave(here("Output/VVH/Step2c_results/screening/log_rich_vs_log_abund.png"),
       plot_relationship(data_rec_long, "log_rich", "log_abund"), width = 8, height = 5, dpi = 150)

cat("\nScreening plots written to Output/VVH/Step2c_results/screening/. Review before formal LOO tests.\n")

#############################################################################
## FORMAL TESTING BATTERY
##
## Candidates from the visual screen:
## - trmt abundance ~ R_RegTime: clear hump shape -> quadratic candidate
## - trmt richness ~ R_RegTime: clear hump shape (mirrors abundance) -> quadratic
## - ants abundance-mediator (log vs linear) in richness equation: log_rich
##   vs log_abund shows a clean saturating curve, same pattern seen in
##   most other taxa -> worth testing (unlike trmt, this was NOT settled).
## Everything else screened flat or too sparse (delta_vvh has few points
## beyond ~0.1-0.2 for both taxa) to support a credible curvature test.
#############################################################################

rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

ckpt_dir <- here("Output/VVH/Step2c_results/checkpoints")
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)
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
safe_add_loo <- function(fit, ...) {
  tryCatch(add_criterion(fit, "loo", ...), error = function(e) {
    message("add_criterion LOO FAILED: ", conditionMessage(e))
    NULL
  })
}

test_transformation <- function(taxon_name, response_var, explanatory_var,
                                transform_type = c("quadratic", "log"),
                                base_predictors, family_choice, adapt_delta_val = 0.95) {
  transform_type <- match.arg(transform_type)
  taxon_data <- data_rec[[taxon_name]]
  form_linear <- as.formula(paste(response_var, "~", paste(base_predictors, collapse = " + ")))

  if (transform_type == "quadratic") {
    predictors_alt <- c(base_predictors, paste0("I(scale(", explanatory_var, ")^2)"))
  } else {
    log_var_name <- paste0("log_", explanatory_var)
    taxon_data[[log_var_name]] <- log(taxon_data[[explanatory_var]] + 1)
    predictors_alt <- c(setdiff(base_predictors, paste0("scale(", explanatory_var, ")")),
                        paste0("scale(", log_var_name, ")"))
  }
  form_alt <- as.formula(paste(response_var, "~", paste(predictors_alt, collapse = " + ")))

  fit_linear <- safe_brm(bf(form_linear, family = family_choice), data = taxon_data, cores = 4, chains = 4,
                         control = list(adapt_delta = adapt_delta_val), save_pars = save_pars(all = TRUE),
                         refresh = 0, silent = 2)
  fit_alt    <- safe_brm(bf(form_alt, family = family_choice), data = taxon_data, cores = 4, chains = 4,
                         control = list(adapt_delta = adapt_delta_val), save_pars = save_pars(all = TRUE),
                         refresh = 0, silent = 2)
  if (is.null(fit_linear) || is.null(fit_alt)) {
    return(tibble(taxon = taxon_name, response = response_var, explanatory = explanatory_var,
                   transform = transform_type, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  fit_linear <- safe_add_loo(fit_linear, moment_match = TRUE)
  fit_alt    <- safe_add_loo(fit_alt,    moment_match = TRUE)
  if (is.null(fit_linear) || is.null(fit_alt)) {
    return(tibble(taxon = taxon_name, response = response_var, explanatory = explanatory_var,
                   transform = transform_type, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  tryCatch({
    comp <- loo_compare(fit_linear, fit_alt)
    tibble(taxon = taxon_name, response = response_var, explanatory = explanatory_var, transform = transform_type,
           best = if_else(grepl("fit_alt", rownames(comp)[1]), transform_type, "linear"),
           elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
           ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
           decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"])
  }, error = function(e) {
    message("test_transformation compare FAILED for ", taxon_name, "/", response_var, "/", explanatory_var, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, response = response_var, explanatory = explanatory_var,
           transform = transform_type, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA)
  })
}

# settled families
fam_trmt_abund <- zero_inflated_negbinomial()
fam_trmt_rich  <- zero_inflated_poisson()
fam_ants_rich  <- poisson()

base_vec_abund <- c("scale(R_RegTime)", "scale(mean_vvh)", "scale(delta_vvh)")

# ---- trmt: R_RegTime quadratic, abundance equation -------------------------
trmt_abund_regtime <- checkpoint(ckpt_path("trmt", "abund", "regtime"),
  test_transformation("trmt", "abundance", "R_RegTime", "quadratic", base_vec_abund, fam_trmt_abund))
cat("\n=== trmt: R_RegTime functional form (abundance equation) ===\n")
print(as.data.frame(trmt_abund_regtime))

# ---- trmt: R_RegTime quadratic, richness equation (mediator = SETTLED log) -
base_vec_rich_trmt <- c("scale(R_RegTime)", "scale(mean_vvh)", "scale(delta_vvh)", "scale(log(abundance + 1))")
trmt_rich_regtime <- checkpoint(ckpt_path("trmt", "rich", "regtime"),
  test_transformation("trmt", "raw_rich", "R_RegTime", "quadratic", base_vec_rich_trmt, fam_trmt_rich))
cat("\n=== trmt: R_RegTime functional form (richness equation) ===\n")
print(as.data.frame(trmt_rich_regtime))

# ---- ants: abundance-mediator functional form (log vs linear), untested ----
check_mediator_form_simple <- function(taxon_name, family_choice) {
  taxon_data <- data_rec[[taxon_name]]
  base_no_med <- "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh)"
  form_lin <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(abundance)"))
  form_log <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(log(abundance + 1))"))

  fit_lin <- safe_brm(bf(form_lin, family = family_choice), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  fit_log <- safe_brm(bf(form_log, family = family_choice), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  fit_lin <- safe_add_loo(fit_lin, moment_match = TRUE)
  fit_log <- safe_add_loo(fit_log, moment_match = TRUE)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  tryCatch({
    comp <- loo_compare(fit_lin, fit_log)
    tibble(taxon = taxon_name, best = if_else(grepl("fit_log", rownames(comp)[1]), "log", "linear"),
           elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
           ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
           decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"])
  }, error = function(e) {
    message("mediator compare FAILED for ", taxon_name, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA)
  })
}

ants_mediator <- checkpoint(ckpt_path("ants", "mediator"),
  check_mediator_form_simple("ants", fam_ants_rich))
cat("\n=== ants: abundance-mediator functional form (richness equation) ===\n")
print(as.data.frame(ants_mediator))

cat("\n\n#####################################################\n")
cat("STEP 2c COMPLETE (ants + trmt functional-form retesting)\n")
cat("#####################################################\n")
