##############################################################
## VVH pipeline -- Step 2: family & functional-form retesting ##
##############################################################

# Fresh retesting for the VVH-based pipeline (Recovery-only scope, n=45).
# Does not reuse family/functional-form conclusions from the PCA-based
# pipeline or the discarded SSCI attempt.
#
# Excludes "ants": abundance == raw_rich for every row (known data bug,
# unresolved/provisional) -- retested later once that's fixed.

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

# Global recovery-time rank (same convention as Step 1 / PCA pipeline)
global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))

exp_data <- exp_data %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")

# delta_vvh limiting-value fix (PA54, PA58) -- see Step 1 for justification;
# confirmed via raw subplot data that these are legitimate mean=0/var=0
# boundary cases of the delta formula, not missing measurements.
stopifnot(all(exp_data$Plot_ID[is.na(exp_data$delta_vvh) & exp_data$mean_vvh == 0] %in% c("PA54", "PA58")))
exp_data <- exp_data %>%
  mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

# ---- Build Recovery-only taxon data (excluding ants) ------------------------

resp_data_novvh <- resp_data[setdiff(names(resp_data), "ants")]

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%                       # drops PR35/CR15 (no exp_data row) and old-growth-only NAs, if any
    filter(Treatment2 != "old-growth forest") %>%       # Recovery-only scope (Step 1 decision)
    mutate(group = taxon_name)
}, resp_data_novvh, names(resp_data_novvh))

data_rec_long <- bind_rows(data_rec) %>%
  mutate(log_abund = log1p(abundance),
         log_rich  = log1p(raw_rich))

# Plot counts per taxon -- flags whether taxa deviate from the full 45-plot set
plot_counts <- map_dfr(names(data_rec), function(taxon) {
  tibble(taxon = taxon, n_plots = nrow(data_rec[[taxon]]))
}) %>% arrange(n_plots)
cat("=== N plots per taxon (Recovery-only, VVH) ===\n")
print(plot_counts)

# ---- Descriptive family screen (var/mean ratio) -----------------------------

abund_ratio <- data_rec_long %>%
  group_by(group) %>%
  summarise(mean_abund = mean(abundance), var_abund = var(abundance),
            ratio_abund = var_abund / mean_abund, pct_zero_abund = mean(abundance == 0),
            .groups = "drop") %>%
  arrange(desc(ratio_abund))
cat("\n=== Abundance: var/mean ratio + %zero per taxon ===\n")
print(abund_ratio)

rich_ratio <- data_rec_long %>%
  group_by(group) %>%
  summarise(mean_rich = mean(raw_rich), var_rich = var(raw_rich),
            ratio_rich = var_rich / mean_rich, pct_zero_rich = mean(raw_rich == 0),
            .groups = "drop") %>%
  arrange(desc(ratio_rich))
cat("\n=== Richness: var/mean ratio + %zero per taxon ===\n")
print(rich_ratio)

# Screening rule: ratio close to 1 -> Poisson is presumptively fine (no need
# to burn compute confirming it, since NB collapses to Poisson as dispersion
# grows -- a decisive LOO win for NB requires real overdispersion to show up
# in the ratio first). ratio >= 1.5 -> genuinely ambiguous, worth a formal
# LOO(poisson) vs LOO(negbinomial) test.
abund_borderline <- abund_ratio %>% filter(ratio_abund >= 1.5) %>% pull(group)
rich_borderline  <- rich_ratio  %>% filter(ratio_rich  >= 1.5) %>% pull(group)
cat("\nAbundance taxa flagged for formal family LOO test (ratio >= 1.5):\n")
print(abund_borderline)
cat("Richness taxa flagged for formal family LOO test (ratio >= 1.5):\n")
print(rich_borderline)

# Zero-inflation screening: flag taxa with notable zero proportion for a
# formal ZI-vs-base LOO test later (threshold informed by the PCA-rec
# pipeline where 11% was borderline and 64% was unambiguous).
cat("\nAbundance taxa flagged for zero-inflation check (>10% zeros):\n")
print(abund_ratio %>% filter(pct_zero_abund > 0.10) %>% select(group, pct_zero_abund))
cat("Richness taxa flagged for zero-inflation check (>10% zeros):\n")
print(rich_ratio %>% filter(pct_zero_rich > 0.10) %>% select(group, pct_zero_rich))

# ---- Visual screen: functional form of predictors in abundance/richness ----

plot_relationship <- function(data, response, predictor) {
  ggplot(data, aes(x = .data[[predictor]], y = .data[[response]])) +
    geom_point(alpha = 0.5, size = 1) +
    geom_smooth(method = "loess", se = TRUE, span = 1.2, linewidth = 0.6) +
    facet_wrap(~ group, scales = "free") +
    labs(title = paste(response, "~", predictor)) +
    theme_classic(base_size = 9)
}

dir.create(here("Output/VVH/Step2_screening"), showWarnings = FALSE, recursive = TRUE)

ggsave(here("Output/VVH/Step2_screening/log_abund_vs_RRegTime.png"),
       plot_relationship(data_rec_long, "log_abund", "R_RegTime"), width = 11, height = 8, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/log_abund_vs_mean_vvh.png"),
       plot_relationship(data_rec_long, "log_abund", "mean_vvh"), width = 11, height = 8, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/log_abund_vs_delta_vvh.png"),
       plot_relationship(data_rec_long, "log_abund", "delta_vvh"), width = 11, height = 8, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/log_rich_vs_RRegTime.png"),
       plot_relationship(data_rec_long, "log_rich", "R_RegTime"), width = 11, height = 8, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/log_rich_vs_mean_vvh.png"),
       plot_relationship(data_rec_long, "log_rich", "mean_vvh"), width = 11, height = 8, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/log_rich_vs_delta_vvh.png"),
       plot_relationship(data_rec_long, "log_rich", "delta_vvh"), width = 11, height = 8, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/log_rich_vs_log_abund.png"),
       plot_relationship(data_rec_long, "log_rich", "log_abund"), width = 11, height = 8, dpi = 150)

# ---- Plot-level screen: functional form of mean_vvh / delta_vvh ~ R_RegTime -

# mean_vvh/delta_vvh are plot-level (not taxon-specific), but different taxa
# cover slightly different plot subsets (see plot_counts) -- check on the
# fullest-coverage taxon plus a couple of reduced-coverage taxa to confirm
# the functional form conclusion is robust to which subset is used.
plot_level_full <- exp_data %>%
  filter(Treatment2 != "old-growth forest", !is.na(mean_vvh)) %>%
  distinct(Plot_ID, R_RegTime, mean_vvh, delta_vvh)
cat("\n=== N distinct plots, Recovery-only VVH (all plots with predictor data) ===\n", nrow(plot_level_full), "\n")

p_mean <- ggplot(plot_level_full, aes(R_RegTime, mean_vvh)) +
  geom_point() + geom_smooth(method = "loess", span = 1.2) + theme_classic() +
  labs(title = "mean_vvh ~ R_RegTime (all Recovery-only plots)")
p_delta <- ggplot(plot_level_full, aes(R_RegTime, delta_vvh)) +
  geom_point() + geom_smooth(method = "loess", span = 1.2) + theme_classic() +
  labs(title = "delta_vvh ~ R_RegTime (all Recovery-only plots)")
ggsave(here("Output/VVH/Step2_screening/mean_vvh_vs_RRegTime.png"), p_mean, width = 7, height = 5, dpi = 150)
ggsave(here("Output/VVH/Step2_screening/delta_vvh_vs_RRegTime.png"), p_delta, width = 7, height = 5, dpi = 150)

cat("\nScreening plots written to Output/VVH/Step2_screening/. Review before running formal LOO tests.\n")

#############################################################################
## FORMAL TESTING BATTERY
##
## Candidate taxa below were chosen from the loess screening plots saved
## above, not tested exhaustively for every taxon/predictor/response
## combination. Historical precedent (PCA-rec pipeline, see
## 05B_full_SEMs_rec.R header) found that visually-suggestive curvature
## mostly does NOT survive the 2*se_diff decisiveness threshold at this
## sample size (22-45 plots) -- so a non-decisive result here is expected
## and informative, not a failure.
##
## Each brm() call pays its own ~2 min rstan compile cost (empirically no
## cross-call reuse from auto_write within a session) plus sampling time;
## with ~100 fits in this battery, expect a multi-hour run.
#############################################################################

rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

dir.create(here("Output/VVH/Step2_results"), showWarnings = FALSE, recursive = TRUE)

safe_brm <- function(...) {
  tryCatch(brm(...), error = function(e) { message("FIT FAILED: ", conditionMessage(e)); NULL })
}

# add_criterion(..., moment_match = TRUE) can fail outright on a pathological
# posterior (e.g. NAs from a divergent chain feeding into the importance-
# sampling correction). Returns NULL instead of propagating, so a single bad
# fit doesn't take down the whole multi-hour battery.
safe_add_loo <- function(fit, ...) {
  tryCatch(add_criterion(fit, "loo", ...), error = function(e) {
    message("add_criterion LOO FAILED: ", conditionMessage(e))
    NULL
  })
}

# Checkpointing: this is a multi-hour run. If a section's result file already
# exists on disk (from a prior partial run), load it instead of recomputing
# -- makes the whole battery resumable after an interruption instead of
# starting over from scratch.
checkpoint <- function(path, expr) {
  if (file.exists(path)) {
    message("Checkpoint found, loading: ", path)
    return(readRDS(path))
  }
  result <- expr
  saveRDS(result, path)
  result
}

ckpt_dir <- here("Output/VVH/Step2_results/checkpoints")
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)
ckpt_path <- function(...) file.path(ckpt_dir, paste0(paste(..., sep = "_"), ".rds"))

map_dfr_checkpoint <- function(items, fun, path_fun) {
  fun <- as_mapper(fun)
  path_fun <- as_mapper(path_fun)
  map_dfr(items, function(item) checkpoint(path_fun(item), fun(item)))
}

# ---- A. Family test: richness, borderline taxa only -----------------------
# (Abundance: certain negbinomial for all 12 taxa, ratio >= 9.36 everywhere
# -- no formal test needed, see descriptive screen above.)
# Richness "certain" classifications (no test): Poisson - bats (ratio 1.06);
# Negbinomial - noc_insc, moths, ll_art, sdlngs, f_birds (ratio >= 3.68).

rich_base_predictors <- "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance)"

check_family <- function(taxon_name, response_var, predictors_formula) {
  taxon_data <- data_rec[[taxon_name]]
  form_pois <- bf(as.formula(paste(response_var, "~", predictors_formula)), family = poisson())
  form_nb   <- bf(as.formula(paste(response_var, "~", predictors_formula)), family = negbinomial())

  fit_pois <- safe_brm(form_pois, data = taxon_data, cores = 4, chains = 4, refresh = 0, silent = 2)
  fit_nb   <- safe_brm(form_nb,   data = taxon_data, cores = 4, chains = 4, refresh = 0, silent = 2)
  if (is.null(fit_pois) || is.null(fit_nb)) {
    return(tibble(taxon = taxon_name, response = response_var, best_model = NA,
                   elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA,
                   rhat_pois = NA, rhat_nb = NA))
  }
  tryCatch({
    fit_pois <- add_criterion(fit_pois, "loo")
    fit_nb   <- add_criterion(fit_nb,   "loo")
    comp <- loo_compare(fit_pois, fit_nb)
    best_model <- rownames(comp)[1]
    tibble(
      taxon = taxon_name, response = response_var,
      best_model = if_else(grepl("fit_nb", best_model), "negbinomial", "poisson"),
      elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
      ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
      decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
      rhat_pois = max(rhat(fit_pois), na.rm = TRUE), rhat_nb = max(rhat(fit_nb), na.rm = TRUE)
    )
  }, error = function(e) {
    message("check_family LOO FAILED for ", taxon_name, "/", response_var, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, response = response_var, best_model = NA,
           elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA, rhat_pois = NA, rhat_nb = NA)
  })
}

rich_family_borderline_taxa <- c("bees", "sbtl", "dbtl", "g_mmls", "frogs", "g_birds")

rich_family_results <- map_dfr_checkpoint(
  rich_family_borderline_taxa,
  ~ check_family(.x, "raw_rich", rich_base_predictors),
  ~ ckpt_path("A", .x)
)
cat("\n=== A. Richness family, borderline taxa (formal LOO test) ===\n")
print(rich_family_results)
saveRDS(rich_family_results, here("Output/VVH/Step2_results/A_rich_family_results.rds"))

# Build final family lookup tables (certain + tested), applying "if
# non-decisive, keep simpler [poisson]" rule
family_abundance <- setNames(rep("negbinomial", length(data_rec)), names(data_rec))

family_richness <- setNames(rep(NA_character_, length(data_rec)), names(data_rec))
family_richness["bats"] <- "poisson"
family_richness[c("noc_insc", "moths", "ll_art", "sdlngs", "f_birds")] <- "negbinomial"
for (i in seq_len(nrow(rich_family_results))) {
  tx <- rich_family_results$taxon[i]
  family_richness[tx] <- if (isTRUE(rich_family_results$decisive[i])) rich_family_results$best_model[i] else "poisson"
}
cat("\n=== Family decisions so far ===\n")
print(data.frame(taxon = names(data_rec), abundance = family_abundance, richness = family_richness))

# ---- B. Zero-inflation tests -----------------------------------------------
# Certain ZI (no test): g_birds (64.4% zeros) -- applied directly below.
# Borderline (10-40% zeros, formal test): sdlngs, f_birds, g_mmls, dbtl.

fam_fun <- function(name) switch(name, poisson = poisson(), negbinomial = negbinomial())
fam_zi_fun <- function(name) switch(name, poisson = zero_inflated_poisson(), negbinomial = zero_inflated_negbinomial())

test_zero_inflation <- function(taxon_name, response_var, predictors_formula, base_family_name,
                                adapt_delta_val = 0.95) {
  taxon_data <- data_rec[[taxon_name]]
  form <- as.formula(paste(response_var, "~", predictors_formula))
  fit_base <- safe_brm(bf(form, family = fam_fun(base_family_name)), data = taxon_data,
                       cores = 4, chains = 4, control = list(adapt_delta = adapt_delta_val),
                       save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  fit_zi   <- safe_brm(bf(form, family = fam_zi_fun(base_family_name)), data = taxon_data,
                       cores = 4, chains = 4, control = list(adapt_delta = adapt_delta_val),
                       save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  if (is.null(fit_base) || is.null(fit_zi)) {
    return(tibble(taxon = taxon_name, response = response_var, base_family = base_family_name,
                   best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA,
                   rhat_base = NA, rhat_zi = NA))
  }
  tryCatch({
    fit_base <- add_criterion(fit_base, "loo", moment_match = TRUE)
    fit_zi   <- add_criterion(fit_zi,   "loo", moment_match = TRUE)
    comp <- loo_compare(fit_base, fit_zi)
    tibble(
      taxon = taxon_name, response = response_var, base_family = base_family_name,
      best = if_else(grepl("fit_zi", rownames(comp)[1]), "zero_inflated", "base"),
      elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
      ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
      decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
      rhat_base = max(rhat(fit_base), na.rm = TRUE), rhat_zi = max(rhat(fit_zi), na.rm = TRUE)
    )
  }, error = function(e) {
    message("test_zero_inflation LOO FAILED for ", taxon_name, "/", response_var, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, response = response_var, base_family = base_family_name,
           best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA,
           rhat_base = NA, rhat_zi = NA)
  })
}

abund_base_predictors <- "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh)"

zi_candidates <- tribble(
  ~taxon,    ~response_var, ~predictors_formula,
  "sdlngs",  "abundance",   abund_base_predictors,
  "sdlngs",  "raw_rich",    rich_base_predictors,
  "f_birds", "abundance",   abund_base_predictors,
  "f_birds", "raw_rich",    rich_base_predictors,
  "g_mmls",  "abundance",   abund_base_predictors,
  "g_mmls",  "raw_rich",    rich_base_predictors,
  "dbtl",    "abundance",   abund_base_predictors,
  "dbtl",    "raw_rich",    rich_base_predictors
)

zi_results <- pmap_dfr(zi_candidates, function(taxon, response_var, predictors_formula) {
  base_fam <- if (response_var == "abundance") family_abundance[[taxon]] else family_richness[[taxon]]
  checkpoint(ckpt_path("B", taxon, response_var),
             test_zero_inflation(taxon, response_var, predictors_formula, base_fam))
})
cat("\n=== B. Zero-inflation, borderline taxa (formal LOO test) ===\n")
print(zi_results)
saveRDS(zi_results, here("Output/VVH/Step2_results/B_zero_inflation_results.rds"))

# Apply ZI overrides: g_birds certain (both eqns), borderline taxa where decisive
zi_abund_final <- setNames(rep(FALSE, length(data_rec)), names(data_rec))
zi_rich_final  <- setNames(rep(FALSE, length(data_rec)), names(data_rec))
zi_abund_final["g_birds"] <- TRUE
zi_rich_final["g_birds"]  <- TRUE
for (i in seq_len(nrow(zi_results))) {
  if (isTRUE(zi_results$decisive[i]) && zi_results$best[i] == "zero_inflated") {
    if (zi_results$response[i] == "abundance") zi_abund_final[zi_results$taxon[i]] <- TRUE
    else zi_rich_final[zi_results$taxon[i]] <- TRUE
  }
}
cat("\n=== Final family + ZI decisions ===\n")
final_family_table <- tibble(
  taxon = names(data_rec),
  abundance_family = ifelse(zi_abund_final[names(data_rec)],
                             paste0("zero_inflated_", family_abundance[names(data_rec)]),
                             family_abundance[names(data_rec)]),
  richness_family = ifelse(zi_rich_final[names(data_rec)],
                            paste0("zero_inflated_", family_richness[names(data_rec)]),
                            family_richness[names(data_rec)])
)
print(final_family_table)
saveRDS(final_family_table, here("Output/VVH/Step2_results/final_family_table.rds"))

# ---- C/D. VVH-mean and VVH-delta equation functional form -----------------

fit_mean_lin  <- checkpoint(ckpt_path("C", "mean_lin"), safe_brm(mean_vvh ~ scale(R_RegTime), data = plot_level_full,
                          cores = 4, chains = 4, refresh = 0, silent = 2))
fit_mean_log  <- checkpoint(ckpt_path("C", "mean_log"), safe_brm(mean_vvh ~ scale(log(R_RegTime)), data = plot_level_full,
                          cores = 4, chains = 4, refresh = 0, silent = 2))
fit_mean_quad <- checkpoint(ckpt_path("C", "mean_quad"), safe_brm(mean_vvh ~ scale(R_RegTime) + I(scale(R_RegTime)^2), data = plot_level_full,
                          cores = 4, chains = 4, refresh = 0, silent = 2))
mean_form_comp <- tryCatch(
  loo_compare(loo(fit_mean_lin), loo(fit_mean_log), loo(fit_mean_quad)),
  error = function(e) { message("C. mean_vvh form comparison FAILED: ", conditionMessage(e)); NULL }
)
cat("\n=== C. VVH-mean equation functional form (R_RegTime) ===\n")
print(mean_form_comp)
saveRDS(mean_form_comp, here("Output/VVH/Step2_results/C_mean_form_comp.rds"))

fit_delta_lin  <- checkpoint(ckpt_path("D", "delta_lin"), safe_brm(delta_vvh ~ scale(R_RegTime), data = plot_level_full,
                           cores = 4, chains = 4, refresh = 0, silent = 2))
fit_delta_quad <- checkpoint(ckpt_path("D", "delta_quad"), safe_brm(delta_vvh ~ scale(R_RegTime) + I(scale(R_RegTime)^2), data = plot_level_full,
                           cores = 4, chains = 4, refresh = 0, silent = 2))
delta_form_comp <- tryCatch(
  loo_compare(loo(fit_delta_lin), loo(fit_delta_quad)),
  error = function(e) { message("D. delta_vvh form comparison FAILED: ", conditionMessage(e)); NULL }
)
cat("\n=== D. VVH-delta equation functional form (R_RegTime) ===\n")
print(delta_form_comp)
saveRDS(delta_form_comp, here("Output/VVH/Step2_results/D_delta_form_comp.rds"))

# ---- E. Abundance-mediator functional form in richness equation -----------
# log(abundance+1) vs linear scale(abundance), all 12 taxa, using each
# taxon's own richness family decision. Plus a quadratic arm for taxa
# whose loess screen showed a rise-then-decline at high abundance
# (g_birds, bees, bats).

check_mediator_form <- function(taxon_name, extra_form = c("none", "quadratic")) {
  extra_form <- match.arg(extra_form)
  taxon_data <- data_rec[[taxon_name]]
  fam_name <- family_richness[[taxon_name]]
  fam <- if (zi_rich_final[[taxon_name]]) fam_zi_fun(fam_name) else fam_fun(fam_name)

  base_no_med <- "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh)"
  form_lin <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(abundance)"))
  form_log <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(log(abundance + 1))"))

  fit_lin <- safe_brm(bf(form_lin, family = fam), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE),
                      refresh = 0, silent = 2)
  fit_log <- safe_brm(bf(form_log, family = fam), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE),
                      refresh = 0, silent = 2)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  fit_lin <- safe_add_loo(fit_lin, moment_match = TRUE)
  fit_log <- safe_add_loo(fit_log, moment_match = TRUE)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }

  if (extra_form == "quadratic") {
    form_quad <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(abundance) + I(scale(abundance)^2)"))
    fit_quad <- safe_brm(bf(form_quad, family = fam), data = taxon_data, cores = 4, chains = 4,
                         control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE),
                         refresh = 0, silent = 2)
    if (!is.null(fit_quad)) fit_quad <- safe_add_loo(fit_quad, moment_match = TRUE)
    if (!is.null(fit_quad)) {
      out <- tryCatch({
        comp <- loo_compare(fit_lin, fit_log, fit_quad)
        best <- rownames(comp)[1]
        tibble(taxon = taxon_name,
               best = case_when(grepl("fit_log", best) ~ "log", grepl("fit_quad", best) ~ "quadratic", TRUE ~ "linear"),
               elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
               ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
               decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"])
      }, error = function(e) {
        message("check_mediator_form 3-way compare FAILED for ", taxon_name, ": ", conditionMessage(e))
        NULL
      })
      if (!is.null(out)) return(out)
      # fall through to the 2-way comparison below if the 3-way compare failed
    }
  }

  tryCatch({
    comp <- loo_compare(fit_lin, fit_log)
    tibble(taxon = taxon_name, best = if_else(grepl("fit_log", rownames(comp)[1]), "log", "linear"),
           elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
           ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
           decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"])
  }, error = function(e) {
    message("check_mediator_form 2-way compare FAILED for ", taxon_name, ": ", conditionMessage(e))
    tibble(taxon = taxon_name, best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA)
  })
}

quad_mediator_taxa <- c("g_birds", "bees", "bats")
mediator_form_results <- map_dfr(names(data_rec), function(tx) {
  checkpoint(ckpt_path("E", tx),
             check_mediator_form(tx, extra_form = if (tx %in% quad_mediator_taxa) "quadratic" else "none"))
})
cat("\n=== E. Abundance-mediator functional form (richness equation) ===\n")
print(mediator_form_results)
saveRDS(mediator_form_results, here("Output/VVH/Step2_results/E_mediator_form_results.rds"))

# ---- F/G/H. Predictor functional form in ABUNDANCE equation ---------------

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

abund_fam_fun <- function(tx) if (zi_abund_final[[tx]]) fam_zi_fun(family_abundance[[tx]]) else fam_fun(family_abundance[[tx]])
abund_base_vec <- c("scale(R_RegTime)", "scale(mean_vvh)", "scale(delta_vvh)")

# F. R_RegTime in abundance equation
abund_regtime_log_taxa  <- c("dbtl", "f_birds", "frogs", "sbtl", "sdlngs")
abund_regtime_quad_taxa <- c("moths", "g_mmls")

abund_regtime_results <- bind_rows(
  map_dfr(abund_regtime_log_taxa, function(tx) checkpoint(ckpt_path("F", tx, "log"),
    test_transformation(tx, "abundance", "R_RegTime", "log", abund_base_vec, abund_fam_fun(tx)))),
  map_dfr(abund_regtime_quad_taxa, function(tx) checkpoint(ckpt_path("F", tx, "quad"),
    test_transformation(tx, "abundance", "R_RegTime", "quadratic", abund_base_vec, abund_fam_fun(tx))))
)
cat("\n=== F. R_RegTime functional form (abundance equation) ===\n")
print(abund_regtime_results)
saveRDS(abund_regtime_results, here("Output/VVH/Step2_results/F_abund_regtime_results.rds"))

# G. mean_vvh in abundance equation
abund_mean_results <- checkpoint(ckpt_path("G", "bees"),
  test_transformation("bees", "abundance", "mean_vvh", "quadratic", abund_base_vec, abund_fam_fun("bees")))
cat("\n=== G. mean_vvh functional form (abundance equation) ===\n")
print(abund_mean_results)
saveRDS(abund_mean_results, here("Output/VVH/Step2_results/G_abund_mean_results.rds"))

# H. delta_vvh in abundance equation
abund_delta_results <- checkpoint(ckpt_path("H", "sdlngs"),
  test_transformation("sdlngs", "abundance", "delta_vvh", "quadratic", abund_base_vec, abund_fam_fun("sdlngs")))
cat("\n=== H. delta_vvh functional form (abundance equation) ===\n")
print(abund_delta_results)
saveRDS(abund_delta_results, here("Output/VVH/Step2_results/H_abund_delta_results.rds"))

# ---- I/J/K. Predictor functional form in RICHNESS equation ----------------

rich_fam_fun <- function(tx) if (zi_rich_final[[tx]]) fam_zi_fun(family_richness[[tx]]) else fam_fun(family_richness[[tx]])
rich_base_vec <- c("scale(R_RegTime)", "scale(mean_vvh)", "scale(delta_vvh)", "scale(abundance)")

# I. R_RegTime in richness equation
rich_regtime_quad_taxa <- c("dbtl", "f_birds", "g_mmls", "sbtl", "bees", "moths", "frogs")
rich_regtime_log_taxa  <- c("sdlngs")

rich_regtime_results <- bind_rows(
  map_dfr(rich_regtime_quad_taxa, function(tx) checkpoint(ckpt_path("I", tx, "quad"),
    test_transformation(tx, "raw_rich", "R_RegTime", "quadratic", rich_base_vec, rich_fam_fun(tx)))),
  map_dfr(rich_regtime_log_taxa, function(tx) checkpoint(ckpt_path("I", tx, "log"),
    test_transformation(tx, "raw_rich", "R_RegTime", "log", rich_base_vec, rich_fam_fun(tx))))
)
cat("\n=== I. R_RegTime functional form (richness equation) ===\n")
print(rich_regtime_results)
saveRDS(rich_regtime_results, here("Output/VVH/Step2_results/I_rich_regtime_results.rds"))

# J. mean_vvh in richness equation
rich_mean_results <- checkpoint(ckpt_path("J", "bees"),
  test_transformation("bees", "raw_rich", "mean_vvh", "quadratic", rich_base_vec, rich_fam_fun("bees")))
cat("\n=== J. mean_vvh functional form (richness equation) ===\n")
print(rich_mean_results)
saveRDS(rich_mean_results, here("Output/VVH/Step2_results/J_rich_mean_results.rds"))

# K. delta_vvh in richness equation
rich_delta_results <- bind_rows(
  checkpoint(ckpt_path("K", "sbtl"),
    test_transformation("sbtl",   "raw_rich", "delta_vvh", "quadratic", rich_base_vec, rich_fam_fun("sbtl"))),
  checkpoint(ckpt_path("K", "sdlngs"),
    test_transformation("sdlngs", "raw_rich", "delta_vvh", "quadratic", rich_base_vec, rich_fam_fun("sdlngs")))
)
cat("\n=== K. delta_vvh functional form (richness equation) ===\n")
print(rich_delta_results)
saveRDS(rich_delta_results, here("Output/VVH/Step2_results/K_rich_delta_results.rds"))

# ---- FINAL SUMMARY ----------------------------------------------------------

cat("\n\n#####################################################\n")
cat("STEP 2 COMPLETE -- final family table:\n")
print(final_family_table)
cat("\nAll individual decision tables saved to Output/VVH/Step2_results/\n")
cat("#####################################################\n")
