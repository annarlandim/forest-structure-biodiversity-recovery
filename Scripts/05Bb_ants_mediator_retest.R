##########################################################################
## PCA-based main pipeline -- ants abundance-mediator functional-form
## retest (log vs linear in the richness equation)
##
## Prompted by a direct comparison against the VVH pipeline: VVH formally
## retested this after the ants data-bug fix (Scripts/VVH/
## 02c_ants_trmt_data_transformation.R) and found log(abundance+1)
## decisive (ratio 2.04, elpd_diff -7.10). The PCA-based/main pipeline
## (05B_full_SEMs_rec.R and everything downstream: 05C, 06B/C, 07B/C,
## 08B/C) never received the equivalent retest -- every one of those
## scripts still carries the pre-fix "linear mediator, PLACEHOLDER, data
## bug" label and uses scale(abundance) untested. This script closes that
## gap using the identical methodology (check_mediator_form_simple) VVH
## used, so both pipelines' ants specs are formally tested rather than
## one tested and one assumed.
##########################################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical construction to 05B_full_SEMs_rec.R) -----------------

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

ants_data <- resp_data$ants %>%
  rename(Plot_ID = plot) %>%
  left_join(pca_ind_rec %>% select(-R_RegTime), by = "Plot_ID") %>%
  select(Plot_ID, Treatment2, RegTime,
         MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1,
         abundance, raw_rich) %>%
  filter(!Plot_ID %in% c("PR35", "CR15")) %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global), by = "Plot_ID") %>%
  filter(!is.na(MeanIndex1))

cat("N rows (ants, Recovery-only):", nrow(ants_data), "\n")
cat("N rows abundance == raw_rich:", sum(ants_data$abundance == ants_data$raw_rich), "of", nrow(ants_data), "\n")

# ---- Checkpointing / helpers -----------------------------------------------

out_dir <- here("Output/ants_mediator_retest_pca")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ckpt_path <- function(...) file.path(out_dir, paste0(paste(..., sep = "_"), ".rds"))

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

# ---- Formal test: log vs linear abundance-mediator (richness equation) ----
# Exact same method as VVH's check_mediator_form_simple() -- family =
# poisson() (matches 05B's current ants richness family), base structural
# predictors R_RegTime + MeanIndex1 + DeltaIndex1 (matches 05B), adapt_delta
# = 0.95, moment-matched LOO.

check_mediator_form_simple <- function(taxon_data, family_choice) {
  base_no_med <- "scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1)"
  form_lin <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(abundance)"))
  form_log <- as.formula(paste("raw_rich ~", base_no_med, "+ scale(log(abundance + 1))"))

  fit_lin <- safe_brm(bf(form_lin, family = family_choice), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  fit_log <- safe_brm(bf(form_log, family = family_choice), data = taxon_data, cores = 4, chains = 4,
                      control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = "ants", best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  fit_lin <- safe_add_loo(fit_lin, moment_match = TRUE)
  fit_log <- safe_add_loo(fit_log, moment_match = TRUE)
  if (is.null(fit_lin) || is.null(fit_log)) {
    return(tibble(taxon = "ants", best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA))
  }
  tryCatch({
    comp <- loo_compare(fit_lin, fit_log)
    tibble(taxon = "ants", best = if_else(grepl("fit_log", rownames(comp)[1]), "log", "linear"),
           elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
           ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
           decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"])
  }, error = function(e) {
    message("mediator compare FAILED: ", conditionMessage(e))
    tibble(taxon = "ants", best = NA, elpd_diff = NA, se_diff = NA, ratio = NA, decisive = NA)
  })
}

ants_mediator_pca <- checkpoint(ckpt_path("ants", "mediator"),
  check_mediator_form_simple(ants_data, poisson()))

cat("\n=== PCA-based pipeline: ants abundance-mediator functional form (richness equation) ===\n")
print(as.data.frame(ants_mediator_pca))

cat("\n=== Compare against VVH's result (same test, VVH predictors) ===\n")
cat("VVH:        best=log, elpd_diff=-7.10, se_diff=3.48, ratio=2.04, decisive=TRUE\n")

cat("\nSTEP COMPLETE.\n")
