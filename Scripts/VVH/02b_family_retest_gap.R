##########################################################################
## VVH pipeline -- Step 2b: closing the family-retest gap
##
## Step 2 used a "ratio >= 3 (or < 1.3) -> certain, skip the formal LOO
## test" heuristic to save compute. That was NOT part of the task spec --
## the spec calls for the LOO decisiveness rule on every taxon's family
## retest, no exceptions. This script runs the formal Poisson-vs-NB LOO
## test for every taxon/equation combination that heuristic skipped:
##
##   Abundance: all 12 taxa (all were marked "certain negbinomial" on
##              the marginal ratio alone, never formally tested)
##   Richness:  bats, noc_insc, moths, ll_art, sdlngs, f_birds (6 taxa
##              marked "certain" poisson/negbinomial on the marginal
##              ratio alone)
##
## Uses each taxon's ACTUAL multi-predictor formula, including the
## confirmed mediator form from Step 2 Part E (log(abundance+1) for
## dbtl/f_birds/sdlngs, linear abundance for everyone else) -- not the
## generic placeholder formula used for screening.
##########################################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)
library(purrr)

set.seed(1)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Step 2 / Step 3) -------------------------------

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

resp_data_noants <- resp_data[setdiff(names(resp_data), "ants")]

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime),
              by = "Plot_ID") %>%
    filter(!is.na(mean_vvh)) %>%
    filter(Treatment2 != "old-growth forest") %>%
    mutate(group = taxon_name)
}, resp_data_noants, names(resp_data_noants))

# ---- Checkpointing / helpers -------------------------------------------

out_dir  <- here("Output/VVH/Step2b_results")
ckpt_dir <- here("Output/VVH/Step2b_results/checkpoints")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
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

# ---- Formulas -------------------------------------------------------------

abund_formula <- "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh)"

# richness formula per taxon, using the CONFIRMED mediator form (Step 2 Part E)
log_mediator_taxa <- c("dbtl", "f_birds", "sdlngs")
rich_formula_for <- function(taxon) {
  if (taxon %in% log_mediator_taxa) {
    "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1))"
  } else {
    "scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(abundance)"
  }
}

# ---- Abundance: all 12 taxa (previously all "certain", never tested) ------

abund_taxa <- names(data_rec)
abund_gap_results <- map_dfr(abund_taxa, function(tx) {
  checkpoint(ckpt_path("abund", tx), check_family(tx, "abundance", abund_formula))
})
cat("\n=== Abundance family gap-fill: formal LOO test, all 12 taxa ===\n")
print(as.data.frame(abund_gap_results))
saveRDS(abund_gap_results, file.path(out_dir, "abund_gap_results.rds"))

# ---- Richness: the 6 "certain" taxa never tested ---------------------------

rich_gap_taxa <- c("bats", "noc_insc", "moths", "ll_art", "sdlngs", "f_birds")
rich_gap_results <- map_dfr(rich_gap_taxa, function(tx) {
  checkpoint(ckpt_path("rich", tx), check_family(tx, "raw_rich", rich_formula_for(tx)))
})
cat("\n=== Richness family gap-fill: formal LOO test, 6 previously-skipped taxa ===\n")
print(as.data.frame(rich_gap_results))
saveRDS(rich_gap_results, file.path(out_dir, "rich_gap_results.rds"))

# ---- Apply "if non-decisive, keep simpler" and compare to prior decisions -

cat("\n=== Abundance: gap-fill decisions vs. Step 2's heuristic ('certain negbinomial' for all) ===\n")
abund_final <- abund_gap_results %>%
  mutate(final_family = if_else(isTRUE(decisive) & !is.na(decisive), best_model, "poisson"),
         changed_from_heuristic = final_family != "negbinomial")
print(as.data.frame(abund_final %>% select(taxon, best_model, decisive, final_family, changed_from_heuristic)))

cat("\n=== Richness: gap-fill decisions vs. Step 2's heuristic ===\n")
prior_heuristic_rich <- c(bats = "poisson", noc_insc = "negbinomial", moths = "negbinomial",
                           ll_art = "negbinomial", sdlngs = "negbinomial", f_birds = "negbinomial")
rich_final <- rich_gap_results %>%
  mutate(final_family = if_else(isTRUE(decisive) & !is.na(decisive), best_model, "poisson"),
         prior_heuristic = prior_heuristic_rich[taxon],
         changed_from_heuristic = final_family != prior_heuristic)
print(as.data.frame(rich_final %>% select(taxon, best_model, decisive, final_family, prior_heuristic, changed_from_heuristic)))

saveRDS(abund_final, file.path(out_dir, "abund_final_decisions.rds"))
saveRDS(rich_final,  file.path(out_dir, "rich_final_decisions.rds"))

cat("\n\n#####################################################\n")
cat("STEP 2b COMPLETE\n")
cat("Abundance families changed from heuristic: ", sum(abund_final$changed_from_heuristic, na.rm = TRUE), " of ", nrow(abund_final), "\n")
cat("Richness families changed from heuristic:  ", sum(rich_final$changed_from_heuristic, na.rm = TRUE), " of ", nrow(rich_final), "\n")
cat("#####################################################\n")
