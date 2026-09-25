##########################################################################
## Old-growth pipeline -- Step 4: horseshoe-prior per-taxon fits.
##
## Old-growth had only ever been fit under brms' default (weakly-
## informative) priors -- a real gap against the main/VVH/Rarefied
## pipelines' convention of horseshoe(df=3) as the PRIMARY reported
## specification, default kept only as an appendix comparison (per
## Carsten's stated preference, see Scripts/06B_lasso_SEMs_rec.R header).
## This script fits the horseshoe counterpart of every default-prior model
## in Scripts/OldGrowth/01_family_form_calibration.R, same formulas/
## families/taxa, only the prior on class="b" changes.
##
## Sampler: adapt_delta=0.99 baseline (established convention), escalated
## per-taxon only if divergences appear -- not applied uniformly at 0.999
## unless needed, matching the main pipeline's own documented practice.
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(brms)
library(tibble)

set.seed(2601)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

og_data <- readRDS(here("Output/OldGrowth/Step1_results/og_data.rds"))
taxa_in <- names(og_data)

rich_family <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")
rich_mediator_log <- c("g_mmls", "moths")
fam_fun <- function(name) switch(name, poisson = poisson(), negbinomial = negbinomial())

ckpt_dir <- here("Output/OldGrowth/Step1_results/checkpoints")
checkpoint <- function(path, expr) {
  if (file.exists(path)) { message("Checkpoint found, loading: ", path); return(readRDS(path)) }
  result <- expr
  saveRDS(result, path)
  result
}
with_retry <- function(expr_fn, max_tries = 3) {
  for (attempt in seq_len(max_tries)) {
    result <- tryCatch(expr_fn(), error = function(e) {
      message("Attempt ", attempt, "/", max_tries, " FAILED: ", conditionMessage(e))
      NULL
    })
    if (!is.null(result)) return(result)
    if (attempt < max_tries) Sys.sleep(15)
  }
  stop("Exhausted ", max_tries, " attempts")
}

hs_prior <- prior(horseshoe(df = 3), class = "b")
hs_prior_moths_abund <- c(hs_prior, prior(normal(0, 20), class = "shape", lb = 0))

fit_abund_hs <- function(taxon_name, adapt_delta_val = 0.99) {
  fam <- negbinomial()
  path <- file.path(ckpt_dir, paste0("abund_", taxon_name, "_hs.rds"))
  if (taxon_name == "moths") {
    return(checkpoint(path, with_retry(function() brm(
      bf(abundance ~ scale(OG_MeanIndex1), family = fam),
      data = og_data[[taxon_name]], prior = hs_prior_moths_abund,
      cores = 4, chains = 4, iter = 6000, warmup = 3000,
      control = list(adapt_delta = 0.999, max_treedepth = 15),
      save_pars = save_pars(all = TRUE), refresh = 0, silent = 2
    ))))
  }
  checkpoint(path, with_retry(function() brm(
    bf(abundance ~ scale(OG_MeanIndex1), family = fam),
    data = og_data[[taxon_name]], prior = hs_prior,
    cores = 4, chains = 4,
    control = list(adapt_delta = adapt_delta_val, max_treedepth = 12),
    save_pars = save_pars(all = TRUE), refresh = 0, silent = 2
  )))
}

fit_rich_hs <- function(taxon_name, adapt_delta_val = 0.99) {
  fam <- fam_fun(rich_family[[taxon_name]])
  med_term <- if (taxon_name %in% rich_mediator_log) "scale(log(abundance + 1))" else "scale(abundance)"
  form <- as.formula(paste("raw_rich ~ scale(OG_DeltaIndex1) +", med_term))
  path <- file.path(ckpt_dir, paste0("rich_", taxon_name, "_hs.rds"))
  checkpoint(path, with_retry(function() brm(
    bf(form, family = fam),
    data = og_data[[taxon_name]], prior = hs_prior,
    cores = 4, chains = 4,
    control = list(adapt_delta = adapt_delta_val, max_treedepth = 12),
    save_pars = save_pars(all = TRUE), refresh = 0, silent = 2
  )))
}

cat("=== Fitting HORSESHOE abundance models (", length(taxa_in), " taxa) ===\n")
abund_hs_fits <- setNames(lapply(taxa_in, fit_abund_hs), taxa_in)

cat("\n=== Fitting HORSESHOE richness models (", length(taxa_in), " taxa) ===\n")
rich_hs_fits <- setNames(lapply(taxa_in, fit_rich_hs), taxa_in)

conv_summary <- function(fits, eq_name) {
  map_dfr(names(fits), function(tx) {
    f <- fits[[tx]]
    np <- nuts_params(f)
    tibble(equation = eq_name, taxon = tx,
           rhat_max = max(rhat(f), na.rm = TRUE),
           divergences = sum(np$Value[np$Parameter == "divergent__"]),
           max_treedepth_hits = sum(np$Value[np$Parameter == "treedepth__"] >= 12))
  })
}
convergence_hs <- bind_rows(conv_summary(abund_hs_fits, "abundance"), conv_summary(rich_hs_fits, "richness"))
cat("\n=== Horseshoe convergence summary ===\n")
print(as.data.frame(convergence_hs))

saveRDS(convergence_hs, here("Output/OldGrowth/Step1_results/convergence_summary_hs.rds"))

cat("\n\n#####################################################\n")
cat("OLD-GROWTH STEP 4 (horseshoe per-taxon fits) COMPLETE.\n")
cat("#####################################################\n")
