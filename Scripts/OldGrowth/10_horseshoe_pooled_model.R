##########################################################################
## Old-growth pipeline -- Step 4c: horseshoe-prior pooled model, same
## architecture as Scripts/OldGrowth/06_pooled_model.R (approved
## scoping proposal: fixed Mean/DeltaIndex1 slopes, taxon-varying mediator
## slope, regularized shape~(1|group) for abundance, plain Poisson for
## richness), only the prior on class="b" changes to horseshoe(df=3).
## Same leverage-check plots as the default-prior pooled model (OG39, 40,
## 41, 44, 46 -- the union of the fresh per-taxon pareto-k flags).
##########################################################################

library(here)
library(dplyr)
library(brms)

set.seed(2601)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

out_dir <- here("Output/OldGrowth/Step3_results")

og_data <- readRDS(here("Output/OldGrowth/Step1_results/og_data.rds"))
data_pooled <- bind_rows(og_data) %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(MeanIndex1_s  = as.numeric(scale(OG_MeanIndex1)),
         DeltaIndex1_s = as.numeric(scale(OG_DeltaIndex1)))

leverage_plots <- c("OG39", "OG40", "OG41", "OG44", "OG46")
data_pooled_excl <- data_pooled %>% filter(!Plot_ID %in% leverage_plots)

prior_shape <- prior(exponential(2), class = "sd", dpar = "shape")
hs_prior <- prior(horseshoe(df = 3), class = "b")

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

fit_abund_hs <- function(data) {
  with_retry(function() brm(
    bf(abundance ~ MeanIndex1_s + (1 | group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data, prior = c(prior_shape, hs_prior),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12),
    refresh = 0, silent = 2
  ))
}

cat("\n=== Fitting pooled abundance HS: FULL (n=136) ===\n")
fit_abund_full_hs <- fit_abund_hs(data_pooled)
saveRDS(fit_abund_full_hs, file.path(out_dir, "pooled_abund_full_hs.rds"))
cat("rhat_max:", max(rhat(fit_abund_full_hs), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_abund_full_hs)$Value[nuts_params(fit_abund_full_hs)$Parameter == "divergent__"]), "\n")

cat("\n=== Fitting pooled abundance HS: EXCL. leverage plots (n=96) ===\n")
fit_abund_excl_hs <- fit_abund_hs(data_pooled_excl)
saveRDS(fit_abund_excl_hs, file.path(out_dir, "pooled_abund_excl_leverage_hs.rds"))
cat("rhat_max:", max(rhat(fit_abund_excl_hs), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_abund_excl_hs)$Value[nuts_params(fit_abund_excl_hs)$Parameter == "divergent__"]), "\n")

fit_rich_hs <- function(data) {
  with_retry(function() brm(
    bf(raw_rich ~ DeltaIndex1_s + log_abund_s + (1 + log_abund_s || group),
       family = poisson()),
    data = data, prior = hs_prior,
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12),
    refresh = 0, silent = 2
  ))
}

cat("\n=== Fitting pooled richness HS: FULL (n=136) ===\n")
fit_rich_full_hs <- fit_rich_hs(data_pooled)
saveRDS(fit_rich_full_hs, file.path(out_dir, "pooled_rich_full_hs.rds"))
cat("rhat_max:", max(rhat(fit_rich_full_hs), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_rich_full_hs)$Value[nuts_params(fit_rich_full_hs)$Parameter == "divergent__"]), "\n")

cat("\n=== Fitting pooled richness HS: EXCL. leverage plots (n=96) ===\n")
fit_rich_excl_hs <- fit_rich_hs(data_pooled_excl)
saveRDS(fit_rich_excl_hs, file.path(out_dir, "pooled_rich_excl_leverage_hs.rds"))
cat("rhat_max:", max(rhat(fit_rich_excl_hs), na.rm = TRUE),
    " divergences:", sum(nuts_params(fit_rich_excl_hs)$Value[nuts_params(fit_rich_excl_hs)$Parameter == "divergent__"]), "\n")

cat("\n\n#####################################################\n")
cat("OLD-GROWTH STEP 4c (horseshoe pooled model) COMPLETE.\n")
cat("#####################################################\n")
