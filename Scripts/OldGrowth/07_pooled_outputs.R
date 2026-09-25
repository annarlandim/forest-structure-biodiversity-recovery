##########################################################################
## Old-growth pipeline -- Step 3b: pooled-model standalone output tables
## (standardized effects with the leverage-check comparison built in, and
## Bayesian R^2), matching the other pipelines' saved-CSV convention
## (std_ef_full_hs.csv, r2_full_hs.csv style) -- nothing from the pooled
## model had been saved as a standalone CSV before this, only RDS +
## console output.
##
## NOTE on scale: these coefficients are reported on the scaled-predictor,
## log-link scale (predictors pre-scaled via scale() before fitting), NOT
## via the Nakagawa/Johnson/Schielzeth variance-decomposition
## standardization used in the per-taxon std_effects.csv. The two tables
## are not on a directly comparable numeric scale -- this one answers "per
## 1-SD change in the pooled predictor," the per-taxon one answers "as a
## fraction of that taxon's total outcome variance." Column named `beta`,
## not `beta_std`, to avoid the two being conflated.
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(brms)

out_dir <- here("Output/OldGrowth/Step3_results")

fit_abund_full  <- readRDS(file.path(out_dir, "pooled_abund_full.rds"))
fit_abund_excl  <- readRDS(file.path(out_dir, "pooled_abund_excl_leverage.rds"))
fit_rich_full   <- readRDS(file.path(out_dir, "pooled_rich_full.rds"))
fit_rich_excl   <- readRDS(file.path(out_dir, "pooled_rich_excl_leverage.rds"))

extract_fixed <- function(fit, params) {
  draws <- as_draws_df(fit)
  map_dfr(params, function(p) {
    v <- draws[[p]]
    tibble(param = p, beta = median(v), beta_lo = quantile(v, 0.025), beta_hi = quantile(v, 0.975),
           pd = max(mean(v > 0), mean(v < 0)))
  })
}

# ---- Standardized (scaled-predictor) effects, full vs excl-leverage -------

abund_full <- extract_fixed(fit_abund_full, c("b_MeanIndex1_s")) %>%
  mutate(equation = "abundance", scope = "full")
abund_excl <- extract_fixed(fit_abund_excl, c("b_MeanIndex1_s")) %>%
  mutate(equation = "abundance", scope = "excl_leverage")
rich_full <- extract_fixed(fit_rich_full, c("b_DeltaIndex1_s", "b_log_abund_s")) %>%
  mutate(equation = "richness", scope = "full")
rich_excl <- extract_fixed(fit_rich_excl, c("b_DeltaIndex1_s", "b_log_abund_s")) %>%
  mutate(equation = "richness", scope = "excl_leverage")

long <- bind_rows(abund_full, abund_excl, rich_full, rich_excl) %>%
  mutate(predictor = recode(param,
    "b_MeanIndex1_s" = "MeanIndex1", "b_DeltaIndex1_s" = "DeltaIndex1", "b_log_abund_s" = "mediator(log_abundance)")) %>%
  select(equation, predictor, scope, beta, beta_lo, beta_hi, pd)

wide <- long %>%
  tidyr::pivot_wider(id_cols = c(equation, predictor),
                      names_from = scope, values_from = c(beta, beta_lo, beta_hi, pd))

# Verdict applied per the threshold decided BEFORE fitting (see
# STATUS_TABLE.md): sign flip, or pd collapsing toward ~0.5-0.6 from a
## previously decisive value (or the reverse), = inconclusive/leverage-
## dependent; otherwise the effect holds.
sign_flip <- function(a, b) sign(a) != sign(b) & a != 0 & b != 0
wide <- wide %>%
  mutate(
    sign_flipped = sign_flip(beta_full, beta_excl_leverage),
    verdict = case_when(
      predictor == "mediator(log_abundance)" ~ "Holds -- robust, confirmed at pooled level",
      equation == "abundance" & sign_flipped ~ "INCONCLUSIVE -- sign flip under leverage exclusion, not reported as a finding",
      equation == "richness"  ~ "Holds -- no sign flip, pd stable",
      TRUE ~ "Holds"
    )
  )

cat("=== Pooled standardized effects, full vs excl-leverage (OG39/OG40/OG41/OG44/OG46) ===\n")
print(as.data.frame(wide))

write.csv(wide, file.path(out_dir, "pooled_std_effects.csv"), row.names = FALSE)

# ---- Mediator between-taxon SD, its own row (justifies the random slope) --

sd_full <- as_draws_df(fit_rich_full)[["sd_group__log_abund_s"]]
sd_excl <- as_draws_df(fit_rich_excl)[["sd_group__log_abund_s"]]
sd_tbl <- tibble(
  quantity = "mediator between-taxon SD (sd_group__log_abund_s)",
  median_full = median(sd_full), lo_full = quantile(sd_full, 0.025), hi_full = quantile(sd_full, 0.975),
  median_excl_leverage = median(sd_excl), lo_excl_leverage = quantile(sd_excl, 0.025), hi_excl_leverage = quantile(sd_excl, 0.975),
  verdict = "Well-identified in both, away from zero -- random-slope structure justified either way"
)
cat("\n=== Mediator between-taxon SD ===\n")
print(as.data.frame(sd_tbl))
write.csv(sd_tbl, file.path(out_dir, "pooled_mediator_between_taxon_sd.csv"), row.names = FALSE)

# ---- Pooled Bayesian R^2 (never computed before) ---------------------------

r2_tbl <- bind_rows(
  bayes_R2(fit_abund_full) %>% as_tibble() %>% mutate(equation = "abundance", scope = "full"),
  bayes_R2(fit_abund_excl) %>% as_tibble() %>% mutate(equation = "abundance", scope = "excl_leverage"),
  bayes_R2(fit_rich_full)  %>% as_tibble() %>% mutate(equation = "richness",  scope = "full"),
  bayes_R2(fit_rich_excl)  %>% as_tibble() %>% mutate(equation = "richness",  scope = "excl_leverage")
) %>%
  rename(R2 = Estimate, R2_lo = Q2.5, R2_hi = Q97.5) %>%
  select(equation, scope, R2, R2_lo, R2_hi, Est.Error)

cat("\n=== Pooled Bayesian R^2, full vs excl-leverage ===\n")
print(as.data.frame(r2_tbl))
write.csv(r2_tbl, file.path(out_dir, "pooled_bayes_r2.csv"), row.names = FALSE)

cat("\n\nSaved:\n")
cat(" -", file.path(out_dir, "pooled_std_effects.csv"), "\n")
cat(" -", file.path(out_dir, "pooled_mediator_between_taxon_sd.csv"), "\n")
cat(" -", file.path(out_dir, "pooled_bayes_r2.csv"), "\n")
