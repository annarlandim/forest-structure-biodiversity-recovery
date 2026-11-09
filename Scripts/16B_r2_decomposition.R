#############################################################
## R2 DECOMPOSITION — pooled simplified horseshoe SEM (data_rec)
##
## Answers Carsten's comment: "add a column of R2 without the
## random effect? I suspect that the majority of variance
## explained is due to the community ID".
##
## Three R2 values per equation (abundance, richness), plus a
## null model, so the variance can be split into:
##   null        : community identity only (intercepts, no predictors)
##   marginal    : shared (population-level) slopes only, no community
##                 intercepts or slopes                  [re_formula = NA]
##   intercepts  : community intercepts + shared slopes  [re_formula = ~ (1 | group)]
##   conditional : everything (intercepts + community-specific slopes)
##
## What the predictors add beyond community identity:
##   conditional - null   (shared + community-specific slopes)
##   intercepts  - null   (shared slopes only, within communities)
##
## Structural equations (MeanIndex1, DeltaIndex1) are left out:
## they have no group-level terms (so conditional = marginal) and
## are reported from the plot-level fits anyway.
##
## Uses fit$data so the null model sees exactly the same rows.
#############################################################

install_cmdstan(cores = 4)
cmdstanr::check_cmdstan_toolchain(fix = TRUE)

set.seed(1212)

fit <- readRDS("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_hs_rec_simp.rds")
d   <- fit$data

# ---- helper ---------------------------------------------------------------
get_r2 <- function(model, resp, re, label) {
  x <- bayes_R2(model, resp = resp, re_formula = re)
  tibble(equation = resp, version = label,
         R2 = x[1, "Estimate"], R2_lower = x[1, "Q2.5"], R2_upper = x[1, "Q97.5"])
}

# ---- R2 from the fitted SEM ----------------------------------------------
r2_sem <- map_dfr(c("abundance", "rawrich"), function(r) bind_rows(
  get_r2(fit, r, NULL,            "conditional"),
  get_r2(fit, r, ~ (1 | group),   "intercepts"),   # see note below
  get_r2(fit, r, NA,              "marginal")
))
# NOTE: re_formula = ~ (1 | group) keeps the community intercepts and
# drops the community-specific slopes. If brms complains, check that the
# grouping factor is called `group` in fit$formula.

# ---- null model: community identity only ----------------------------------
# Same families and shape structure as the SEM equations, no predictors.
bf_null_abund <- bf(abundance ~ 1 + (1 | group), shape ~ (1 | group), family = negbinomial())
bf_null_rich  <- bf(raw_rich  ~ 1 + (1 | group), shape ~ (1 | group), family = negbinomial())

null_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich")
)

fit_null <- brm(
  bf_null_abund + bf_null_rich + set_rescor(FALSE),
  data = d, 
  prior = null_prior,
  backend = "cmdstanr", 
  cores = 4, 
  chains = 4, 
  iter = 4000, 
  warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)
max(brms::rhat(fit_null), na.rm = TRUE)
sum(nuts_params(fit_null)$Value[nuts_params(fit_null)$Parameter == "divergent__"])

r2_null <- map_dfr(c("abundance", "rawrich"), ~ get_r2(fit_null, .x, NULL, "null"))

# ---- table ----------------------------------------------------------------

r2_all <- bind_rows(r2_null, r2_sem) %>%
  mutate(
    version = factor(version, c("null", "marginal", "intercepts", "conditional")),
    equation = case_when(
      equation == "rawrich" ~ "richness",
      TRUE ~ equation 
    )
  ) %>%
  arrange(equation, version)
r2_all

r2_wide <- r2_all %>%
  select(equation, version, R2) %>%
  pivot_wider(names_from = version, values_from = R2) %>%
  mutate(added_by_predictors        = conditional - null,
         added_by_shared_slopes     = intercepts  - null)
r2_wide

# write.csv(r2_all,  "Output/pooled_r2_decomposition_simp_hs.csv",      row.names = FALSE)
# write.csv(r2_wide, "Output/pooled_r2_decomposition_simp_hs_wide.csv", row.names = FALSE)
# saveRDS(fit_null, "Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_null_rec.rds")
