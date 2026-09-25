# Horseshoe priors

## Full model

fit_pooled_hs <- readRDS("Output/Models/Full models raw rich - REC/Pooled/fit_pooled_sem_hs_rec.rds")
summary(fit_pooled_hs)
variables(fit_pooled_hs)[grepl("^r_", variables(fit_pooled_hs))] |> head(20)  # random-effect terms
bform <- fit_pooled_hs$formula
r2_conditional <- bayes_R2(fit_pooled_hs, resp = NULL)  # all responses at once
r2_conditional
r2_marginal <- bayes_R2(fit_pooled_hs, resp = NULL, re_formula = NA)
r2_marginal
r2_compare <- data.frame(
  Equation    = rownames(r2_conditional),
  Conditional = r2_conditional[, "Estimate"],
  Marginal    = r2_marginal[, "Estimate"]
)
r2_compare$Difference <- r2_compare$Conditional - r2_compare$Marginal
r2_compare

# A large gap for abundance/richness (Conditional >> Marginal) confirms
# that community identity, not the structural pathways, is doing most
# of the explanatory work reported by the default R2.
# The structural equations (mean/delta ~ RegTime) should show little or
# no gap, since they have no random intercept term to begin with —
# if they DO show a gap, that's a sign there's a group-level term on
# those equations you may not have intended.

hs_pooled_full <- read.csv("Output/pooled_std_ef_full_hs_and_dfaut.csv") %>% filter(model == "horseshoe")
hs_pooled_r2_full <- read.csv("Output/pooled_r2_full_hs_and_dfaut.csv") %>% filter(model == "horseshoe")
hs_pooled_r2_full_md <- read.csv("Output/pooled_r2_full_hs_and_dfaut_mean_and_delta.csv") %>% filter(model == "horseshoe")

full_hs <- read.csv("Output/std_ef_full_hs.csv")
r2_full_hs <- read.csv("Output/r2_full_hs.csv")

ants_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_ants.rds")
summary(ants_hs_full)
bats_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_bats.rds")
summary(bats_hs_full)
bees_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_bees.rds")
summary(bees_hs_full)
dbtl_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_dbtl.rds")
summary(dbtl_hs_full)
sbtl_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_sbtl.rds")
summary(sbtl_hs_full)
frogs_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_frogs.rds")
summary(frogs_hs_full)
fbirds_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_fbirds.rds")
summary(fbirds_hs_full)
gbirds_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_gbirds.rds")
summary(gbirds_hs_full)
gmmls_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_gmmls.rds")
summary(gmmls_hs_full)
moths_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_moths.rds")
summary(moths_hs_full)
llart_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_llart.rds")
summary(llart_hs_full)
nocinsc_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_nocinsc.rds")
summary(nocinsc_hs_full)
sdlngs_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_sdlngs.rds")
summary(sdlngs_hs_full)
trmt_hs_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_hs_rec_trmt.rds")
summary(trmt_hs_full)

## Simplified model

fit_simp_hs <- readRDS("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_hs_rec_simp.rds")
summary(fit_simp_hs)
variables(fit_simp_hs)[grepl("^r_", variables(fit_simp_hs))] |> head(20)  # random-effect terms
bform <- fit_simp_hs$formula
r2_conditional <- bayes_R2(fit_simp_hs, resp = NULL)  # all responses at once
r2_conditional
r2_marginal <- bayes_R2(fit_simp_hs, resp = NULL, re_formula = NA)
r2_marginal
r2_compare <- data.frame(
  Equation    = rownames(r2_conditional),
  Conditional = r2_conditional[, "Estimate"],
  Marginal    = r2_marginal[, "Estimate"]
)
r2_compare$Difference <- r2_compare$Conditional - r2_compare$Marginal
r2_compare
  
hs_pooled_simp <- read.csv("Output/pooled_std_ef_simp_hs_and_dfaut.csv") %>% filter(model == "simp_hs")
hs_pooled_r2_simp <- read.csv("Output/pooled_r2_simp_hs_and_dfaut.csv") %>% filter(model == "simp_hs")

simp_hs <- read.csv("Output/std_ef_simp_hs.csv")
r2_simp_hs <- read.csv("Output/r2_simp_hs.csv")

simp_hs_rg <- read.csv("Output/std_ef_simp_hs_rg.csv")
r2_simp_hs_rg <- read.csv("Output/r2_simp_hs_rg.csv")

ants_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_ants.rds")
summary(ants_hs_simp)
bats_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_bats.rds")
summary(bats_hs_simp)
bees_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_bees.rds")
summary(bees_hs_simp)
dbtl_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_dbtl.rds")
summary(dbtl_hs_simp)
sbtl_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_sbtl.rds")
summary(sbtl_hs_simp)
frogs_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_frogs.rds")
summary(frogs_hs_simp)
fbirds_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_fbirds.rds")
summary(fbirds_hs_simp)
gbirds_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_gbirds.rds")
summary(gbirds_hs_simp)
gmmls_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_gmmls.rds")
summary(gmmls_hs_simp)
moths_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_moths.rds")
summary(moths_hs_simp)
llart_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_llart.rds")
summary(llart_hs_simp)
nocinsc_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_nocinsc.rds")
summary(nocinsc_hs_simp)
sdlngs_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_sdlngs.rds")
summary(sdlngs_hs_simp)
trmt_hs_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_hs_rec_trmt.rds")
summary(trmt_hs_simp)

# Default priors

## Full model

fit_pooled_default <- readRDS("Output/Models/Full models raw rich - REC/Pooled/fit_pooled_sem_default_rec.rds")

df_pooled_full <- read.csv("Output/pooled_std_ef_full_hs_and_dfaut.csv") %>% filter(model == "default")
df_pooled_r2_full <- read.csv("Output/pooled_r2_full_hs_and_dfaut.csv") %>% filter(model == "default")
df_pooled_r2_full_md <- read.csv("Output/pooled_r2_full_hs_and_dfaut_mean_and_delta.csv") %>% filter(model == "default")

full_df <- read.csv("Output/std_ef_full_dfaut.csv")
r2_full_df <- read.csv("Output/r2_full_dfaut.csv")

ants_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_ants.rds")
summary(ants_df_full)
bats_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_bats.rds")
summary(bats_df_full)
bees_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_bees.rds")
summary(bees_df_full)
dbtl_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_dbtl.rds")
summary(dbtl_df_full)
sbtl_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_sbtl.rds")
summary(sbtl_df_full)
frogs_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_frogs.rds")
summary(frogs_df_full)
fbirds_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_fbirds.rds")
summary(fbirds_df_full)
gbirds_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_gbirds.rds")
summary(gbirds_df_full)
gmmls_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_gmmls.rds")
summary(gmmls_df_full)
moths_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_moths.rds")
summary(moths_df_full)
llart_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_llart.rds")
summary(llart_df_full)
nocinsc_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_nocinsc.rds")
summary(nocinsc_df_full)
sdlngs_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_sdlngs.rds")
summary(sdlngs_df_full)
trmt_df_full <- readRDS("Output/Models/Full models raw rich - REC/fit_sem_rec_trmt.rds")
summary(trmt_df_full)

## Simplified model

fit_pooled_simp_default <- readRDS("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_default_rec_simp.rds")

df_pooled_simp <- read.csv("Output/pooled_std_ef_simp_hs_and_dfaut.csv") %>% filter(model == "simp_default")
df_pooled_r2_simp <- read.csv("Output/pooled_r2_simp_hs_and_dfaut.csv") %>% filter(model == "simp_default")

simp_dfaut <- read.csv("Output/std_ef_simp_dfaut.csv")
r2_simp_dfaut <- read.csv("Output/r2_simp_dfaut.csv")

ants_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_ants.rds")
summary(ants_df_simp)
bats_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_bats.rds")
summary(bats_df_simp)
bees_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_bees.rds")
summary(bees_df_simp)
dbtl_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_dbtl.rds")
summary(dbtl_df_simp)
sbtl_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_sbtl.rds")
summary(sbtl_df_simp)
frogs_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_frogs.rds")
summary(frogs_df_simp)
fbirds_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_fbirds.rds")
summary(fbirds_df_simp)
gbirds_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_gbirds.rds")
summary(gbirds_df_simp)
gmmls_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_gmmls.rds")
summary(gmmls_df_simp)
moths_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_moths.rds")
summary(moths_df_simp)
llart_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_llart.rds")
summary(llart_df_simp)
nocinsc_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_nocinsc.rds")
summary(nocinsc_df_simp)
sdlngs_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_sdlngs.rds")
summary(sdlngs_df_simp)
trmt_df_simp <- readRDS("Output/Models/Simp models raw rich - REC/fit_simp_sem_rec_trmt.rds")
summary(trmt_df_simp)




#############################################################
## FINAL PP_CHECK SUMMARY (horseshoe, all fixes applied)
##
## Convergence: clean across all 13 taxa. g_birds' single divergence
## and noc_insc's 5 divergences (out of 4000+ draws each) are both
## non-issues -- confirmed confined to horseshoe's own auxiliary
## hs_global_*/hs_local_*/hs_slab_* parameters, not the b_*
## regression coefficients.
##
## Same two unresolved severe cases as the default-prior model:
##   - noc_insc, both equations (0.001 / 0.007)
##   - moths richness (0.034)
## Same three notable/borderline cells: ants richness (0.065, moot
## pending data bug), bats richness (0.069), f_birds abundance
## (0.122), dbtl richness (0.146).
##
## KEY FINDING: horseshoe systematically improves calibration
## relative to default priors for every flagged cell -- none got
## worse, several moved from severe to merely notable (e.g. f_birds
## abundance 0.066->0.122, moths richness 0.016->0.034). This is
## independent supporting evidence for horseshoe as the primary
## specification, beyond Carsten's stated preference and the
## shrinkage-comparison rationale.
#############################################################

# ---- model comparison ----

fit_pooled_hs <- add_criterion(fit_pooled_hs, "loo", moment_match = TRUE, reloo = TRUE)
fit_simp_hs <- add_criterion(fit_simp_hs, "loo", moment_match = TRUE, reloo = TRUE)

loo_compare(fit_pooled_hs, fit_simp_hs)
loo(fit_pooled_hs)
loo(fit_simp_hs)

# ---- COEFFICIENT COMPARISON: default-prior vs horseshoe -------------------
# The actual "does this path survive shrinkage" answer. Convergence
# diagnostics do not address this. Goes in the APPENDIX per Carsten;
# the horseshoe model alone is the main result.

default_fixef <- map(taxa_names, ~ readRDS(
  here("Output", "Model selection", paste0("fixef_default_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)

hs_fixef <- map(taxa_names, ~ readRDS(
  here("Output", "Model selection", paste0("fixef_hs_rec_", .x, ".rds"))
)) %>% set_names(taxa_names)

compare_shrinkage <- function(taxon_name, default_tbl, hs_tbl) {
  def <- as.data.frame(default_tbl)
  hs  <- as.data.frame(hs_tbl)
  
  common_rows <- intersect(rownames(def), rownames(hs))
  def <- def[common_rows, ]
  hs  <- hs[common_rows, ]
  
  excl_zero_default <- (def$Q2.5 > 0 & def$Q97.5 > 0) | (def$Q2.5 < 0 & def$Q97.5 < 0)
  excl_zero_hs      <- (hs$Q2.5  > 0 & hs$Q97.5  > 0) | (hs$Q2.5  < 0 & hs$Q97.5  < 0)
  
  tibble(
    taxon              = taxon_name,
    coefficient        = common_rows,
    default_estimate   = def$Estimate,
    default_lower      = def$Q2.5,
    default_upper      = def$Q97.5,
    default_excl_zero  = excl_zero_default,
    hs_estimate        = hs$Estimate,
    hs_lower           = hs$Q2.5,
    hs_upper           = hs$Q97.5,
    hs_excl_zero       = excl_zero_hs,
    conclusion_changed = excl_zero_default != excl_zero_hs
  )
}

shrinkage_comparison <- map_dfr(
  taxa_names,
  ~ compare_shrinkage(.x, default_fixef[[.x]], hs_fixef[[.x]])
)

shrinkage_comparison %>% filter(conclusion_changed) %>% print(n = Inf)
print(shrinkage_comparison, n = Inf)

# per-taxon summary: how many non-intercept paths flipped
shrinkage_comparison %>%
  filter(!grepl("Intercept", coefficient)) %>%
  group_by(taxon) %>%
  summarise(n_paths = n(), n_flipped = sum(conclusion_changed))
# On data_all: 9 of 91 non-intercept coefficients flipped across the 13
# taxa, and the pooled model showed no changes -- consistent with
# "enough data for the pooled model, not enough per taxon".
# Carsten asked directly whether that is the right reading; answer it
# from THESE numbers, not the data_all ones.

# ---- COEFFICIENT COMPARISON: default-prior vs horseshoe -------------------
# Incidence Rate Ratio: this is the count-model analogue of an 
# odds ratio in logistic regression
# exp(β) = multiplicative change in expected count per 1-SD change in X 

extract_std_effects <- function(fit, resp_name) {
  draws  <- as_draws_df(fit)
  b_cols <- draws[, grepl(paste0("^b_", resp_name), names(draws))]
  
  tibble(
    param        = names(b_cols),
    median_beta  = sapply(b_cols, median),
    IRR          = sapply(b_cols, function(x) median(exp(x))),
    IRR_lower    = sapply(b_cols, function(x) quantile(exp(x), 0.025)),
    IRR_upper    = sapply(b_cols, function(x) quantile(exp(x), 0.975)),
    pct_change   = (IRR - 1) * 100,
    pd           = sapply(b_cols, function(x) max(mean(x > 0), mean(x < 0)))
  )
}
all_std_effects <- map_dfr(names(hs_fits), function(taxon) {
  fit <- hs_fits[[taxon]]
  
  bind_rows(
    extract_std_effects(fit, "abundance") %>% mutate(taxon = taxon, equation = "abundance"),
    extract_std_effects(fit, "rawrich")   %>% mutate(taxon = taxon, equation = "richness")
  )
})

all_std_effects %>% filter(taxon == "ants")
min_thickness <- 0.1
max_thickness <- 1.5
thickness_mm <- min_thickness + (max_thickness - min_thickness) * ((all_std_effects[all_std_effects$taxon == "ants", "pd"] - 0.5) / 0.5)^2

thickness <- 1 + 5 * ((all_std_effects[all_std_effects$taxon == "ants", "pd"] - 0.5) / 0.5)^2
thickness

extract_bayes_r2 <- function(fit, taxon_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rawrich")
  
  tibble(
    taxon    = taxon_name,
    equation = c("abundance", "richness"),
    R2       = c(r2_abund[1, "Estimate"], r2_rich[1, "Estimate"]),
    R2_lower = c(r2_abund[1, "Q2.5"],     r2_rich[1, "Q2.5"]),
    R2_upper = c(r2_abund[1, "Q97.5"],    r2_rich[1, "Q97.5"])
  )
}

all_r2 <- map_dfr(names(hs_fits), ~ extract_bayes_r2(hs_fits[[.x]], .x))
all_r2

#############################################################
## INTERPRETING extract_std_effects() OUTPUT
##
## Every structural predictor (R_RegTime, MeanIndex1, DeltaIndex1)
## and the abundance mediator enter every model as scale(x) - so
## every coefficient describes the effect of a ONE-SD change in
## that predictor, not a one-unit change. E.g. for R_RegTime
## (a rank variable ~1-20), one SD is roughly several rank-units,
## not "one step up the regeneration gradient."
##
## Because every family here uses a LOG link for the mean (mu),
## a coefficient beta on that scale is not itself interpretable
## as a real-world effect size - it describes a change in
## log(expected count), not the count itself. Converting:
##
##   IRR = exp(beta)
##
## is the Incidence Rate Ratio: the multiplicative factor applied
## to the expected count per 1-SD change in the predictor.
##   IRR > 1 -> count increases with the predictor
##   IRR < 1 -> count decreases
##   IRR = 1 -> no effect
##
## pct_change = (IRR - 1) * 100 is the SAME information as IRR,
## just phrased as a percentage instead of a multiplicative factor.
## pct_change = 4.94 means IRR = 1.0494, i.e. a 4.94% INCREASE in
## expected count per 1-SD change in the predictor - NOT a 4.94-fold
## increase, and NOT "increases by 4.94 units." This distinction is
## easy to misread and worth double-checking before it goes into
## any figure or table: a modest-sounding "+4.94%" and a dramatic
## "4.94-fold increase" are very different claims, and pct_change
## only ever describes the former.
##
## median_beta (the raw log-scale coefficient) is an intermediate
## quantity only - not meaningful to report or display directly,
## since "a 1-SD increase changes log(richness) by 0.3" conveys
## nothing to a reader without the exponentiation already done.
##
## pd (probability of direction) is the posterior probability the
## effect is in the direction of its median (whichever side of zero
## most of the posterior mass sits on). Per Carsten's email, this is
## the Bayesian-appropriate way to express confidence in a path -
## NOT a p<0.05 significance cutoff. An effect with pd = 0.91 is a
## real, gradient signal even though its 95% CI may cross zero; it
## should not be shown as a dashed/"non-significant" arrow in the
## path diagram. Arrow weight/opacity in the figure should scale
## CONTINUOUSLY with pd, not be thresholded into significant/
## non-significant.
##
## CAVEAT for zero-inflated taxa (g_birds): parameters prefixed
## zi_ use a LOGIT link for the zero-inflation probability, not a
## log link. exp(beta) on a zi_ parameter is an ODDS RATIO for the
## probability of a structural zero - a different quantity from an
## IRR and must not be reported in the same column/units.
#############################################################

get_divergences <- function(fit) {
  np <- nuts_params(fit)
  n_divergent <- sum(np$Value[np$Parameter == "divergent__"])
  n_total     <- sum(np$Parameter == "divergent__")
  data.frame(
    n_divergent = n_divergent,
    n_total     = n_total,
    pct_divergent = round(100 * n_divergent / n_total, 3)
  )
}

# Pooled model
div_pooled <- get_divergences(fit_pooled_hs) %>% mutate(taxon = "Pooled")

# Taxon-specific models, using your naming convention: <taxon>_hs_simp
taxa <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "fbirds",
          "gbirds", "gmmls", "llart", "moths", "sdlngs", "trmt")

div_taxa <- map_dfr(taxa, function(tx) {
  fit_name <- paste0(tx, "_hs_simp")
  if (!exists(fit_name)) {
    warning(paste("Object not found:", fit_name))
    return(NULL)
  }
  fit <- get(fit_name)
  get_divergences(fit) %>% mutate(taxon = tx)
})

divergence_summary <- bind_rows(div_pooled, div_taxa)
print(divergence_summary)

any(divergence_summary$n_divergent > 0)
divergence_summary %>% filter(n_divergent > 0)