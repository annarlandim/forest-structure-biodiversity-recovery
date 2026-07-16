###############################################################################
## Scripts/04_SEMs_final_p_rar_nort.R
##
## Final selected SEMs — Section 2: Pasture / rr_rich_mn / no RegTime
## 14 taxa, 2-response models: abundance + rr_rich_mn
##
## Conventions:
##   - gc() before every brm() call
##   - add_criterion("loo", moment_match = TRUE) after every fit
##   - set_rescor(FALSE) in all multivariate models
##   - class = b priors omitted for intercept-only (~1) sub-models
##   - saveRDS to here("Output","Models","models_stepwise","{tag}_final.rds")
##   - selected_step and removed paths documented per block
###############################################################################

library(brms)
library(dplyr)
library(here)

dir.create(here("Output", "Models", "models_stepwise"),
           showWarnings = FALSE, recursive = TRUE)

###############################################################################
## DATA CONSTRUCTION  (verbatim from 04_SEMs.R)
###############################################################################

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, DeltaIndex2,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0),
      R_RegTime   = dense_rank(RegTime)
    )
}, resp_data, names(resp_data))

data_pasture <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active cacao", "cacao regeneration early",
                               "cacao regeneration late"))
}, resp_data, names(resp_data))

data_cacao <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, CMeanIndex1, CDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active pasture", "pasture regeneration early",
                               "pasture regeneration late"))
}, resp_data, names(resp_data))

data_all <- lapply(data_all, function(df) {
  df %>%
    mutate(MeanIndex1_s  = scale(MeanIndex1)[, 1],
           DeltaIndex1_s = scale(DeltaIndex1)[, 1],
           abundance_s   = scale(abundance)[, 1])
})

data_pasture <- lapply(data_pasture, function(df) df %>% mutate(
  R_RegTime_s    = scale(R_RegTime)[, 1],
  PMeanIndex1_s  = scale(PMeanIndex1)[, 1],
  PDeltaIndex1_s = scale(PDeltaIndex1)[, 1],
  abundance_s    = scale(abundance)[, 1]
))

data_cacao <- lapply(data_cacao, function(df) df %>% mutate(
  R_RegTime_s    = scale(R_RegTime)[, 1],
  CMeanIndex1_s  = scale(CMeanIndex1)[, 1],
  CDeltaIndex1_s = scale(CDeltaIndex1)[, 1],
  abundance_s    = scale(abundance)[, 1]
))

###############################################################################
## SECTION 2 — PASTURE / rr_rich_mn / WITHOUT RegTime
## Starting model: abundance  ~ PMeanIndex1_s + PDeltaIndex1_s
##                 rr_rich_mn ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s
###############################################################################

### Pasture / rar / nort ----

#### ants ----
# ants_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s

ants_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s, family = poisson())
ants_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ abundance_s,   family = gaussian())

ants_p_rar_nort_priors <- c(
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

gc()
ants_p_rar_nort_final <- brm(
  ants_p_rar_nort_bf_abun + ants_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$ants,
  prior  = ants_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
ants_p_rar_nort_final <- add_criterion(ants_p_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(ants_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "ants_p_rar_nort_final.rds"))


#### bats ----
# bats_p_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

bats_p_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
bats_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

bats_p_rar_nort_priors <- c(
  prior(gamma(2, 0.7),  class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
bats_p_rar_nort_final <- brm(
  bats_p_rar_nort_bf_abun + bats_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$bats,
  prior  = bats_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bats_p_rar_nort_final <- add_criterion(bats_p_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bats_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "bats_p_rar_nort_final.rds"))


#### bact ----
# bact_p_rar_nort: selected_step = 0
# No paths removed

bact_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s + PDeltaIndex1_s,
                                family = lognormal())
bact_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s,
                                family = gaussian())

bact_p_rar_nort_priors <- c(
  prior(normal(0, 1),       class = b,     resp = abundance),
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(normal(0, 1),       class = b,     resp = rrrichmn),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)

gc()
bact_p_rar_nort_final <- brm(
  bact_p_rar_nort_bf_abun + bact_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$bact,
  prior  = bact_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bact_p_rar_nort_final <- add_criterion(bact_p_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bact_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "bact_p_rar_nort_final.rds"))


#### bees ----
# bees_p_rar_nort: selected_step = 4
# Removed 4 paths: abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s, rr_rich_mn ~ abundance_s

bees_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s, family = negbinomial())
bees_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1,             family = gaussian())

bees_p_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(2, 0.7),    class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
bees_p_rar_nort_final <- brm(
  bees_p_rar_nort_bf_abun + bees_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$bees,
  prior  = bees_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bees_p_rar_nort_final <- add_criterion(bees_p_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bees_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "bees_p_rar_nort_final.rds"))


#### dbtl ----
# dbtl_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

dbtl_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s, family = negbinomial())
dbtl_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ PMeanIndex1_s, family = gaussian())

dbtl_p_rar_nort_priors <- c(
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(gamma(2, 2),    class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(2), class = sigma, resp = rrrichmn)
)

gc()
dbtl_p_rar_nort_final <- brm(
  dbtl_p_rar_nort_bf_abun + dbtl_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$dbtl,
  prior  = dbtl_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
dbtl_p_rar_nort_final <- add_criterion(dbtl_p_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(dbtl_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "dbtl_p_rar_nort_final.rds"))


#### sbtl ----
# sbtl_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ abundance_s

sbtl_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s,  family = negbinomial())
sbtl_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ PDeltaIndex1_s, family = gaussian())

sbtl_p_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(2, 2),      class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)

gc()
sbtl_p_rar_nort_final <- brm(
  sbtl_p_rar_nort_bf_abun + sbtl_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$sbtl,
  prior  = sbtl_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
sbtl_p_rar_nort_final <- add_criterion(sbtl_p_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(sbtl_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "sbtl_p_rar_nort_final.rds"))


#### frogs ----
# frogs_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

frogs_p_rar_nort_bf_abun <- bf(abundance  ~ PDeltaIndex1_s, family = negbinomial())
frogs_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ PMeanIndex1_s,  family = gaussian())

frogs_p_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(2, 0.7),    class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.7), class = sigma, resp = rrrichmn)
)

gc()
frogs_p_rar_nort_final <- brm(
  frogs_p_rar_nort_bf_abun + frogs_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$frogs,
  prior  = frogs_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
frogs_p_rar_nort_final <- add_criterion(frogs_p_rar_nort_final, "loo",
                                         moment_match = TRUE)
saveRDS(frogs_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "frogs_p_rar_nort_final.rds"))


#### f_birds ----
# f_birds_p_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

f_birds_p_rar_nort_bf_abun <- bf(abundance  ~ 1, family = zero_inflated_negbinomial())
f_birds_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

f_birds_p_rar_nort_priors <- c(
  prior(gamma(2, 2),    class = shape, resp = abundance),
  prior(beta(1, 9),     class = zi,    resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
f_birds_p_rar_nort_final <- brm(
  f_birds_p_rar_nort_bf_abun + f_birds_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$f_birds,
  prior  = f_birds_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
f_birds_p_rar_nort_final <- add_criterion(f_birds_p_rar_nort_final, "loo",
                                           moment_match = TRUE)
saveRDS(f_birds_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "f_birds_p_rar_nort_final.rds"))


#### g_birds ----
# g_birds_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s

g_birds_p_rar_nort_bf_abun <- bf(abundance  ~ 1,
                                   family = hurdle_negbinomial())
g_birds_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ PMeanIndex1_s + abundance_s,
                                   family = gaussian())

g_birds_p_rar_nort_priors <- c(
  prior(gamma(3, 4),    class = shape, resp = abundance),
  prior(beta(5, 4),     class = hu,    resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
g_birds_p_rar_nort_final <- brm(
  g_birds_p_rar_nort_bf_abun + g_birds_p_rar_nort_bf_rich + set_rescor(FALSE),
  data    = data_pasture$g_birds,
  prior   = g_birds_p_rar_nort_priors,
  chains  = 4, cores = 4, iter = 2000,
  control = list(adapt_delta = 0.9)
)
g_birds_p_rar_nort_final <- add_criterion(g_birds_p_rar_nort_final, "loo",
                                           moment_match = TRUE)
saveRDS(g_birds_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "g_birds_p_rar_nort_final.rds"))


#### g_mmls ----
# g_mmls_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s

g_mmls_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s,
                                  family = zero_inflated_negbinomial())
g_mmls_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ abundance_s,
                                  family = gaussian())

g_mmls_p_rar_nort_priors <- c(
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(gamma(2, 3),    class = shape, resp = abundance),
  prior(beta(2, 8),     class = zi,    resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
g_mmls_p_rar_nort_final <- brm(
  g_mmls_p_rar_nort_bf_abun + g_mmls_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$g_mmls,
  prior  = g_mmls_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
g_mmls_p_rar_nort_final <- add_criterion(g_mmls_p_rar_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(g_mmls_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "g_mmls_p_rar_nort_final.rds"))


#### ll_art ----
# ll_art_p_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

ll_art_p_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
ll_art_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

ll_art_p_rar_nort_priors <- c(
  prior(gamma(2, 3),    class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
ll_art_p_rar_nort_final <- brm(
  ll_art_p_rar_nort_bf_abun + ll_art_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$ll_art,
  prior  = ll_art_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
ll_art_p_rar_nort_final <- add_criterion(ll_art_p_rar_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(ll_art_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "ll_art_p_rar_nort_final.rds"))


#### moths ----
# moths_p_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

moths_p_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
moths_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

moths_p_rar_nort_priors <- c(
  prior(gamma(2, 1),      class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
moths_p_rar_nort_final <- brm(
  moths_p_rar_nort_bf_abun + moths_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$moths,
  prior  = moths_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
moths_p_rar_nort_final <- add_criterion(moths_p_rar_nort_final, "loo",
                                         moment_match = TRUE)
saveRDS(moths_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "moths_p_rar_nort_final.rds"))


#### noc_insc ----
# noc_insc_p_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

noc_insc_p_rar_nort_bf_abun <- bf(abundance  ~ 1, family = hurdle_lognormal())
noc_insc_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

noc_insc_p_rar_nort_priors <- c(
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(beta(1, 9),         class = hu,    resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

gc()
noc_insc_p_rar_nort_final <- brm(
  noc_insc_p_rar_nort_bf_abun + noc_insc_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$noc_insc,
  prior  = noc_insc_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
noc_insc_p_rar_nort_final <- add_criterion(noc_insc_p_rar_nort_final, "loo",
                                            moment_match = TRUE)
saveRDS(noc_insc_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "noc_insc_p_rar_nort_final.rds"))


#### sdlngs ----
# sdlngs_p_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

sdlngs_p_rar_nort_bf_abun <- bf(abundance  ~ PMeanIndex1_s, family = hurdle_lognormal())
sdlngs_p_rar_nort_bf_rich <- bf(rr_rich_mn ~ PMeanIndex1_s, family = gaussian())

sdlngs_p_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(normal(0, 0.3),   class = sigma, resp = abundance),
  prior(beta(2, 8),       class = hu,    resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.3), class = sigma, resp = rrrichmn)
)

gc()
sdlngs_p_rar_nort_final <- brm(
  sdlngs_p_rar_nort_bf_abun + sdlngs_p_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_pasture$sdlngs,
  prior  = sdlngs_p_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
sdlngs_p_rar_nort_final <- add_criterion(sdlngs_p_rar_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(sdlngs_p_rar_nort_final,
        here("Output", "Models", "models_stepwise", "sdlngs_p_rar_nort_final.rds"))


###############################################################################
## SECTION 3 — PASTURE / rr_rich_mn / WITH RegTime
## Starting model: PMeanIndex1  ~ R_RegTime_s
##                 PDeltaIndex1 ~ R_RegTime_s
##                 abundance    ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s
##                 rr_rich_mn   ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s
##                                + abundance_s
###############################################################################

### Pasture / rar / rt ----

#### ants ----
# ants_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

ants_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s, family = gaussian())
ants_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_p_rar_rt_bf_abun <- bf(abundance    ~ PMeanIndex1_s, family = negbinomial())
ants_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ PMeanIndex1_s, family = gaussian())

ants_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

gc()
ants_p_rar_rt_final <- brm(
  ants_p_rar_rt_bf_idx1 + ants_p_rar_rt_bf_idx2 +
    ants_p_rar_rt_bf_abun + ants_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$ants,
  prior  = ants_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
ants_p_rar_rt_final <- add_criterion(ants_p_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(ants_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "ants_p_rar_rt_final.rds"))


#### bats ----
# bats_p_rar_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s, rr_rich_mn ~ abundance_s

bats_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s, family = gaussian())
bats_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_p_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
bats_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ R_RegTime_s,  family = gaussian())

bats_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(gamma(4, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
bats_p_rar_rt_final <- brm(
  bats_p_rar_rt_bf_idx1 + bats_p_rar_rt_bf_idx2 +
    bats_p_rar_rt_bf_abun + bats_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$bats,
  prior  = bats_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bats_p_rar_rt_final <- add_criterion(bats_p_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bats_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "bats_p_rar_rt_final.rds"))


#### bact ----
# bact_p_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  abundance ~ PDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

bact_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s, family = gaussian())
bact_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_p_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = lognormal())
bact_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

bact_p_rar_rt_priors <- c(
  prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)

gc()
bact_p_rar_rt_final <- brm(
  bact_p_rar_rt_bf_idx1 + bact_p_rar_rt_bf_idx2 +
    bact_p_rar_rt_bf_abun + bact_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$bact,
  prior  = bact_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bact_p_rar_rt_final <- add_criterion(bact_p_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bact_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "bact_p_rar_rt_final.rds"))


#### bees ----
# bees_p_rar_rt: selected_step = 6
# Removed 6 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s, rr_rich_mn ~ abundance_s

bees_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s, family = gaussian())
bees_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_p_rar_rt_bf_abun <- bf(abundance    ~ R_RegTime_s,  family = negbinomial())
bees_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

bees_p_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(4, 0.5),    class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
bees_p_rar_rt_final <- brm(
  bees_p_rar_rt_bf_idx1 + bees_p_rar_rt_bf_idx2 +
    bees_p_rar_rt_bf_abun + bees_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$bees,
  prior  = bees_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bees_p_rar_rt_final <- add_criterion(bees_p_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bees_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "bees_p_rar_rt_final.rds"))


#### dbtl ----
# dbtl_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

dbtl_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,  family = gaussian())
dbtl_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
dbtl_p_rar_rt_bf_abun <- bf(abundance    ~ PMeanIndex1_s, family = negbinomial())
dbtl_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ R_RegTime_s,  family = gaussian())

dbtl_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(gamma(3, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(2), class = sigma, resp = rrrichmn)
)

gc()
dbtl_p_rar_rt_final <- brm(
  dbtl_p_rar_rt_bf_idx1 + dbtl_p_rar_rt_bf_idx2 +
    dbtl_p_rar_rt_bf_abun + dbtl_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$dbtl,
  prior  = dbtl_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
dbtl_p_rar_rt_final <- add_criterion(dbtl_p_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(dbtl_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "dbtl_p_rar_rt_final.rds"))


#### sbtl ----
# sbtl_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ abundance_s

sbtl_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,  family = gaussian())
sbtl_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
sbtl_p_rar_rt_bf_abun <- bf(abundance    ~ PMeanIndex1_s, family = negbinomial())
sbtl_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ PDeltaIndex1_s, family = gaussian())

sbtl_p_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(4, 0.5),    class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)

gc()
sbtl_p_rar_rt_final <- brm(
  sbtl_p_rar_rt_bf_idx1 + sbtl_p_rar_rt_bf_idx2 +
    sbtl_p_rar_rt_bf_abun + sbtl_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$sbtl,
  prior  = sbtl_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
sbtl_p_rar_rt_final <- add_criterion(sbtl_p_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(sbtl_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "sbtl_p_rar_rt_final.rds"))


#### frogs ----
# frogs_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

frogs_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,  family = gaussian())
frogs_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
frogs_p_rar_rt_bf_abun <- bf(abundance    ~ PDeltaIndex1_s, family = negbinomial())
frogs_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ R_RegTime_s,  family = gaussian())

frogs_p_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(3, 0.5),    class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.7), class = sigma, resp = rrrichmn)
)

gc()
frogs_p_rar_rt_final <- brm(
  frogs_p_rar_rt_bf_idx1 + frogs_p_rar_rt_bf_idx2 +
    frogs_p_rar_rt_bf_abun + frogs_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$frogs,
  prior  = frogs_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
frogs_p_rar_rt_final <- add_criterion(frogs_p_rar_rt_final, "loo",
                                       moment_match = TRUE)
saveRDS(frogs_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "frogs_p_rar_rt_final.rds"))


#### f_birds ----
# f_birds_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  abundance ~ PDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ abundance_s

f_birds_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,
                                 family = gaussian())
f_birds_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,
                                 family = gaussian())
f_birds_p_rar_rt_bf_abun <- bf(abundance    ~ 1,
                                 family = zero_inflated_negbinomial())
f_birds_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ PMeanIndex1_s + PDeltaIndex1_s,
                                 family = gaussian())

f_birds_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(gamma(4, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
f_birds_p_rar_rt_final <- brm(
  f_birds_p_rar_rt_bf_idx1 + f_birds_p_rar_rt_bf_idx2 +
    f_birds_p_rar_rt_bf_abun + f_birds_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$f_birds,
  prior  = f_birds_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
f_birds_p_rar_rt_final <- add_criterion(f_birds_p_rar_rt_final, "loo",
                                         moment_match = TRUE)
saveRDS(f_birds_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "f_birds_p_rar_rt_final.rds"))


#### g_birds ----
# g_birds_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  abundance ~ PDeltaIndex1_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s

g_birds_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,
                                 family = gaussian())
g_birds_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,
                                 family = gaussian())
g_birds_p_rar_rt_bf_abun <- bf(abundance    ~ 1,
                                 family = zero_inflated_negbinomial())
g_birds_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ R_RegTime_s + abundance_s,
                                 family = gaussian())

g_birds_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
g_birds_p_rar_rt_final <- brm(
  g_birds_p_rar_rt_bf_idx1 + g_birds_p_rar_rt_bf_idx2 +
    g_birds_p_rar_rt_bf_abun + g_birds_p_rar_rt_bf_rich + set_rescor(FALSE),
  data    = data_pasture$g_birds,
  prior   = g_birds_p_rar_rt_priors,
  chains  = 4, cores = 4, iter = 2000,
  control = list(adapt_delta = 0.9)
)
g_birds_p_rar_rt_final <- add_criterion(g_birds_p_rar_rt_final, "loo",
                                         moment_match = TRUE)
saveRDS(g_birds_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "g_birds_p_rar_rt_final.rds"))


#### g_mmls ----
# g_mmls_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s

g_mmls_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,
                                family = gaussian())
g_mmls_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,
                                family = gaussian())
g_mmls_p_rar_rt_bf_abun <- bf(abundance    ~ PMeanIndex1_s,
                                family = zero_inflated_negbinomial())
g_mmls_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ abundance_s,
                                family = gaussian())

g_mmls_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(gamma(3, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
g_mmls_p_rar_rt_final <- brm(
  g_mmls_p_rar_rt_bf_idx1 + g_mmls_p_rar_rt_bf_idx2 +
    g_mmls_p_rar_rt_bf_abun + g_mmls_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$g_mmls,
  prior  = g_mmls_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
g_mmls_p_rar_rt_final <- add_criterion(g_mmls_p_rar_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(g_mmls_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "g_mmls_p_rar_rt_final.rds"))


#### ll_art ----
# ll_art_p_rar_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ PMeanIndex1_s,
#                  rr_rich_mn ~ PDeltaIndex1_s, rr_rich_mn ~ abundance_s

ll_art_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,  family = gaussian())
ll_art_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
ll_art_p_rar_rt_bf_abun <- bf(abundance    ~ PMeanIndex1_s, family = negbinomial())
ll_art_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,             family = gaussian())

ll_art_p_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(gamma(8, 1),    class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
ll_art_p_rar_rt_final <- brm(
  ll_art_p_rar_rt_bf_idx1 + ll_art_p_rar_rt_bf_idx2 +
    ll_art_p_rar_rt_bf_abun + ll_art_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$ll_art,
  prior  = ll_art_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
ll_art_p_rar_rt_final <- add_criterion(ll_art_p_rar_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(ll_art_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "ll_art_p_rar_rt_final.rds"))


#### moths ----
# moths_p_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  abundance ~ PDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

moths_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s, family = gaussian())
moths_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
moths_p_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
moths_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

moths_p_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = PDeltaIndex1),
  prior(gamma(8, 1),      class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
moths_p_rar_rt_final <- brm(
  moths_p_rar_rt_bf_idx1 + moths_p_rar_rt_bf_idx2 +
    moths_p_rar_rt_bf_abun + moths_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$moths,
  prior  = moths_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
moths_p_rar_rt_final <- add_criterion(moths_p_rar_rt_final, "loo",
                                       moment_match = TRUE)
saveRDS(moths_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "moths_p_rar_rt_final.rds"))


#### noc_insc ----
# noc_insc_p_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ PMeanIndex1_s,
#                  abundance ~ PDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ PMeanIndex1_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

noc_insc_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s, family = gaussian())
noc_insc_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
noc_insc_p_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = hurdle_lognormal())
noc_insc_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

noc_insc_p_rar_rt_priors <- c(
  prior(normal(0, 1),       class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),       class = b,     resp = PDeltaIndex1),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

gc()
noc_insc_p_rar_rt_final <- brm(
  noc_insc_p_rar_rt_bf_idx1 + noc_insc_p_rar_rt_bf_idx2 +
    noc_insc_p_rar_rt_bf_abun + noc_insc_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$noc_insc,
  prior  = noc_insc_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
noc_insc_p_rar_rt_final <- add_criterion(noc_insc_p_rar_rt_final, "loo",
                                          moment_match = TRUE)
saveRDS(noc_insc_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "noc_insc_p_rar_rt_final.rds"))


#### sdlngs ----
# sdlngs_p_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ PMeanIndex1_s, abundance ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ PDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

sdlngs_p_rar_rt_bf_idx1 <- bf(PMeanIndex1  ~ R_RegTime_s,  family = gaussian())
sdlngs_p_rar_rt_bf_idx2 <- bf(PDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
sdlngs_p_rar_rt_bf_abun <- bf(abundance    ~ R_RegTime_s,
                                family = zero_inflated_negbinomial())
sdlngs_p_rar_rt_bf_rich <- bf(rr_rich_mn   ~ PMeanIndex1_s, family = gaussian())

sdlngs_p_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = PMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = PDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(4, 0.5),    class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.3), class = sigma, resp = rrrichmn)
)

gc()
sdlngs_p_rar_rt_final <- brm(
  sdlngs_p_rar_rt_bf_idx1 + sdlngs_p_rar_rt_bf_idx2 +
    sdlngs_p_rar_rt_bf_abun + sdlngs_p_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_pasture$sdlngs,
  prior  = sdlngs_p_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
sdlngs_p_rar_rt_final <- add_criterion(sdlngs_p_rar_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(sdlngs_p_rar_rt_final,
        here("Output", "Models", "models_stepwise", "sdlngs_p_rar_rt_final.rds"))


###############################################################################
## SECTION 4a — CACAO / rr_rich_mn / NO RegTime
## Starting model: abundance  ~ CMeanIndex1_s + CDeltaIndex1_s
##                 rr_rich_mn ~ CMeanIndex1_s + CDeltaIndex1_s + abundance_s
###############################################################################

### Cacao / rar / nort ----

#### ants ----
# ants_c_rar_nort: selected_step = 4
# Removed 4 paths: abundance ~ CMeanIndex1_s, rr_rich_mn ~ CMeanIndex1_s,
#                  rr_rich_mn ~ CDeltaIndex1_s, rr_rich_mn ~ abundance_s

ants_c_rar_nort_bf_abun <- bf(abundance  ~ CDeltaIndex1_s, family = poisson())
ants_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1,              family = gaussian())

ants_c_rar_nort_priors <- c(
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

gc()
ants_c_rar_nort_final <- brm(
  ants_c_rar_nort_bf_abun + ants_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ants,
  prior  = ants_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
ants_c_rar_nort_final <- add_criterion(ants_c_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(ants_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "ants_c_rar_nort_final.rds"))


#### bats ----
# bats_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

bats_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
bats_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

bats_c_rar_nort_priors <- c(
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
bats_c_rar_nort_final <- brm(
  bats_c_rar_nort_bf_abun + bats_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bats,
  prior  = bats_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bats_c_rar_nort_final <- add_criterion(bats_c_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bats_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "bats_c_rar_nort_final.rds"))


#### bact ----
# bact_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

bact_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = lognormal())
bact_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

bact_c_rar_nort_priors <- c(
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)

gc()
bact_c_rar_nort_final <- brm(
  bact_c_rar_nort_bf_abun + bact_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bact,
  prior  = bact_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bact_c_rar_nort_final <- add_criterion(bact_c_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bact_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "bact_c_rar_nort_final.rds"))


#### bees ----
# bees_c_rar_nort: selected_step = 4
# Removed 4 paths: abundance ~ CDeltaIndex1_s, rr_rich_mn ~ CMeanIndex1_s,
#                  rr_rich_mn ~ CDeltaIndex1_s, rr_rich_mn ~ abundance_s

bees_c_rar_nort_bf_abun <- bf(abundance  ~ CMeanIndex1_s, family = negbinomial())
bees_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1,             family = gaussian())

bees_c_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(1.5, 0.5),  class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
bees_c_rar_nort_final <- brm(
  bees_c_rar_nort_bf_abun + bees_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bees,
  prior  = bees_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bees_c_rar_nort_final <- add_criterion(bees_c_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bees_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "bees_c_rar_nort_final.rds"))


#### dbtl ----
# dbtl_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

dbtl_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
dbtl_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

dbtl_c_rar_nort_priors <- c(
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(exponential(2), class = sigma, resp = rrrichmn)
)

gc()
dbtl_c_rar_nort_final <- brm(
  dbtl_c_rar_nort_bf_abun + dbtl_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$dbtl,
  prior  = dbtl_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
dbtl_c_rar_nort_final <- add_criterion(dbtl_c_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(dbtl_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "dbtl_c_rar_nort_final.rds"))


#### sbtl ----
# sbtl_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

sbtl_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
sbtl_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

sbtl_c_rar_nort_priors <- c(
  prior(gamma(1, 0.5),    class = shape, resp = abundance),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)

gc()
sbtl_c_rar_nort_final <- brm(
  sbtl_c_rar_nort_bf_abun + sbtl_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sbtl,
  prior  = sbtl_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
sbtl_c_rar_nort_final <- add_criterion(sbtl_c_rar_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(sbtl_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "sbtl_c_rar_nort_final.rds"))


#### frogs ----
# frogs_c_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ CDeltaIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

frogs_c_rar_nort_bf_abun <- bf(abundance  ~ CMeanIndex1_s, family = negbinomial())
frogs_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ CMeanIndex1_s, family = gaussian())

frogs_c_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(1.5, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.7), class = sigma, resp = rrrichmn)
)

gc()
frogs_c_rar_nort_final <- brm(
  frogs_c_rar_nort_bf_abun + frogs_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$frogs,
  prior  = frogs_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
frogs_c_rar_nort_final <- add_criterion(frogs_c_rar_nort_final, "loo",
                                         moment_match = TRUE)
saveRDS(frogs_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "frogs_c_rar_nort_final.rds"))


#### f_birds ----
# f_birds_c_rar_nort: selected_step = 4
# Removed 4 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s

f_birds_c_rar_nort_bf_abun <- bf(abundance  ~ 1,           family = zero_inflated_negbinomial())
f_birds_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ abundance_s, family = gaussian())

f_birds_c_rar_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8),    class = zi,    resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
f_birds_c_rar_nort_final <- brm(
  f_birds_c_rar_nort_bf_abun + f_birds_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$f_birds,
  prior  = f_birds_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
f_birds_c_rar_nort_final <- add_criterion(f_birds_c_rar_nort_final, "loo",
                                           moment_match = TRUE)
saveRDS(f_birds_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "f_birds_c_rar_nort_final.rds"))


#### g_birds ----
# g_birds_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

g_birds_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = zero_inflated_negbinomial())
g_birds_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

g_birds_c_rar_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4),    class = zi,    resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
g_birds_c_rar_nort_final <- brm(
  g_birds_c_rar_nort_bf_abun + g_birds_c_rar_nort_bf_rich + set_rescor(FALSE),
  data    = data_cacao$g_birds,
  prior   = g_birds_c_rar_nort_priors,
  chains  = 4, cores = 4, iter = 2000,
  control = list(adapt_delta = 0.9)
)
g_birds_c_rar_nort_final <- add_criterion(g_birds_c_rar_nort_final, "loo",
                                           moment_match = TRUE)
saveRDS(g_birds_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "g_birds_c_rar_nort_final.rds"))


#### g_mmls ----
# g_mmls_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

g_mmls_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = zero_inflated_negbinomial())
g_mmls_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

g_mmls_c_rar_nort_priors <- c(
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(exponential(1),  class = sigma, resp = rrrichmn)
)

gc()
g_mmls_c_rar_nort_final <- brm(
  g_mmls_c_rar_nort_bf_abun + g_mmls_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$g_mmls,
  prior  = g_mmls_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
g_mmls_c_rar_nort_final <- add_criterion(g_mmls_c_rar_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(g_mmls_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "g_mmls_c_rar_nort_final.rds"))


#### ll_art ----
# ll_art_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

ll_art_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = negbinomial())
ll_art_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

ll_art_c_rar_nort_priors <- c(
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
ll_art_c_rar_nort_final <- brm(
  ll_art_c_rar_nort_bf_abun + ll_art_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ll_art,
  prior  = ll_art_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
ll_art_c_rar_nort_final <- add_criterion(ll_art_c_rar_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(ll_art_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "ll_art_c_rar_nort_final.rds"))


#### moths ----
# moths_c_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ CDeltaIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

moths_c_rar_nort_bf_abun <- bf(abundance  ~ CMeanIndex1_s, family = negbinomial())
moths_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ CMeanIndex1_s, family = gaussian())

moths_c_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(1, 0.5),    class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
moths_c_rar_nort_final <- brm(
  moths_c_rar_nort_bf_abun + moths_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$moths,
  prior  = moths_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
moths_c_rar_nort_final <- add_criterion(moths_c_rar_nort_final, "loo",
                                         moment_match = TRUE)
saveRDS(moths_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "moths_c_rar_nort_final.rds"))


#### noc_insc ----
# noc_insc_c_rar_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

noc_insc_c_rar_nort_bf_abun <- bf(abundance  ~ 1, family = hurdle_lognormal())
noc_insc_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ 1, family = gaussian())

noc_insc_c_rar_nort_priors <- c(
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

gc()
noc_insc_c_rar_nort_final <- brm(
  noc_insc_c_rar_nort_bf_abun + noc_insc_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$noc_insc,
  prior  = noc_insc_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
noc_insc_c_rar_nort_final <- add_criterion(noc_insc_c_rar_nort_final, "loo",
                                            moment_match = TRUE)
saveRDS(noc_insc_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "noc_insc_c_rar_nort_final.rds"))


#### sdlngs ----
# sdlngs_c_rar_nort: selected_step = 3
# Removed 3 paths: abundance ~ CDeltaIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

sdlngs_c_rar_nort_bf_abun <- bf(abundance  ~ CMeanIndex1_s, family = zero_inflated_negbinomial())
sdlngs_c_rar_nort_bf_rich <- bf(rr_rich_mn ~ CMeanIndex1_s, family = gaussian())

sdlngs_c_rar_nort_priors <- c(
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(2, 0.5),    class = shape, resp = abundance),
  prior(beta(1, 7),       class = zi,    resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.3), class = sigma, resp = rrrichmn)
)

gc()
sdlngs_c_rar_nort_final <- brm(
  sdlngs_c_rar_nort_bf_abun + sdlngs_c_rar_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sdlngs,
  prior  = sdlngs_c_rar_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
sdlngs_c_rar_nort_final <- add_criterion(sdlngs_c_rar_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(sdlngs_c_rar_nort_final,
        here("Output", "Models", "models_stepwise", "sdlngs_c_rar_nort_final.rds"))


###############################################################################
## SECTION 4b — CACAO / rr_rich_mn / WITH RegTime
## Starting model: CMeanIndex1  ~ R_RegTime_s
##                 CDeltaIndex1 ~ R_RegTime_s
##                 abundance    ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s
##                 rr_rich_mn   ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s
##                                + abundance_s
###############################################################################

### Cacao / rar / rt ----

#### ants ----
# ants_c_rar_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ CMeanIndex1_s,
#                  rr_rich_mn ~ CDeltaIndex1_s, rr_rich_mn ~ abundance_s

ants_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,   family = gaussian())
ants_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,   family = gaussian())
ants_c_rar_rt_bf_abun <- bf(abundance    ~ CDeltaIndex1_s, family = poisson())
ants_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,              family = gaussian())

ants_c_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),   class = b,     resp = abundance),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

gc()
ants_c_rar_rt_final <- brm(
  ants_c_rar_rt_bf_idx1 + ants_c_rar_rt_bf_idx2 +
    ants_c_rar_rt_bf_abun + ants_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ants,
  prior  = ants_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
ants_c_rar_rt_final <- add_criterion(ants_c_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(ants_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "ants_c_rar_rt_final.rds"))


#### bats ----
# bats_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

bats_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
bats_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_c_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
bats_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

bats_c_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
bats_c_rar_rt_final <- brm(
  bats_c_rar_rt_bf_idx1 + bats_c_rar_rt_bf_idx2 +
    bats_c_rar_rt_bf_abun + bats_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bats,
  prior  = bats_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bats_c_rar_rt_final <- add_criterion(bats_c_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bats_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "bats_c_rar_rt_final.rds"))


#### bact ----
# bact_c_rar_rt: selected_step = 1
# Removed 1 path: rr_rich_mn ~ R_RegTime_s

bact_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
bact_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_c_rar_rt_bf_abun <- bf(abundance    ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s,
                              family = lognormal())
bact_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ CMeanIndex1_s + CDeltaIndex1_s + abundance_s,
                              family = gaussian())

bact_c_rar_rt_priors <- c(
  prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),       class = b,     resp = abundance),
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(normal(0, 1),       class = b,     resp = rrrichmn),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)

gc()
bact_c_rar_rt_final <- brm(
  bact_c_rar_rt_bf_idx1 + bact_c_rar_rt_bf_idx2 +
    bact_c_rar_rt_bf_abun + bact_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bact,
  prior  = bact_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bact_c_rar_rt_final <- add_criterion(bact_c_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bact_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "bact_c_rar_rt_final.rds"))


#### bees ----
# bees_c_rar_rt: selected_step = 6
# Removed 6 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ CMeanIndex1_s,
#                  rr_rich_mn ~ CDeltaIndex1_s, rr_rich_mn ~ abundance_s

bees_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
bees_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_c_rar_rt_bf_abun <- bf(abundance    ~ R_RegTime_s,  family = negbinomial())
bees_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

bees_c_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(1.5, 0.5),  class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
bees_c_rar_rt_final <- brm(
  bees_c_rar_rt_bf_idx1 + bees_c_rar_rt_bf_idx2 +
    bees_c_rar_rt_bf_abun + bees_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bees,
  prior  = bees_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bees_c_rar_rt_final <- add_criterion(bees_c_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bees_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "bees_c_rar_rt_final.rds"))


#### dbtl ----
# dbtl_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

dbtl_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
dbtl_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_c_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
dbtl_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

dbtl_c_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(exponential(2), class = sigma, resp = rrrichmn)
)

gc()
dbtl_c_rar_rt_final <- brm(
  dbtl_c_rar_rt_bf_idx1 + dbtl_c_rar_rt_bf_idx2 +
    dbtl_c_rar_rt_bf_abun + dbtl_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$dbtl,
  prior  = dbtl_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
dbtl_c_rar_rt_final <- add_criterion(dbtl_c_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(dbtl_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "dbtl_c_rar_rt_final.rds"))


#### sbtl ----
# sbtl_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

sbtl_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
sbtl_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_c_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
sbtl_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

sbtl_c_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5),    class = shape, resp = abundance),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)

gc()
sbtl_c_rar_rt_final <- brm(
  sbtl_c_rar_rt_bf_idx1 + sbtl_c_rar_rt_bf_idx2 +
    sbtl_c_rar_rt_bf_abun + sbtl_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sbtl,
  prior  = sbtl_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
sbtl_c_rar_rt_final <- add_criterion(sbtl_c_rar_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(sbtl_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "sbtl_c_rar_rt_final.rds"))


#### frogs ----
# frogs_c_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

frogs_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,  family = gaussian())
frogs_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
frogs_c_rar_rt_bf_abun <- bf(abundance    ~ CMeanIndex1_s, family = negbinomial())
frogs_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ CMeanIndex1_s, family = gaussian())

frogs_c_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(1.5, 0.5),  class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.7), class = sigma, resp = rrrichmn)
)

gc()
frogs_c_rar_rt_final <- brm(
  frogs_c_rar_rt_bf_idx1 + frogs_c_rar_rt_bf_idx2 +
    frogs_c_rar_rt_bf_abun + frogs_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$frogs,
  prior  = frogs_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
frogs_c_rar_rt_final <- add_criterion(frogs_c_rar_rt_final, "loo",
                                       moment_match = TRUE)
saveRDS(frogs_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "frogs_c_rar_rt_final.rds"))


#### f_birds ----
# f_birds_c_rar_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s

f_birds_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                 family = gaussian())
f_birds_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                 family = gaussian())
f_birds_c_rar_rt_bf_abun <- bf(abundance    ~ 1,
                                 family = zero_inflated_negbinomial())
f_birds_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ abundance_s,
                                 family = gaussian())

f_birds_c_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(beta(2, 8),     class = zi,    resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
f_birds_c_rar_rt_final <- brm(
  f_birds_c_rar_rt_bf_idx1 + f_birds_c_rar_rt_bf_idx2 +
    f_birds_c_rar_rt_bf_abun + f_birds_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$f_birds,
  prior  = f_birds_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
f_birds_c_rar_rt_final <- add_criterion(f_birds_c_rar_rt_final, "loo",
                                         moment_match = TRUE)
saveRDS(f_birds_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "f_birds_c_rar_rt_final.rds"))


#### g_birds ----
# g_birds_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

g_birds_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                 family = gaussian())
g_birds_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                 family = gaussian())
g_birds_c_rar_rt_bf_abun <- bf(abundance    ~ 1,
                                 family = zero_inflated_negbinomial())
g_birds_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,
                                 family = gaussian())

g_birds_c_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(beta(5, 4),     class = zi,    resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
g_birds_c_rar_rt_final <- brm(
  g_birds_c_rar_rt_bf_idx1 + g_birds_c_rar_rt_bf_idx2 +
    g_birds_c_rar_rt_bf_abun + g_birds_c_rar_rt_bf_rich + set_rescor(FALSE),
  data    = data_cacao$g_birds,
  prior   = g_birds_c_rar_rt_priors,
  chains  = 4, cores = 4, iter = 2000,
  control = list(adapt_delta = 0.9)
)
g_birds_c_rar_rt_final <- add_criterion(g_birds_c_rar_rt_final, "loo",
                                         moment_match = TRUE)
saveRDS(g_birds_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "g_birds_c_rar_rt_final.rds"))


#### g_mmls ----
# g_mmls_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

g_mmls_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                family = gaussian())
g_mmls_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                family = gaussian())
g_mmls_c_rar_rt_bf_abun <- bf(abundance    ~ 1,
                                family = zero_inflated_negbinomial())
g_mmls_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,
                                family = gaussian())

g_mmls_c_rar_rt_priors <- c(
  prior(normal(0, 1),    class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),    class = b,     resp = CDeltaIndex1),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(exponential(1),  class = sigma, resp = rrrichmn)
)

gc()
g_mmls_c_rar_rt_final <- brm(
  g_mmls_c_rar_rt_bf_idx1 + g_mmls_c_rar_rt_bf_idx2 +
    g_mmls_c_rar_rt_bf_abun + g_mmls_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$g_mmls,
  prior  = g_mmls_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
g_mmls_c_rar_rt_final <- add_criterion(g_mmls_c_rar_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(g_mmls_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "g_mmls_c_rar_rt_final.rds"))


#### ll_art ----
# ll_art_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

ll_art_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
ll_art_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
ll_art_c_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
ll_art_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

ll_art_c_rar_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5),  class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gc()
ll_art_c_rar_rt_final <- brm(
  ll_art_c_rar_rt_bf_idx1 + ll_art_c_rar_rt_bf_idx2 +
    ll_art_c_rar_rt_bf_abun + ll_art_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ll_art,
  prior  = ll_art_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
ll_art_c_rar_rt_final <- add_criterion(ll_art_c_rar_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(ll_art_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "ll_art_c_rar_rt_final.rds"))


#### moths ----
# moths_c_rar_rt: selected_step = 6
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

moths_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,  family = gaussian())
moths_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
moths_c_rar_rt_bf_abun <- bf(abundance    ~ CMeanIndex1_s, family = negbinomial())
moths_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ CMeanIndex1_s, family = gaussian())

moths_c_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(1, 0.5),    class = shape, resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

gc()
moths_c_rar_rt_final <- brm(
  moths_c_rar_rt_bf_idx1 + moths_c_rar_rt_bf_idx2 +
    moths_c_rar_rt_bf_abun + moths_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$moths,
  prior  = moths_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
moths_c_rar_rt_final <- add_criterion(moths_c_rar_rt_final, "loo",
                                       moment_match = TRUE)
saveRDS(moths_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "moths_c_rar_rt_final.rds"))


#### noc_insc ----
# noc_insc_c_rar_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, rr_rich_mn ~ R_RegTime_s,
#                  rr_rich_mn ~ CMeanIndex1_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

noc_insc_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
noc_insc_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
noc_insc_c_rar_rt_bf_abun <- bf(abundance    ~ 1,            family = hurdle_lognormal())
noc_insc_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ 1,            family = gaussian())

noc_insc_c_rar_rt_priors <- c(
  prior(normal(0, 1),       class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),       class = b,     resp = CDeltaIndex1),
  prior(normal(0, 0.5),     class = sigma, resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

gc()
noc_insc_c_rar_rt_final <- brm(
  noc_insc_c_rar_rt_bf_idx1 + noc_insc_c_rar_rt_bf_idx2 +
    noc_insc_c_rar_rt_bf_abun + noc_insc_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$noc_insc,
  prior  = noc_insc_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
noc_insc_c_rar_rt_final <- add_criterion(noc_insc_c_rar_rt_final, "loo",
                                          moment_match = TRUE)
saveRDS(noc_insc_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "noc_insc_c_rar_rt_final.rds"))


#### sdlngs ----
# sdlngs_c_rar_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ R_RegTime_s, rr_rich_mn ~ CDeltaIndex1_s,
#                  rr_rich_mn ~ abundance_s

sdlngs_c_rar_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,  family = gaussian())
sdlngs_c_rar_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
sdlngs_c_rar_rt_bf_abun <- bf(abundance    ~ CMeanIndex1_s,
                                family = zero_inflated_negbinomial())
sdlngs_c_rar_rt_bf_rich <- bf(rr_rich_mn   ~ CMeanIndex1_s, family = gaussian())

sdlngs_c_rar_rt_priors <- c(
  prior(normal(0, 1),     class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),     class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),     class = b,     resp = abundance),
  prior(gamma(2, 0.5),    class = shape, resp = abundance),
  prior(beta(1, 7),       class = zi,    resp = abundance),
  prior(normal(0, 1),     class = b,     resp = rrrichmn),
  prior(exponential(0.3), class = sigma, resp = rrrichmn)
)

gc()
sdlngs_c_rar_rt_final <- brm(
  sdlngs_c_rar_rt_bf_idx1 + sdlngs_c_rar_rt_bf_idx2 +
    sdlngs_c_rar_rt_bf_abun + sdlngs_c_rar_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sdlngs,
  prior  = sdlngs_c_rar_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
sdlngs_c_rar_rt_final <- add_criterion(sdlngs_c_rar_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(sdlngs_c_rar_rt_final,
        here("Output", "Models", "models_stepwise", "sdlngs_c_rar_rt_final.rds"))


###############################################################################
## SECTION 4c — CACAO / raw_rich / NO RegTime
## Starting model: abundance ~ CMeanIndex1_s + CDeltaIndex1_s
##                 raw_rich  ~ CMeanIndex1_s + CDeltaIndex1_s + abundance_s
###############################################################################

### Cacao / raw / nort ----

#### ants ----
# ants_c_raw_nort: selected_step = 3
# Removed 3 paths: abundance ~ CMeanIndex1_s, raw_rich ~ CMeanIndex1_s,
#                  raw_rich ~ CDeltaIndex1_s

ants_c_raw_nort_bf_abun <- bf(abundance ~ CDeltaIndex1_s, family = poisson())
ants_c_raw_nort_bf_rich <- bf(raw_rich  ~ abundance_s,    family = poisson())

ants_c_raw_nort_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

gc()
ants_c_raw_nort_final <- brm(
  ants_c_raw_nort_bf_abun + ants_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ants,
  prior  = ants_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
ants_c_raw_nort_final <- add_criterion(ants_c_raw_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(ants_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "ants_c_raw_nort_final.rds"))


#### bats ----
# bats_c_raw_nort: selected_step = 4
# Removed 4 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

bats_c_raw_nort_bf_abun <- bf(abundance ~ 1,           family = negbinomial())
bats_c_raw_nort_bf_rich <- bf(raw_rich  ~ abundance_s, family = poisson())

bats_c_raw_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich)
)

gc()
bats_c_raw_nort_final <- brm(
  bats_c_raw_nort_bf_abun + bats_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bats,
  prior  = bats_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bats_c_raw_nort_final <- add_criterion(bats_c_raw_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bats_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "bats_c_raw_nort_final.rds"))


#### bact ----
# bact_c_raw_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

bact_c_raw_nort_bf_abun <- bf(abundance ~ 1, family = lognormal())
bact_c_raw_nort_bf_rich <- bf(raw_rich  ~ 1, family = negbinomial())

bact_c_raw_nort_priors <- c(
  prior(normal(0, 0.5),  class = sigma, resp = abundance),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)

gc()
bact_c_raw_nort_final <- brm(
  bact_c_raw_nort_bf_abun + bact_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bact,
  prior  = bact_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bact_c_raw_nort_final <- add_criterion(bact_c_raw_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bact_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "bact_c_raw_nort_final.rds"))


#### bees ----
# bees_c_raw_nort: selected_step = 3
# Removed 3 paths: abundance ~ CDeltaIndex1_s, raw_rich ~ CMeanIndex1_s,
#                  raw_rich ~ CDeltaIndex1_s

bees_c_raw_nort_bf_abun <- bf(abundance ~ CMeanIndex1_s, family = negbinomial())
bees_c_raw_nort_bf_rich <- bf(raw_rich  ~ abundance_s,   family = negbinomial())

bees_c_raw_nort_priors <- c(
  prior(normal(0, 1),    class = b,     resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),    class = b,     resp = rawrich),
  prior(gamma(3, 0.5),   class = shape, resp = rawrich)
)

gc()
bees_c_raw_nort_final <- brm(
  bees_c_raw_nort_bf_abun + bees_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bees,
  prior  = bees_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
bees_c_raw_nort_final <- add_criterion(bees_c_raw_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(bees_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "bees_c_raw_nort_final.rds"))


#### dbtl ----
# dbtl_c_raw_nort: selected_step = 4
# Removed 4 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

dbtl_c_raw_nort_bf_abun <- bf(abundance ~ 1,           family = negbinomial())
dbtl_c_raw_nort_bf_rich <- bf(raw_rich  ~ abundance_s, family = poisson())

dbtl_c_raw_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich)
)

gc()
dbtl_c_raw_nort_final <- brm(
  dbtl_c_raw_nort_bf_abun + dbtl_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$dbtl,
  prior  = dbtl_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
dbtl_c_raw_nort_final <- add_criterion(dbtl_c_raw_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(dbtl_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "dbtl_c_raw_nort_final.rds"))


#### sbtl ----
# sbtl_c_raw_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

sbtl_c_raw_nort_bf_abun <- bf(abundance ~ 1, family = negbinomial())
sbtl_c_raw_nort_bf_rich <- bf(raw_rich  ~ 1, family = negbinomial())

sbtl_c_raw_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)

gc()
sbtl_c_raw_nort_final <- brm(
  sbtl_c_raw_nort_bf_abun + sbtl_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sbtl,
  prior  = sbtl_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
sbtl_c_raw_nort_final <- add_criterion(sbtl_c_raw_nort_final, "loo",
                                        moment_match = TRUE)
saveRDS(sbtl_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "sbtl_c_raw_nort_final.rds"))


#### frogs ----
# frogs_c_raw_nort: selected_step = 3
# Removed 3 paths: abundance ~ CDeltaIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

frogs_c_raw_nort_bf_abun <- bf(abundance ~ CMeanIndex1_s, family = negbinomial())
frogs_c_raw_nort_bf_rich <- bf(raw_rich  ~ CMeanIndex1_s, family = poisson())

frogs_c_raw_nort_priors <- c(
  prior(normal(0, 1),    class = b,     resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),    class = b,     resp = rawrich)
)

gc()
frogs_c_raw_nort_final <- brm(
  frogs_c_raw_nort_bf_abun + frogs_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$frogs,
  prior  = frogs_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
frogs_c_raw_nort_final <- add_criterion(frogs_c_raw_nort_final, "loo",
                                         moment_match = TRUE)
saveRDS(frogs_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "frogs_c_raw_nort_final.rds"))


#### f_birds ----
# f_birds_c_raw_nort: selected_step = 4
# Removed 4 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

f_birds_c_raw_nort_bf_abun <- bf(abundance ~ 1,
                                   family = zero_inflated_negbinomial())
f_birds_c_raw_nort_bf_rich <- bf(raw_rich  ~ abundance_s,
                                   family = zero_inflated_negbinomial())

f_birds_c_raw_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8),    class = zi,    resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich),
  prior(gamma(8, 1),   class = shape, resp = rawrich),
  prior(beta(2, 8),    class = zi,    resp = rawrich)
)

gc()
f_birds_c_raw_nort_final <- brm(
  f_birds_c_raw_nort_bf_abun + f_birds_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$f_birds,
  prior  = f_birds_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
f_birds_c_raw_nort_final <- add_criterion(f_birds_c_raw_nort_final, "loo",
                                           moment_match = TRUE)
saveRDS(f_birds_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "f_birds_c_raw_nort_final.rds"))


#### g_birds ----
# g_birds_c_raw_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

g_birds_c_raw_nort_bf_abun <- bf(abundance ~ 1,
                                   family = zero_inflated_negbinomial())
g_birds_c_raw_nort_bf_rich <- bf(raw_rich  ~ 1,
                                   family = zero_inflated_poisson())

g_birds_c_raw_nort_priors <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4),    class = zi,    resp = abundance),
  prior(beta(5, 4),    class = zi,    resp = rawrich)
)

gc()
g_birds_c_raw_nort_final <- brm(
  g_birds_c_raw_nort_bf_abun + g_birds_c_raw_nort_bf_rich + set_rescor(FALSE),
  data    = data_cacao$g_birds,
  prior   = g_birds_c_raw_nort_priors,
  chains  = 4, cores = 4, iter = 2000,
  control = list(adapt_delta = 0.9)
)
g_birds_c_raw_nort_final <- add_criterion(g_birds_c_raw_nort_final, "loo",
                                           moment_match = TRUE)
saveRDS(g_birds_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "g_birds_c_raw_nort_final.rds"))


#### g_mmls ----
# g_mmls_c_raw_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

g_mmls_c_raw_nort_bf_abun <- bf(abundance ~ 1,
                                  family = zero_inflated_negbinomial())
g_mmls_c_raw_nort_bf_rich <- bf(raw_rich  ~ 1,
                                  family = zero_inflated_poisson())

g_mmls_c_raw_nort_priors <- c(
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8),      class = zi,    resp = rawrich)
)

gc()
g_mmls_c_raw_nort_final <- brm(
  g_mmls_c_raw_nort_bf_abun + g_mmls_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$g_mmls,
  prior  = g_mmls_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
g_mmls_c_raw_nort_final <- add_criterion(g_mmls_c_raw_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(g_mmls_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "g_mmls_c_raw_nort_final.rds"))


#### ll_art ----
# ll_art_c_raw_nort: selected_step = 4
# Removed 3 paths: abundance ~ CDeltaIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

ll_art_c_raw_nort_bf_abun <- bf(abundance ~ CMeanIndex1_s, family = negbinomial())
ll_art_c_raw_nort_bf_rich <- bf(raw_rich  ~ CMeanIndex1_s, family = negbinomial())

ll_art_c_raw_nort_priors <- c(
  prior(normal(0, 1),  class = b,     resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich),
  prior(gamma(10, 1),  class = shape, resp = rawrich)
)

gc()
ll_art_c_raw_nort_final <- brm(
  ll_art_c_raw_nort_bf_abun + ll_art_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ll_art,
  prior  = ll_art_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
ll_art_c_raw_nort_final <- add_criterion(ll_art_c_raw_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(ll_art_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "ll_art_c_raw_nort_final.rds"))


#### moths ----
# moths_c_raw_nort: selected_step = 3
# Removed 4 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

moths_c_raw_nort_bf_abun <- bf(abundance ~ 1,           family = negbinomial())
moths_c_raw_nort_bf_rich <- bf(raw_rich  ~ abundance_s, family = negbinomial())

moths_c_raw_nort_priors <- c(
  prior(gamma(1, 0.5),   class = shape, resp = abundance),
  prior(normal(0, 1),    class = b,     resp = rawrich),
  prior(gamma(8, 0.5),   class = shape, resp = rawrich)
)

gc()
moths_c_raw_nort_final <- brm(
  moths_c_raw_nort_bf_abun + moths_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$moths,
  prior  = moths_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
moths_c_raw_nort_final <- add_criterion(moths_c_raw_nort_final, "loo",
                                         moment_match = TRUE)
saveRDS(moths_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "moths_c_raw_nort_final.rds"))


#### noc_insc ----
# noc_insc_c_raw_nort: selected_step = 5
# Removed 5 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

noc_insc_c_raw_nort_bf_abun <- bf(abundance ~ 1, family = hurdle_lognormal())
noc_insc_c_raw_nort_bf_rich <- bf(raw_rich  ~ 1, family = negbinomial())

noc_insc_c_raw_nort_priors <- c(
  prior(normal(0, 0.3), class = sigma, resp = abundance),
  prior(gamma(12, 1),   class = shape, resp = rawrich)
)

gc()
noc_insc_c_raw_nort_final <- brm(
  noc_insc_c_raw_nort_bf_abun + noc_insc_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$noc_insc,
  prior  = noc_insc_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
noc_insc_c_raw_nort_final <- add_criterion(noc_insc_c_raw_nort_final, "loo",
                                            moment_match = TRUE)
saveRDS(noc_insc_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "noc_insc_c_raw_nort_final.rds"))


#### sdlngs ----
# sdlngs_c_raw_nort: selected_step = 3
# Removed 3 paths: abundance ~ CDeltaIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

sdlngs_c_raw_nort_bf_abun <- bf(abundance ~ CMeanIndex1_s,
                                  family = zero_inflated_negbinomial())
sdlngs_c_raw_nort_bf_rich <- bf(raw_rich  ~ CMeanIndex1_s,
                                  family = zero_inflated_negbinomial())

sdlngs_c_raw_nort_priors <- c(
  prior(normal(0, 1),  class = b,     resp = abundance),
  prior(gamma(2, 0.5), class = shape, resp = abundance),
  prior(beta(1, 7),    class = zi,    resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich),
  prior(gamma(8, 1),   class = shape, resp = rawrich),
  prior(beta(1, 7),    class = zi,    resp = rawrich)
)

gc()
sdlngs_c_raw_nort_final <- brm(
  sdlngs_c_raw_nort_bf_abun + sdlngs_c_raw_nort_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sdlngs,
  prior  = sdlngs_c_raw_nort_priors,
  chains = 4, cores = 4, iter = 2000
)
sdlngs_c_raw_nort_final <- add_criterion(sdlngs_c_raw_nort_final, "loo",
                                          moment_match = TRUE)
saveRDS(sdlngs_c_raw_nort_final,
        here("Output", "Models", "models_stepwise", "sdlngs_c_raw_nort_final.rds"))


###############################################################################
## SECTION 4d — CACAO / raw_rich / WITH RegTime
## Starting model: CMeanIndex1  ~ R_RegTime_s
##                 CDeltaIndex1 ~ R_RegTime_s
##                 abundance    ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s
##                 raw_rich     ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s
##                                + abundance_s
###############################################################################

### Cacao / raw / rt ----

#### ants ----
# ants_c_raw_rt: selected_step = 5
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  raw_rich ~ R_RegTime_s, raw_rich ~ CMeanIndex1_s,
#                  raw_rich ~ CDeltaIndex1_s, raw_rich ~ abundance_s
# (retained: abundance ~ CDeltaIndex1_s, raw_rich ~ abundance_s)
# Wait — retained: abundance_CDeltaIndex1_s + rawrich_abundance_s = 2 from 7

ants_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,   family = gaussian())
ants_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,   family = gaussian())
ants_c_raw_rt_bf_abun <- bf(abundance    ~ CDeltaIndex1_s, family = poisson())
ants_c_raw_rt_bf_rich <- bf(raw_rich     ~ abundance_s,    family = poisson())

ants_c_raw_rt_priors <- c(
  prior(normal(0, 1), class = b, resp = CMeanIndex1),
  prior(normal(0, 1), class = b, resp = CDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

gc()
ants_c_raw_rt_final <- brm(
  ants_c_raw_rt_bf_idx1 + ants_c_raw_rt_bf_idx2 +
    ants_c_raw_rt_bf_abun + ants_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ants,
  prior  = ants_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
ants_c_raw_rt_final <- add_criterion(ants_c_raw_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(ants_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "ants_c_raw_rt_final.rds"))


#### bats ----
# bats_c_raw_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

bats_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
bats_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_c_raw_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
bats_c_raw_rt_bf_rich <- bf(raw_rich     ~ abundance_s,  family = poisson())

bats_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich)
)

gc()
bats_c_raw_rt_final <- brm(
  bats_c_raw_rt_bf_idx1 + bats_c_raw_rt_bf_idx2 +
    bats_c_raw_rt_bf_abun + bats_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bats,
  prior  = bats_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bats_c_raw_rt_final <- add_criterion(bats_c_raw_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bats_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "bats_c_raw_rt_final.rds"))


#### bact ----
# bact_c_raw_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

bact_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
bact_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_c_raw_rt_bf_abun <- bf(abundance    ~ 1,            family = lognormal())
bact_c_raw_rt_bf_rich <- bf(raw_rich     ~ 1,            family = negbinomial())

bact_c_raw_rt_priors <- c(
  prior(normal(0, 1),    class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),    class = b,     resp = CDeltaIndex1),
  prior(normal(0, 0.5),  class = sigma, resp = abundance),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)

gc()
bact_c_raw_rt_final <- brm(
  bact_c_raw_rt_bf_idx1 + bact_c_raw_rt_bf_idx2 +
    bact_c_raw_rt_bf_abun + bact_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bact,
  prior  = bact_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bact_c_raw_rt_final <- add_criterion(bact_c_raw_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bact_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "bact_c_raw_rt_final.rds"))


#### bees ----
# bees_c_raw_rt: selected_step = 6
# Removed 6 paths: abundance ~ CMeanIndex1_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ R_RegTime_s, raw_rich ~ CMeanIndex1_s,
#                  raw_rich ~ CDeltaIndex1_s, raw_rich ~ abundance_s

bees_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
bees_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_c_raw_rt_bf_abun <- bf(abundance    ~ R_RegTime_s,  family = negbinomial())
bees_c_raw_rt_bf_rich <- bf(raw_rich     ~ 1,            family = negbinomial())

bees_c_raw_rt_priors <- c(
  prior(normal(0, 1),    class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),    class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),    class = b,     resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(gamma(3, 0.5),   class = shape, resp = rawrich)
)

gc()
bees_c_raw_rt_final <- brm(
  bees_c_raw_rt_bf_idx1 + bees_c_raw_rt_bf_idx2 +
    bees_c_raw_rt_bf_abun + bees_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$bees,
  prior  = bees_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
bees_c_raw_rt_final <- add_criterion(bees_c_raw_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(bees_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "bees_c_raw_rt_final.rds"))


#### dbtl ----
# dbtl_c_raw_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

dbtl_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
dbtl_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_c_raw_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
dbtl_c_raw_rt_bf_rich <- bf(raw_rich     ~ abundance_s,  family = poisson())

dbtl_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich)
)

gc()
dbtl_c_raw_rt_final <- brm(
  dbtl_c_raw_rt_bf_idx1 + dbtl_c_raw_rt_bf_idx2 +
    dbtl_c_raw_rt_bf_abun + dbtl_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$dbtl,
  prior  = dbtl_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
dbtl_c_raw_rt_final <- add_criterion(dbtl_c_raw_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(dbtl_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "dbtl_c_raw_rt_final.rds"))


#### sbtl ----
# sbtl_c_raw_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

sbtl_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
sbtl_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_c_raw_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
sbtl_c_raw_rt_bf_rich <- bf(raw_rich     ~ 1,            family = negbinomial())

sbtl_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)

gc()
sbtl_c_raw_rt_final <- brm(
  sbtl_c_raw_rt_bf_idx1 + sbtl_c_raw_rt_bf_idx2 +
    sbtl_c_raw_rt_bf_abun + sbtl_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sbtl,
  prior  = sbtl_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
sbtl_c_raw_rt_final <- add_criterion(sbtl_c_raw_rt_final, "loo",
                                      moment_match = TRUE)
saveRDS(sbtl_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "sbtl_c_raw_rt_final.rds"))


#### frogs ----
# frogs_c_raw_rt: selected_step = 5
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ R_RegTime_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

frogs_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,  family = gaussian())
frogs_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
frogs_c_raw_rt_bf_abun <- bf(abundance    ~ CMeanIndex1_s, family = negbinomial())
frogs_c_raw_rt_bf_rich <- bf(raw_rich     ~ CMeanIndex1_s, family = poisson())

frogs_c_raw_rt_priors <- c(
  prior(normal(0, 1),    class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),    class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),    class = b,     resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),    class = b,     resp = rawrich)
)

gc()
frogs_c_raw_rt_final <- brm(
  frogs_c_raw_rt_bf_idx1 + frogs_c_raw_rt_bf_idx2 +
    frogs_c_raw_rt_bf_abun + frogs_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$frogs,
  prior  = frogs_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
frogs_c_raw_rt_final <- add_criterion(frogs_c_raw_rt_final, "loo",
                                       moment_match = TRUE)
saveRDS(frogs_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "frogs_c_raw_rt_final.rds"))


#### f_birds ----
# f_birds_c_raw_rt: selected_step = 6
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

f_birds_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                 family = gaussian())
f_birds_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                 family = gaussian())
f_birds_c_raw_rt_bf_abun <- bf(abundance    ~ 1,
                                 family = zero_inflated_negbinomial())
f_birds_c_raw_rt_bf_rich <- bf(raw_rich     ~ abundance_s,
                                 family = zero_inflated_negbinomial())

f_birds_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8),    class = zi,    resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich),
  prior(gamma(8, 1),   class = shape, resp = rawrich),
  prior(beta(2, 8),    class = zi,    resp = rawrich)
)

gc()
f_birds_c_raw_rt_final <- brm(
  f_birds_c_raw_rt_bf_idx1 + f_birds_c_raw_rt_bf_idx2 +
    f_birds_c_raw_rt_bf_abun + f_birds_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$f_birds,
  prior  = f_birds_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
f_birds_c_raw_rt_final <- add_criterion(f_birds_c_raw_rt_final, "loo",
                                         moment_match = TRUE)
saveRDS(f_birds_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "f_birds_c_raw_rt_final.rds"))


#### g_birds ----
# g_birds_c_raw_rt: selected_step = 7
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

g_birds_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                 family = gaussian())
g_birds_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                 family = gaussian())
g_birds_c_raw_rt_bf_abun <- bf(abundance    ~ 1,
                                 family = zero_inflated_negbinomial())
g_birds_c_raw_rt_bf_rich <- bf(raw_rich     ~ 1,
                                 family = zero_inflated_poisson())

g_birds_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4),    class = zi,    resp = abundance),
  prior(beta(5, 4),    class = zi,    resp = rawrich)
)

gc()
g_birds_c_raw_rt_final <- brm(
  g_birds_c_raw_rt_bf_idx1 + g_birds_c_raw_rt_bf_idx2 +
    g_birds_c_raw_rt_bf_abun + g_birds_c_raw_rt_bf_rich + set_rescor(FALSE),
  data    = data_cacao$g_birds,
  prior   = g_birds_c_raw_rt_priors,
  chains  = 4, cores = 4, iter = 2000,
  control = list(adapt_delta = 0.9)
)
g_birds_c_raw_rt_final <- add_criterion(g_birds_c_raw_rt_final, "loo",
                                         moment_match = TRUE)
saveRDS(g_birds_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "g_birds_c_raw_rt_final.rds"))


#### g_mmls ----
# g_mmls_c_raw_rt: selected_step = 6
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

g_mmls_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                family = gaussian())
g_mmls_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                family = gaussian())
g_mmls_c_raw_rt_bf_abun <- bf(abundance    ~ 1,
                                family = zero_inflated_negbinomial())
g_mmls_c_raw_rt_bf_rich <- bf(raw_rich     ~ 1,
                                family = zero_inflated_poisson())

g_mmls_c_raw_rt_priors <- c(
  prior(normal(0, 1),    class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),    class = b,     resp = CDeltaIndex1),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8),      class = zi,    resp = rawrich)
)

gc()
g_mmls_c_raw_rt_final <- brm(
  g_mmls_c_raw_rt_bf_idx1 + g_mmls_c_raw_rt_bf_idx2 +
    g_mmls_c_raw_rt_bf_abun + g_mmls_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$g_mmls,
  prior  = g_mmls_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
g_mmls_c_raw_rt_final <- add_criterion(g_mmls_c_raw_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(g_mmls_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "g_mmls_c_raw_rt_final.rds"))


#### ll_art ----
# ll_art_c_raw_rt: selected_step = 6
# Removed 5 paths: abundance ~ R_RegTime_s, abundance ~ CDeltaIndex1_s,
#                  raw_rich ~ R_RegTime_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

ll_art_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,  family = gaussian())
ll_art_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,  family = gaussian())
ll_art_c_raw_rt_bf_abun <- bf(abundance    ~ CMeanIndex1_s, family = negbinomial())
ll_art_c_raw_rt_bf_rich <- bf(raw_rich     ~ CMeanIndex1_s, family = negbinomial())

ll_art_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(normal(0, 1),  class = b,     resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich),
  prior(gamma(10, 1),  class = shape, resp = rawrich)
)

gc()
ll_art_c_raw_rt_final <- brm(
  ll_art_c_raw_rt_bf_idx1 + ll_art_c_raw_rt_bf_idx2 +
    ll_art_c_raw_rt_bf_abun + ll_art_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$ll_art,
  prior  = ll_art_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
ll_art_c_raw_rt_final <- add_criterion(ll_art_c_raw_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(ll_art_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "ll_art_c_raw_rt_final.rds"))


#### moths ----
# moths_c_raw_rt: selected_step = 5
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

moths_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
moths_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
moths_c_raw_rt_bf_abun <- bf(abundance    ~ 1,            family = negbinomial())
moths_c_raw_rt_bf_rich <- bf(raw_rich     ~ abundance_s,  family = negbinomial())

moths_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1),  class = b,     resp = rawrich),
  prior(gamma(8, 0.5), class = shape, resp = rawrich)
)

gc()
moths_c_raw_rt_final <- brm(
  moths_c_raw_rt_bf_idx1 + moths_c_raw_rt_bf_idx2 +
    moths_c_raw_rt_bf_abun + moths_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$moths,
  prior  = moths_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
moths_c_raw_rt_final <- add_criterion(moths_c_raw_rt_final, "loo",
                                       moment_match = TRUE)
saveRDS(moths_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "moths_c_raw_rt_final.rds"))


#### noc_insc ----
# noc_insc_c_raw_rt: selected_step = 7
# Removed 6 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s

noc_insc_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s, family = gaussian())
noc_insc_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
noc_insc_c_raw_rt_bf_abun <- bf(abundance    ~ 1,            family = hurdle_lognormal())
noc_insc_c_raw_rt_bf_rich <- bf(raw_rich     ~ abundance_s,  family = negbinomial())

noc_insc_c_raw_rt_priors <- c(
  prior(normal(0, 1),   class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),   class = b,     resp = CDeltaIndex1),
  prior(normal(0, 0.3), class = sigma, resp = abundance),
  prior(normal(0, 1),   class = b,     resp = rawrich),
  prior(gamma(12, 1),   class = shape, resp = rawrich)
)

gc()
noc_insc_c_raw_rt_final <- brm(
  noc_insc_c_raw_rt_bf_idx1 + noc_insc_c_raw_rt_bf_idx2 +
    noc_insc_c_raw_rt_bf_abun + noc_insc_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$noc_insc,
  prior  = noc_insc_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
noc_insc_c_raw_rt_final <- add_criterion(noc_insc_c_raw_rt_final, "loo",
                                          moment_match = TRUE)
saveRDS(noc_insc_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "noc_insc_c_raw_rt_final.rds"))


#### sdlngs ----
# sdlngs_c_raw_rt: selected_step = 5
# Removed 7 paths: abundance ~ R_RegTime_s, abundance ~ CMeanIndex1_s,
#                  abundance ~ CDeltaIndex1_s, raw_rich ~ R_RegTime_s,
#                  raw_rich ~ CMeanIndex1_s, raw_rich ~ CDeltaIndex1_s,
#                  raw_rich ~ abundance_s

sdlngs_c_raw_rt_bf_idx1 <- bf(CMeanIndex1  ~ R_RegTime_s,
                                family = gaussian())
sdlngs_c_raw_rt_bf_idx2 <- bf(CDeltaIndex1 ~ R_RegTime_s,
                                family = gaussian())
sdlngs_c_raw_rt_bf_abun <- bf(abundance    ~ 1,
                                family = zero_inflated_negbinomial())
sdlngs_c_raw_rt_bf_rich <- bf(raw_rich     ~ 1,
                                family = zero_inflated_negbinomial())

sdlngs_c_raw_rt_priors <- c(
  prior(normal(0, 1),  class = b,     resp = CMeanIndex1),
  prior(normal(0, 1),  class = b,     resp = CDeltaIndex1),
  prior(gamma(2, 0.5), class = shape, resp = abundance),
  prior(beta(1, 7),    class = zi,    resp = abundance),
  prior(gamma(8, 1),   class = shape, resp = rawrich),
  prior(beta(1, 7),    class = zi,    resp = rawrich)
)

gc()
sdlngs_c_raw_rt_final <- brm(
  sdlngs_c_raw_rt_bf_idx1 + sdlngs_c_raw_rt_bf_idx2 +
    sdlngs_c_raw_rt_bf_abun + sdlngs_c_raw_rt_bf_rich + set_rescor(FALSE),
  data   = data_cacao$sdlngs,
  prior  = sdlngs_c_raw_rt_priors,
  chains = 4, cores = 4, iter = 2000
)
sdlngs_c_raw_rt_final <- add_criterion(sdlngs_c_raw_rt_final, "loo",
                                        moment_match = TRUE)
saveRDS(sdlngs_c_raw_rt_final,
        here("Output", "Models", "models_stepwise", "sdlngs_c_raw_rt_final.rds"))
