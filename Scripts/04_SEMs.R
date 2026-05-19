###################################
## SEMs to test the hypotheses: ##
## I) Energy-richness           ##
## II) Habitat heterogeneity    ##
##################################

# Data:

resp_data <- readRDS("Data/Processed/resp_data.RDS")
str(resp_data)
exp_data <- read.csv("Data/Processed/pca_indexes.csv")
str(exp_data)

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
      R_RegTime = dense_rank(RegTime)
    ) 
}, resp_data, names(resp_data))
str(data_all)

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
    filter(!Treatment2 %in% c("active cacao", "cacao regeneration early", "cacao regeneration late"))
}, resp_data, names(resp_data))
str(data_pasture)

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
    filter(!Treatment2 %in% c("active pasture", "pasture regeneration early", "pasture regeneration late"))
}, resp_data, names(resp_data))
str(data_cacao)

# lapply(data_all, function(taxon_df){
#   taxon_df %>%
#   group_by(group) %>%
#   summarise(
#     n = n()
#   ) %>%
#   arrange(n)
# })
# 
# lapply(data_pasture, function(taxon_df){
#   taxon_df %>%
#   group_by(group) %>%
#   summarise(
#     n = n()
#   ) %>%
#   arrange(n)
# })
# 
# lapply(data_cacao, function(taxon_df){
#   taxon_df %>%
#     group_by(group) %>%
#     summarise(
#       n = n()
#     ) %>%
#     arrange(n)
# })

## Small ns for lavaan, so continuing with brms

# for (taxon in names(data_all)) {
#   
#   plot_data <- data_all[[taxon]] %>%
#     mutate(RegTime = if_else(RegTime == 120, 55, RegTime)) %>%
#     select(Plot_ID, MeanIndex1, raw_rich, rr_rich_mn) %>%
#     pivot_longer(cols = c(raw_rich, rr_rich_mn),
#                  names_to = "metric",
#                  values_to = "value") %>%
#     mutate(
#       color_group = case_when(
#         startsWith(Plot_ID, "C") ~ "orange",
#         startsWith(Plot_ID, "P") ~ "green",
#         TRUE ~ "darkgreen"
#       ),
#       metric = factor(metric,
#                       levels = c("raw_rich", "rr_rich_mn"),
#                       labels = c("Raw richness", "Rarefied richness"))
#     )
#   
#   p <- ggplot(plot_data, aes(x = MeanIndex1, y = value, color = color_group)) +
#     geom_point(alpha = 0.7, size = 2) +
#     scale_color_identity(
#       guide = "legend",
#       labels = c("darkgreen" = "Old-growth", "green" = "Pasture", "orange" = "Cacao"),
#       breaks = c("orange", "green", "darkgreen")
#     ) +
#     facet_wrap(~ metric, scales = "free_y") +
#     labs(title = taxon,
#          x = "Mean Index", y = "Richness", color = "Land use") +
#     theme_bw() +
#     theme(legend.position = "bottom")
#   
#   ggsave(paste0("Output/Figures/Response/richness_meanindex_", taxon, ".png"),
#          plot = p, width = 8, height = 4)
# }
# 
# for (taxon in names(data_all)) {
#   
#   plot_data <- data_all[[taxon]] %>%
#     mutate(RegTime = if_else(RegTime == 120, 55, RegTime)) %>%
#     select(Plot_ID, DeltaIndex1, raw_rich, rr_rich_mn) %>%
#     pivot_longer(cols = c(raw_rich, rr_rich_mn),
#                  names_to = "metric",
#                  values_to = "value") %>%
#     mutate(
#       color_group = case_when(
#         startsWith(Plot_ID, "C") ~ "orange",
#         startsWith(Plot_ID, "P") ~ "green",
#         TRUE ~ "darkgreen"
#       ),
#       metric = factor(metric,
#                       levels = c("raw_rich", "rr_rich_mn"),
#                       labels = c("Raw richness", "Rarefied richness"))
#     )
#   
#   p <- ggplot(plot_data, aes(x = DeltaIndex1, y = value, color = color_group)) +
#     geom_point(alpha = 0.7, size = 2) +
#     scale_color_identity(
#       guide = "legend",
#       labels = c("darkgreen" = "Old-growth", "green" = "Pasture", "orange" = "Cacao"),
#       breaks = c("orange", "green", "darkgreen")
#     ) +
#     facet_wrap(~ metric, scales = "free_y") +
#     labs(title = taxon,
#          x = "Delta Index", y = "Richness", color = "Land use") +
#     theme_bw() +
#     theme(legend.position = "bottom")
#   
#   ggsave(paste0("Output/Figures/Response/richness_deltaindex_", taxon, ".png"),
#          plot = p, width = 8, height = 4)
# }

###############################################################
#### SEM with the full data set and non-standardized data: ####
###############################################################

## Checking brms SEM model assumptions:

### Scale predictors

# lapply(data_all, function(df){
#   c(mean_m <- mean(df$MeanIndex1),
#     var_m <- var(df$MeanIndex1),
#     mean_d <- mean(df$DeltaIndex1),
#     var_d <- var(df$DeltaIndex1))
# })

data_all <- lapply(data_all, function(df) {
  df %>%
    mutate(MeanIndex1_s  = scale(MeanIndex1)[,1],
           DeltaIndex1_s = scale(DeltaIndex1)[,1],
           abundance_s   = scale(abundance)[,1])
})

### Distributions and transformations

# lapply(data_all, function(df) {
#   par(mfrow = c(1,2))
#   hist(df$abundance, main = unique(df$group), xlab = "abundance")
#   hist(df$raw_rich,      main = unique(df$group), xlab = "richness")
# }) # Ants have the same abundance and richness because abundance is actually detection

### Overdispersion?
lapply(data_all, function(df) {
  c(mean_abund = mean(df$abundance),
    var_abund  = var(df$abundance),
    ratio_abund = var(df$abundance) / mean(df$abundance),
    mean_rich  = mean(df$raw_rich),
    var_rich   = var(df$raw_rich),
    ratio_rich = var(df$raw_rich) / mean(df$raw_rich),
    zeros_abund = mean(df$abundance == 0),
    zeros_rich  = mean(df$raw_rich == 0))
})

#### Abundance:
  # Poisson: ants, bees,
  # Negative binomial (overdispersed): bats, dung beetles, saprox beetles, frogs, ll arthropods, moths
  # NB + 0 inflated: frug birds, ground birds, ground mammals, seedlings
  # Special cases: bacteria and nocturnal insects don't have true abundances, 
  # but actually sequence read counts from metabarcoding. "Abundance" family: lognormal

#### Richness:
  # Poisson: ants, bats, dung beetles, frogs
  # Negative binomial (overdispersed): bees, bacteria, ll arthropods, moths, saprox beetles,
  # Nb + 0 inflated: f_birds, g_birds (extreme 0 inflation), g_mammals, seedlings
  # After modelling, bees were changed to poisson for better convergence

### Multicolinearity:

lapply(data_all, function(df) cor(df$MeanIndex1_s, df$DeltaIndex1_s))
lapply(data_all, function(df) cor(df$abundance_s, df$DeltaIndex1_s))
lapply(data_all, function(df) cor(df$MeanIndex1_s, df$abundance_s))


#### No correlations larger than |0.7|

## SEMs:

### Setting priors:

#### For taxa with low overdispersion:
curve(dgamma(x, 2, 0.5),   from = 0, to = 20, col = "blue",
      xlab = "shape", main = "Shape priors")
#### For taxa with high overdispersion:
curve(dgamma(x, 1.5, 0.5), from = 0, to = 20, col = "red", add = TRUE)
legend("topright", c("gamma(2,0.5)", "gamma(1.5,0.5)"),
       col = c("blue","red"), lty = 1)

#### Shape prior: mean^2/(var-mean)
### Ants:

#### Full (All paths)

ants_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = poisson())
ants_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

ants_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
ants_fit_full <- brm(
  ants_bf_abun + ants_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(ants_fit_full)
pp_check(ants_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Ants - Abundance")
pp_check(ants_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Ants - Richness")
pp_check(ants_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(ants_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

ants_fit_full <- add_criterion(ants_fit_full, "loo")

ants_bf_rich_1    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = poisson())

ants_m1 <- brm(
  ants_bf_abun + ants_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors,
  cores = 4, chains = 4, iter = 2000
)
ants_m1 <- add_criterion(ants_m1, "loo")

loo_compare(ants_fit_full, ants_m1)
summary(ants_m1)

ants_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = poisson())

ants_m2 <- brm(
  ants_bf_abun + ants_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors,
  cores = 4, chains = 4, iter = 2000
)
ants_m2 <- add_criterion(ants_m2, "loo")

loo_compare(ants_fit_full, ants_m1, ants_m2)
summary(ants_m2)

ants_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = poisson())

ants_m3 <- brm(
  ants_bf_abun_1 + ants_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors,
  cores = 4, chains = 4, iter = 2000
)
ants_m3 <- add_criterion(ants_m3, "loo")

loo_compare(ants_fit_full, ants_m1, ants_m2, ants_m3)
summary(ants_m3)
bayes_R2(ants_m3)

### Bats:

#### Full (All paths)

bats_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bats_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

bats_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
bats_fit_full <- brm(
  bats_bf_abun + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(bats_fit_full)
pp_check(bats_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Bats - Abundance")
pp_check(bats_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Bats - Richness")
pp_check(bats_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bats_fit_full <- add_criterion(bats_fit_full, "loo")

bats_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

bats_m1 <- brm(
  bats_bf_abun_1 + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors,
  cores = 4, chains = 4, iter = 2000
)
bats_m1 <- add_criterion(bats_m1, "loo")

loo_compare(bats_fit_full, bats_m1)
summary(bats_m1)

bats_bf_abun_2   <- bf(abundance ~ 1, family = negbinomial())

bats_priors_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

bats_m2 <- brm(
  bats_bf_abun_2 + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m2 <- add_criterion(bats_m2, "loo")

loo_compare(bats_fit_full, bats_m1, bats_m2)
summary(bats_m2)

bats_bf_rich_1    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = poisson())

bats_m3 <- brm(
  bats_bf_abun_2 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m3 <- add_criterion(bats_m3, "loo")

loo_compare(bats_fit_full, bats_m1, bats_m2, bats_m3)
summary(bats_m3)

bats_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = poisson())

bats_m4 <- brm(
  bats_bf_abun_2 + bats_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m4 <- add_criterion(bats_m4, "loo")

loo_compare(bats_fit_full, bats_m1, bats_m2, bats_m3, bats_m4)
summary(bats_m4)
bayes_R2(bats_m4)

### Bacteria:
  # Highly overdispersed data with only n = 32.

#### Full (All paths)

bact_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = lognormal())
bact_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

bact_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)
bact_fit_full <- brm(
  bact_bf_abun + bact_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(bact_fit_full)
pp_check(bact_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Bact - Abundance")
pp_check(bact_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Bact - Richness")
pp_check(bact_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bact_fit_full <- add_criterion(bact_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

bact_bf_rich_1   <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = negbinomial())

bact_m1 <- brm(
  bact_bf_abun + bact_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors,
  cores = 4, chains = 4, iter = 2000
)
bact_m1 <- add_criterion(bact_m1, "loo", moment_match = TRUE)

loo_compare(bact_fit_full, bact_m1)
summary(bact_m1)

bact_bf_abun_1   <- bf(abundance ~ DeltaIndex1_s, family = lognormal())

bact_m2 <- brm(
  bact_bf_abun_1 + bact_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors,
  cores = 4, chains = 4, iter = 2000
)
bact_m2 <- add_criterion(bact_m2, "loo", moment_match = TRUE)

loo_compare(bact_fit_full, bact_m1, bact_m2)
summary(bact_m2)

bact_bf_abun_2   <- bf(abundance ~ 1, family = lognormal())
bact_priors_2 <- c(
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)

bact_m3 <- brm(
  bact_bf_abun_2 + bact_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m3 <- add_criterion(bact_m3, "loo", moment_match = TRUE)

loo_compare(bact_fit_full, bact_m1, bact_m2, bact_m3)
summary(bact_m3)

bact_bf_rich_2   <- bf(raw_rich ~ abundance_s, family = negbinomial())

bact_m4 <- brm(
  bact_bf_abun_2 + bact_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m4 <- add_criterion(bact_m4, "loo", moment_match = TRUE)

loo_compare(bact_fit_full, bact_m1, bact_m2, bact_m3, bact_m4)
summary(bact_m4)
bayes_R2(bact_m4)

### Bees:

#### Full (All paths)

bees_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bees_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

bees_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(3, 0.5), class = shape, resp = rawrich)
)
bees_fit_full <- brm(
  bees_bf_abun + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(bees_fit_full)
pp_check(bees_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Bees - Abundance")
pp_check(bees_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Bees - Richness")
pp_check(bees_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bees_fit_full <- add_criterion(bees_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

bees_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = negbinomial())

bees_m1 <- brm(
  bees_bf_abun + bees_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors,
  cores = 4, chains = 4, iter = 2000
)
bees_m1 <- add_criterion(bees_m1, "loo", moment_match = TRUE)

loo_compare(bees_fit_full, bees_m1)
summary(bees_m1)

bees_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = negbinomial())

bees_m2 <- brm(
  bees_bf_abun + bees_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors,
  cores = 4, chains = 4, iter = 2000
)
bees_m2 <- add_criterion(bees_m2, "loo", moment_match = TRUE)

loo_compare(bees_fit_full, bees_m1, bees_m2)
summary(bees_m2)

bees_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

bees_m3 <- brm(
  bees_bf_abun_1 + bees_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors,
  cores = 4, chains = 4, iter = 2000
)
bees_m3 <- add_criterion(bees_m3, "loo", moment_match = TRUE)

loo_compare(bees_fit_full, bees_m1, bees_m2, bees_m3)
summary(bees_m3)
bayes_R2(bees_m3)

### Dung beetles:

#### Full (All paths)

dbtl_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
dbtl_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

dbtl_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
dbtl_fit_full <- brm(
  dbtl_bf_abun + dbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(dbtl_fit_full)
pp_check(dbtl_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Dung Beetles - Abundance")
pp_check(dbtl_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Dung Beetles - Richness")
pp_check(dbtl_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

dbtl_fit_full <- add_criterion(dbtl_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

dbtl_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = poisson())

dbtl_m1 <- brm(
  dbtl_bf_abun + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m1 <- add_criterion(dbtl_m1, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full, dbtl_m1)
summary(dbtl_m1)

dbtl_bf_abun_1   <- bf(abundance ~ MeanIndex1_s , family = negbinomial())

dbtl_m2 <- brm(
  dbtl_bf_abun_1 + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m2 <- add_criterion(dbtl_m2, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full, dbtl_m1, dbtl_m2)
summary(dbtl_m2)

dbtl_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = poisson())

dbtl_m3 <- brm(
  dbtl_bf_abun_1 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m3 <- add_criterion(dbtl_m3, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full, dbtl_m1, dbtl_m2, dbtl_m3)
summary(dbtl_m3)
bayes_R2(dbtl_m3)

### Saproxylic beetles:

#### Full (All paths)

sbtl_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
sbtl_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

sbtl_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
sbtl_fit_full <- brm(
  sbtl_bf_abun + sbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(sbtl_fit_full)
pp_check(sbtl_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Saprox Beetles - Abundance")
pp_check(sbtl_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Saprox Beetles - Richness")
pp_check(sbtl_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sbtl_fit_full <- add_criterion(sbtl_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

sbtl_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = negbinomial())

sbtl_m1 <- brm(
  sbtl_bf_abun + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m1 <- add_criterion(sbtl_m1, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full, sbtl_m1)
summary(sbtl_m1)

sbtl_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

sbtl_m2 <- brm(
  sbtl_bf_abun_1 + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m2 <- add_criterion(sbtl_m2, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full, sbtl_m1, sbtl_m2)
summary(sbtl_m2)
bayes_R2(sbtl_m2)

### Frogs:

#### Full (All paths)

frogs_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
frogs_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

frogs_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
frogs_fit_full <- brm(
  frogs_bf_abun + frogs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(frogs_fit_full)
pp_check(frogs_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Frogs - Abundance")
pp_check(frogs_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Frogs - Richness")
pp_check(frogs_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

frogs_fit_full <- add_criterion(frogs_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

frogs_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

frogs_m1 <- brm(
  frogs_bf_abun_1 + frogs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors,
  cores = 4, chains = 4, iter = 2000
)
frogs_m1 <- add_criterion(frogs_m1, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full, frogs_m1)
summary(frogs_m1)

frogs_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = poisson())

frogs_m2 <- brm(
  frogs_bf_abun_1 + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors,
  cores = 4, chains = 4, iter = 2000
)
frogs_m2 <- add_criterion(frogs_m2, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full, frogs_m1, frogs_m2)
summary(frogs_m2)

frogs_bf_rich_2    <- bf(raw_rich ~ MeanIndex1_s, family = poisson())

frogs_m3 <- brm(
  frogs_bf_abun_1 + frogs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors,
  cores = 4, chains = 4, iter = 2000
)
frogs_m3 <- add_criterion(frogs_m3, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full, frogs_m1, frogs_m2, frogs_m3)
summary(frogs_m3)
bayes_R2(frogs_m3)

### Frugivorous birds:

#### Full (All paths)

fbirds_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
fbirds_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich),
  prior(beta(2, 8), class = zi, resp = rawrich)
)
fbirds_fit_full <- brm(
  fbirds_bf_abun + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(fbirds_fit_full)
pp_check(fbirds_fit_full, resp = "abundance", ndraws = 100) + ggtitle("FBirds - Abundance")
pp_check(fbirds_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("FBirds - Richness")
pp_check(fbirds_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

fbirds_fit_full <- add_criterion(fbirds_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

fbirds_bf_abun_1   <- bf(abundance ~ DeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m1 <- brm(
  fbirds_bf_abun_1 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m1 <- add_criterion(fbirds_m1, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full, fbirds_m1)
summary(fbirds_m1)

fbirds_bf_abun_2   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())

fbirds_priors_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich),
  prior(beta(2, 8), class = zi, resp = rawrich)
)
fbirds_m2 <- brm(
  fbirds_bf_abun_2 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m2 <- add_criterion(fbirds_m2, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full, fbirds_m1, fbirds_m2)
summary(fbirds_m2)
bayes_R2(fbirds_m2)

### Ground-dwelling birds:

#### Full (All paths)

gbirds_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gbirds_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(beta(5, 4), class = zi, resp = rawrich)
)
gbirds_fit_full <- brm(
  gbirds_bf_abun + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)

summary(gbirds_fit_full)
pp_check(gbirds_fit_full, resp = "abundance", ndraws = 100) + ggtitle("GBirds - Abundance")
pp_check(gbirds_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("GBirds - Richness")
pp_check(gbirds_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gbirds_fit_full <- add_criterion(gbirds_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

gbirds_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_m1 <- brm(
  gbirds_bf_abun + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m1 <- add_criterion(gbirds_m1, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full, gbirds_m1)
summary(gbirds_m1)

gbirds_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gbirds_m2 <- brm(
  gbirds_bf_abun_1 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m2 <- add_criterion(gbirds_m2, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full, gbirds_m1, gbirds_m2)
summary(gbirds_m2)

gbirds_bf_abun_2   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())

gbirds_priors_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(beta(5, 4), class = zi, resp = rawrich)
)

gbirds_m3 <- brm(
  gbirds_bf_abun_2 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m3 <- add_criterion(gbirds_m3, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full, gbirds_m1, gbirds_m2, gbirds_m3)
summary(gbirds_m3)

gbirds_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = zero_inflated_poisson())

gbirds_m4 <- brm(
  gbirds_bf_abun_2 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m4 <- add_criterion(gbirds_m4, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full, gbirds_m1, gbirds_m2, gbirds_m3, gbirds_m4)
summary(gbirds_m4)

bayes_R2(gbirds_m4)

### Ground mammals:

#### Full (All paths)

gmmls_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gmmls_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich), 
  prior(beta(2, 8), class = zi, resp = rawrich)
)
gmmls_fit_full <- brm(
  gmmls_bf_abun + gmmls_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(gmmls_fit_full)
pp_check(gmmls_fit_full, resp = "abundance", ndraws = 100) + ggtitle("GMammals - Abundance")
pp_check(gmmls_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("GMammals - Richness")
pp_check(gmmls_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gmmls_fit_full <- add_criterion(gmmls_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

gmmls_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_m1 <- brm(
  gmmls_bf_abun + gmmls_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m1 <- add_criterion(gmmls_m1, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full, gmmls_m1)
summary(gmmls_m1)

gmmls_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m2 <- brm(
  gmmls_bf_abun_1 + gmmls_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m2 <- add_criterion(gmmls_m2, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full, gmmls_m1, gmmls_m2)
summary(gmmls_m2)
bayes_R2(gmmls_m2)

### Leaf-litter arthropods:

#### Full (All paths)

llart_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
llart_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

llart_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(10, 1), class = shape, resp = rawrich)
)
llart_fit_full <- brm(
  llart_bf_abun + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(llart_fit_full)
pp_check(llart_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Arthropods - Abundance")
pp_check(llart_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Arthropods - Richness")
pp_check(llart_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

llart_fit_full <- add_criterion(llart_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

llart_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

llart_m1 <- brm(
  llart_bf_abun_1 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors,
  cores = 4, chains = 4, iter = 2000
)
llart_m1 <- add_criterion(llart_m1, "loo", moment_match = TRUE)

loo_compare(llart_fit_full, llart_m1)
summary(llart_m1)

llart_bf_rich_1    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = negbinomial())

llart_m2 <- brm(
  llart_bf_abun_1 + llart_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors,
  cores = 4, chains = 4, iter = 2000
)
llart_m2 <- add_criterion(llart_m2, "loo", moment_match = TRUE)

loo_compare(llart_fit_full, llart_m1, llart_m2)
summary(llart_m2)

llart_bf_abun_2   <- bf(abundance ~ 1, family = negbinomial())
llart_priors_2 <- c(
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(10, 1), class = shape, resp = rawrich)
)

llart_m3 <- brm(
  llart_bf_abun_2 + llart_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_2,
  cores = 4, chains = 4, iter = 2000
)
llart_m3 <- add_criterion(llart_m3, "loo", moment_match = TRUE)

loo_compare(llart_fit_full, llart_m1, llart_m2, llart_m3)
summary(llart_m3)
bayes_R2(llart_m3)

### Moths:

#### Full (All paths)

moths_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
moths_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

moths_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 0.5), class = shape, resp = rawrich)
)
moths_fit_full <- brm(
  moths_bf_abun + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(moths_fit_full)
pp_check(moths_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Moths - Abundance")
pp_check(moths_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Moths - Richness")
pp_check(moths_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

moths_fit_full <- add_criterion(moths_fit_full, "loo") # improved modelling for highly influential observation

moths_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

moths_m1 <- brm(
  moths_bf_abun_1 + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors,
  cores = 4, chains = 4, iter = 2000
)
moths_m1 <- add_criterion(moths_m1, "loo", moment_match = TRUE)

loo_compare(moths_fit_full, moths_m1)
summary(moths_m1)

moths_bf_rich_1    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = negbinomial())

moths_m2 <- brm(
  moths_bf_abun_1 + moths_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors,
  cores = 4, chains = 4, iter = 2000
)
moths_m2 <- add_criterion(moths_m2, "loo", moment_match = TRUE)

loo_compare(moths_fit_full, moths_m1, moths_m2)
summary(moths_m2)

moths_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = negbinomial())

moths_m3 <- brm(
  moths_bf_abun_1 + moths_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors,
  cores = 4, chains = 4, iter = 2000
)
moths_m3 <- add_criterion(moths_m3, "loo", moment_match = TRUE)

loo_compare(moths_fit_full, moths_m1, moths_m2, moths_m3)
summary(moths_m3)

moths_bf_abun_2   <- bf(abundance ~ 1, family = negbinomial())
moths_priors_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 0.5), class = shape, resp = rawrich)
)

moths_m4 <- brm(
  moths_bf_abun_2 + moths_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_2,
  cores = 4, chains = 4, iter = 2000
)
moths_m4 <- add_criterion(moths_m4, "loo", moment_match = TRUE)

loo_compare(moths_fit_full, moths_m1, moths_m2, moths_m3, moths_m4)
summary(moths_m4)
bayes_R2(moths_m4)

### Nocturnal insects:

#### Full (All paths)

nocin_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = hurdle_lognormal())
nocin_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

nocin_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.3), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(12, 1), class = shape, resp = rawrich)
)
nocin_fit_full <- brm(
  nocin_bf_abun + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(nocin_fit_full)
pp_check(nocin_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Noc Insects - Abundance")
pp_check(nocin_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Noc Insects - Richness")
pp_check(nocin_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

nocin_fit_full <- add_criterion(nocin_fit_full, "loo", moment_match = TRUE) # improved modelling for highly influential observation

nocin_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = negbinomial())

nocin_m1 <- brm(
  nocin_bf_abun + nocin_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors,
  cores = 4, chains = 4, iter = 2000
)
nocin_m1 <- add_criterion(nocin_m1, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full, nocin_m1)
summary(nocin_m1)

nocin_bf_rich_2    <- bf(raw_rich ~ abundance_s, family = negbinomial())

nocin_m2 <- brm(
  nocin_bf_abun + nocin_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors,
  cores = 4, chains = 4, iter = 2000
)
nocin_m2 <- add_criterion(nocin_m2, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full, nocin_m1, nocin_m2)
summary(nocin_m2)

nocin_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = hurdle_lognormal())

nocin_m3 <- brm(
  nocin_bf_abun_1 + nocin_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors,
  cores = 4, chains = 4, iter = 2000
)
nocin_m3 <- add_criterion(nocin_m3, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full, nocin_m1, nocin_m2, nocin_m3)
summary(nocin_m3)

nocin_bf_abun_2   <- bf(abundance ~ 1, family = hurdle_lognormal())
nocin_priors_2 <- c(
  prior(normal(0, 0.3), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(12, 1), class = shape, resp = rawrich)
)

nocin_m4 <- brm(
  nocin_bf_abun_2 + nocin_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m4 <- add_criterion(nocin_m4, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full, nocin_m1, nocin_m2, nocin_m3, nocin_m4)
summary(nocin_m4)
bayes_R2(nocin_m4)

### Seedlings:

#### Full (All paths)

sdlngs_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_priors <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(2, 0.5), class = shape, resp = abundance),
  prior(beta(1, 7), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich),
  prior(beta(1, 7), class = zi, resp = rawrich)
)
sdlngs_fit_full <- brm(
  sdlngs_bf_abun + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors,
  cores = 4, chains = 4, iter = 2000
)

summary(sdlngs_fit_full)
pp_check(sdlngs_fit_full, resp = "abundance", ndraws = 100) + ggtitle("Seedlings - Abundance")
pp_check(sdlngs_fit_full, resp = "rawrich", ndraws = 100) + ggtitle("Seedlings - Richness")
pp_check(sdlngs_fit_full, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sdlngs_fit_full <- add_criterion(sdlngs_fit_full, "loo") 

sdlngs_bf_abun_1   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich_1    <- bf(raw_rich ~  MeanIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m1 <- brm(
  sdlngs_bf_abun_1 + sdlngs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m1 <- add_criterion(sdlngs_m1, "loo", moment_match = "TRUE")

loo_compare(sdlngs_fit_full, sdlngs_m1)
summary(sdlngs_m1)

sdlngs_bf_rich_2    <- bf(raw_rich ~  MeanIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m2 <- brm(
  sdlngs_bf_abun_1 + sdlngs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m2 <- add_criterion(sdlngs_m2, "loo")

loo_compare(sdlngs_fit_full, sdlngs_m1, sdlngs_m2)
summary(sdlngs_m2)
bayes_R2(sdlngs_m2)

###########################################################
#### SEM with the full data set and standardized data: ####
###########################################################
# To consider sds in the models:
# bf(rr_rich_mn | se(rare_sd, sigma = TRUE) ~ predictors)

# lapply(data_all, function(df) {
#   c(n_total    = nrow(df),
#     n_with_sd  = sum(!is.na(df$rr_rich_sd)),
#     n_lost     = sum(is.na(df$rr_rich_sd)))
# })

## Checking brms SEM model assumptions:

### Scale predictors
# Not needed because same explanatory variables as before
# ATTENTION: if we decide to only go with some plots (to be able to include sd in the models)
# per variable, we will need to rescale them here

### Distributions and transformations

lapply(data_all, function(df) {
hist(df$rr_rich_mn,      main = unique(df$group), xlab = "rar_richness")
}) # !Ants have the same richness for all plots here, because of same abundance and richness in raw data 

### Overdispersion?
# No sense for gaussian data 

#### Richness:
# Issues:

### Multicolinearity:
  # Not needed to test here because explanatory variables are the same as above. 

## SEMs:

### Ants:
# Same richness in all plots because raw richness is the same as abundance in all plots.
# Not even worth running the model

#### Full (All paths)

hist((data_all$ants$rr_rich_mn))

ants_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = poisson())
ants_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
  )

ants_fit_full_r <- brm(
  ants_bf_abun + ants_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(ants_fit_full_r)
pp_check(ants_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Ants - Abundance")
pp_check(ants_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Ants - Richness")
pp_check(ants_fit_full_r, resp = "abundance", type = "stat_2d",
         stat = c("mean", "sd"))
pp_check(ants_fit_full_r, resp = "rrrichmn", type = "stat_2d",
         stat = c("mean", "sd"))
pp_check(ants_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(ants_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) 
plot(residuals(ants_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(ants_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(ants_fit_full_r, resp = "rrrichmn")[, "Estimate"])

# !! Not really usable.. the diagnostics are terrible

#### Model selection:
# elpd difference needs to be larger than twice its standard error

### Bats:

#### Full (All paths)

bats_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bats_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bats_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
bats_fit_full_r <- brm(
  bats_bf_abun + bats_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(bats_fit_full_r)
pp_check(bats_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Bats - Abundance")
pp_check(bats_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Bats - Richness")
pp_check(bats_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(bats_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) 
plot(residuals(bats_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(bats_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(bats_fit_full_r, resp = "rrrichmn")[, "Estimate"])

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bats_fit_full_r <- add_criterion(bats_fit_full_r, "loo", moment_match = TRUE) 

bats_bf_r_rich_1    <- bf(rr_rich_mn ~ DeltaIndex1_s +  abundance_s, family = gaussian())

bats_m1_r <- brm(
  bats_bf_abun + bats_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r,
  cores = 4, chains = 4, iter = 2000
)
bats_m1_r <- add_criterion(bats_m1_r, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r, bats_m1_r)
summary(bats_m1_r)

bats_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

bats_m2_r <- brm(
  bats_bf_abun_1_r + bats_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r,
  cores = 4, chains = 4, iter = 2000
)
bats_m2_r <- add_criterion(bats_m2_r, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r, bats_m1_r, bats_m2_r)
summary(bats_m2_r)

bats_bf_r_rich_2    <- bf(rr_rich_mn ~ DeltaIndex1_s, family = gaussian())

bats_m3_r <- brm(
  bats_bf_abun_1_r + bats_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r,
  cores = 4, chains = 4, iter = 2000
)
bats_m3_r <- add_criterion(bats_m3_r, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r, bats_m1_r, bats_m2_r, bats_m3_r)
summary(bats_m3_r)

bats_bf_abun_2_r   <- bf(abundance ~ 1, family = negbinomial())
bats_priors_r_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

bats_m4_r <- brm(
  bats_bf_abun_2_r + bats_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m4_r <- add_criterion(bats_m4_r, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r, bats_m1_r, bats_m2_r, bats_m3_r, bats_m4_r)
summary(bats_m4_r)

bats_bf_r_rich_3    <- bf(rr_rich_mn ~ 1, family = gaussian())
bats_priors_r_3 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

bats_m5_r <- brm(
  bats_bf_abun_2_r + bats_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_3,
  cores = 4, chains = 4, iter = 2000
)
bats_m5_r <- add_criterion(bats_m5_r, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r, bats_m1_r, bats_m2_r, bats_m3_r, bats_m4_r, bats_m5_r)
summary(bats_m5_r)
bayes_R2(bats_m5_r)

### Bacteria:

hist(data_all$bact$rr_rich_mn)

#### Full (All paths)

bact_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = lognormal())
bact_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bact_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)
bact_fit_full_r <- brm(
  bact_bf_abun + bact_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(bact_fit_full_r)
pp_check(bact_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Bact - Abundance")
pp_check(bact_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Bact - Richness")
pp_check(bact_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(bact_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn") 
plot(residuals(bact_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(bact_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(bact_fit_full_r, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bact_fit_full_r <- add_criterion(bact_fit_full_r, "loo")

bact_bf_r_rich_1    <- bf(rr_rich_mn ~ DeltaIndex1_s + abundance_s, family = gaussian())

bact_m1_r <- brm(
  bact_bf_abun + bact_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r,
  cores = 4, chains = 4, iter = 2000
)
bact_m1_r <- add_criterion(bact_m1_r, "loo")

loo_compare(bact_fit_full_r, bact_m1_r)
summary(bact_m1_r)
#Not 

### Bees:

#### Full (All paths)

bees_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bees_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bees_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)
bees_fit_full_r <- brm(
  bees_bf_abun + bees_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(bees_fit_full_r)
pp_check(bees_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Bees - Abundance")
pp_check(bees_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Bees - Richness")
pp_check(bees_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(bees_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(bees_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(bees_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(bees_fit_full_r, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bees_fit_full_r <- add_criterion(bees_fit_full_r, "loo") 

bees_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

bees_m1_r <- brm(
  bees_bf_abun + bees_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r,
  cores = 4, chains = 4, iter = 2000
)
bees_m1_r <- add_criterion(bees_m1_r, "loo")

loo_compare(bees_fit_full_r, bees_m1_r)
summary(bees_m1_r)

bees_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

bees_m2_r <- brm(
  bees_bf_abun + bees_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r,
  cores = 4, chains = 4, iter = 2000
)
bees_m2_r <- add_criterion(bees_m2_r, "loo")

loo_compare(bees_fit_full_r, bees_m1_r, bees_m2_r)
summary(bees_m2_r)

bees_bf_r_rich_3    <- bf(rr_rich_mn ~ 1, family = gaussian())
bees_priors_r_2 <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

bees_m3_r <- brm(
  bees_bf_abun + bees_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
bees_m3_r <- add_criterion(bees_m3_r, "loo")

loo_compare(bees_fit_full_r, bees_m1_r, bees_m2_r, bees_m3_r)
summary(bees_m3_r)

bees_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

bees_m4_r <- brm(
  bees_bf_abun_1_r + bees_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
bees_m4_r <- add_criterion(bees_m4_r, "loo")

loo_compare(bees_fit_full_r, bees_m1_r, bees_m2_r, bees_m3_r, bees_m4_r)
summary(bees_m4_r)
bayes_R2(bees_m4_r)

### Dung beetles:

hist((data_all$dbtl$rr_rich_mn))

#### Full (All paths)

dbtl_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
dbtl_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

dbtl_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(2), class = sigma, resp = rrrichmn)
)
dbtl_fit_full_r <- brm(
  dbtl_bf_abun + dbtl_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(dbtl_fit_full_r)
pp_check(dbtl_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Dung Beetles - Abundance")
pp_check(dbtl_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Dung Beetles - Richness")
pp_check(dbtl_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(dbtl_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(dbtl_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(dbtl_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(dbtl_fit_full_r, resp = "rrrichmn")[, "Estimate"])

# The model is systematically overestimating low-richness plots and underestimating high-richness plots
# due to the three peak structure in the distribution.

#### Model selection:
# elpd difference needs to be larger than twice its standard error

dbtl_fit_full_r <- add_criterion(dbtl_fit_full_r, "loo") 

dbtl_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

dbtl_m1_r <- brm(
  dbtl_bf_abun_1_r + dbtl_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m1_r <- add_criterion(dbtl_m1_r, "loo")

loo_compare(dbtl_fit_full_r, dbtl_m1_r)
summary(dbtl_m1_r)

dbtl_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

dbtl_m2_r <- brm(
  dbtl_bf_abun_1_r + dbtl_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m2_r <- add_criterion(dbtl_m2_r, "loo")

loo_compare(dbtl_fit_full_r, dbtl_m2_r)
summary(dbtl_m2_r)

dbtl_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

dbtl_m3_r <- brm(
  dbtl_bf_abun_1_r + dbtl_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m3_r <- add_criterion(dbtl_m3_r, "loo")

loo_compare(dbtl_fit_full_r, dbtl_m2_r, dbtl_m3_r)
summary(dbtl_m3_r)

bayes_R2(dbtl_m3_r)


### Saproxylic beetles:

#### Full (All paths)

sbtl_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
sbtl_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

sbtl_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)
sbtl_fit_full_r <- brm(
  sbtl_bf_abun + sbtl_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(sbtl_fit_full_r)
pp_check(sbtl_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Saprox Beetles - Abundance")
pp_check(sbtl_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Saprox Beetles - Richness")
pp_check(sbtl_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(sbtl_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(sbtl_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(sbtl_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(sbtl_fit_full_r, resp = "rrrichmn")[, "Estimate"])

# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sbtl_fit_full_r <- add_criterion(sbtl_fit_full_r, "loo", moment_match = TRUE) 

sbtl_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s, family = gaussian())

sbtl_m1_r <- brm(
  sbtl_bf_abun + sbtl_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m1_r <- add_criterion(sbtl_m1_r, "loo")

loo_compare(sbtl_fit_full_r, sbtl_m1_r)
summary(sbtl_m1_r)

sbtl_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

sbtl_m2_r <- brm(
  sbtl_bf_abun_1_r + sbtl_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m2_r <- add_criterion(sbtl_m2_r, "loo")

loo_compare(sbtl_fit_full_r, sbtl_m1_r, sbtl_m2_r)
summary(sbtl_m2_r)

sbtl_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

sbtl_m3_r <- brm(
  sbtl_bf_abun_1_r + sbtl_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m3_r <- add_criterion(sbtl_m3_r, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r, sbtl_m1_r, sbtl_m2_r, sbtl_m3_r)
summary(sbtl_m3_r)
bayes_R2(sbtl_m3_r)

### Frogs:

#### Full (All paths)

frogs_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
frogs_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

frogs_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.7), class = sigma, resp = rrrichmn)
)
frogs_fit_full_r <- brm(
  frogs_bf_abun + frogs_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(frogs_fit_full_r)
pp_check(frogs_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Frogs - Abundance")
pp_check(frogs_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Frogs - Richness")
pp_check(frogs_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(frogs_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(frogs_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(frogs_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(frogs_fit_full_r, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

frogs_fit_full_r <- add_criterion(frogs_fit_full_r, "loo") 

frogs_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

frogs_m1_r <- brm(
  frogs_bf_abun + frogs_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r,
  cores = 4, chains = 4, iter = 2000
)
frogs_m1_r <- add_criterion(frogs_m1_r, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r, frogs_m1_r)
summary(frogs_m1_r)

frogs_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

frogs_m2_r <- brm(
  frogs_bf_abun + frogs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r,
  cores = 4, chains = 4, iter = 2000
)
frogs_m2_r <- add_criterion(frogs_m2_r, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r, frogs_m1_r, frogs_m2_r)
summary(frogs_m2_r)

frogs_bf_abun_r_1   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

frogs_m3_r <- brm(
  frogs_bf_abun_r_1 + frogs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r,
  cores = 4, chains = 4, iter = 2000
)
frogs_m3_r <- add_criterion(frogs_m3_r, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r, frogs_m1_r, frogs_m2_r, frogs_m3_r)
summary(frogs_m3_r)
bayes_R2(frogs_m3_r)

### Frugivorous birds:

#### Full (All paths)

fbirds_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
fbirds_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

fbirds_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
fbirds_fit_full_r <- brm(
  fbirds_bf_abun + fbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(fbirds_fit_full_r)
pp_check(fbirds_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Frug Birds - Abundance")
pp_check(fbirds_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Frug Birds - Richness")
pp_check(fbirds_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(fbirds_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(fbirds_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(fbirds_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(fbirds_fit_full_r, resp = "rrrichmn")[, "Estimate"])
# OK

#### Model selection:
# elpd difference needs to be larger than twice its standard error

fbirds_fit_full_r <- add_criterion(fbirds_fit_full_r, "loo", moment_match = TRUE)

fbirds_bf_abun_r_1   <- bf(abundance ~ DeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m1_r <- brm(
  fbirds_bf_abun_r_1 + fbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m1_r <- add_criterion(fbirds_m1_r, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r, fbirds_m1_r)
summary(fbirds_m1_r)

fbirds_bf_abun_r_2   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
fbirds_priors_r_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

fbirds_m2_r <- brm(
  fbirds_bf_abun_r_2 + fbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m2_r <- add_criterion(fbirds_m2_r, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r, fbirds_m1_r, fbirds_m2_r)
summary(fbirds_m2_r)

fbirds_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

fbirds_m3_r <- brm(
  fbirds_bf_abun_r_2 + fbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m3_r <- add_criterion(fbirds_m3_r, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r, fbirds_m1_r, fbirds_m2_r, fbirds_m3_r)
summary(fbirds_m3_r)
bayes_R2(fbirds_m3_r)

### Ground-dwelling birds:

#### Full (All paths)

gbirds_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gbirds_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

gbirds_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
gbirds_fit_full_r <- brm(
  gbirds_bf_abun + gbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)

summary(gbirds_fit_full_r)
pp_check(gbirds_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Ground Birds - Abundance")
pp_check(gbirds_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Ground Birds - Richness")
pp_check(gbirds_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(gbirds_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(gbirds_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(gbirds_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(gbirds_fit_full_r, resp = "rrrichmn")[, "Estimate"])

# Model is systematically overpredicting for high-fitted-value plots 
# and underpredicting for low ones.

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gbirds_fit_full_r <- add_criterion(gbirds_fit_full_r, "loo", moment_match = TRUE)

gbirds_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

gbirds_m1_r <- brm(
  gbirds_bf_abun + gbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m1_r <- add_criterion(gbirds_m1_r, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r, gbirds_m1_r)
summary(gbirds_m1_r)

gbirds_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gbirds_m2_r <- brm(
  gbirds_bf_abun_1_r + gbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m2_r <- add_criterion(gbirds_m2_r, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r, gbirds_m1_r, gbirds_m2_r)
summary(gbirds_m2_r)

gbirds_bf_abun_2_r   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gbirds_priors_r_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gbirds_m3_r <- brm(
  gbirds_bf_abun_2_r + gbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m3_r <- add_criterion(gbirds_m3_r, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r, gbirds_m1_r, gbirds_m2_r, gbirds_m3_r)
summary(gbirds_m3_r)
bayes_R2(gbirds_m3_r)

### Ground mammals:

#### Full (All paths)

gmmls_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gmmls_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

gmmls_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
gmmls_fit_full_r <- brm(
  gmmls_bf_abun + gmmls_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(gmmls_fit_full_r)
pp_check(gmmls_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Ground Mammals - Abundance")
pp_check(gmmls_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Ground Mammals - Richness")
pp_check(gmmls_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(gmmls_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(gmmls_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(gmmls_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(gmmls_fit_full_r, resp = "rrrichmn")[, "Estimate"])
# Not great, but not too bad neither

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gmmls_fit_full_r <- add_criterion(gmmls_fit_full_r, "loo", moment_match = TRUE) # improved modelling for highly influential observation

gmmls_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

gmmls_m1_r <- brm(
  gmmls_bf_abun + gmmls_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m1_r <- add_criterion(gmmls_m1_r, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r, gmmls_m1_r)
summary(gmmls_m1_r)

gmmls_bf_abun_r_1   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m2_r <- brm(
  gmmls_bf_abun_r_1 + gmmls_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m2_r <- add_criterion(gmmls_m2_r, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r, gmmls_m1_r, gmmls_m2_r)
summary(gmmls_m2_r)

gmmls_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

gmmls_m3_r <- brm(
  gmmls_bf_abun_r_1 + gmmls_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m3_r <- add_criterion(gmmls_m3_r, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r, gmmls_m1_r, gmmls_m2_r, gmmls_m3_r)
summary(gmmls_m3_r)

gmmls_bf_abun_r_2   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gmmls_priors_r_2 <- c(
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gmmls_m4_r <- brm(
  gmmls_bf_abun_r_2 + gmmls_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m4_r <- add_criterion(gmmls_m4_r, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r, gmmls_m1_r, gmmls_m2_r, gmmls_m3_r, gmmls_m4_r)
summary(gmmls_m4_r)
bayes_R2(gmmls_m4_r)

### Leaf-litter arthropods:

#### Full (All paths)

llart_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
llart_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

llart_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
llart_fit_full_r <- brm(
  llart_bf_abun + llart_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(llart_fit_full_r)
pp_check(llart_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Arthropods - Abundance")
pp_check(llart_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Arthropods - Richness")
pp_check(llart_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(llart_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(llart_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(llart_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(llart_fit_full_r, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

llart_fit_full_r <- add_criterion(llart_fit_full_r, "loo", moment_match = TRUE) # improved modelling for highly influential observation

llart_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

llart_m1_r <- brm(
  llart_bf_abun_1_r + llart_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r,
  cores = 4, chains = 4, iter = 2000
)
llart_m1_r <- add_criterion(llart_m1_r, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r, llart_m1_r)
summary(llart_m1_r)

llart_bf_r_rich_1    <- bf(rr_rich_mn ~ DeltaIndex1_s + abundance_s, family = gaussian())

llart_m2_r <- brm(
  llart_bf_abun_1_r + llart_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r,
  cores = 4, chains = 4, iter = 2000
)
llart_m2_r <- add_criterion(llart_m2_r, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r, llart_m1_r, llart_m2_r)
summary(llart_m2_r)

llart_bf_r_rich_2   <- bf(rr_rich_mn ~ abundance_s, family = gaussian())

llart_m3_r <- brm(
  llart_bf_abun_1_r + llart_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r,
  cores = 4, chains = 4, iter = 2000
)
llart_m3_r <- add_criterion(llart_m3_r, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r, llart_m1_r, llart_m2_r, llart_m3_r)
summary(llart_m3_r)

llart_bf_r_rich_3   <- bf(rr_rich_mn ~ 1, family = gaussian())
llart_priors_r_2 <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

llart_m4_r <- brm(
  llart_bf_abun_1_r + llart_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
llart_m4_r <- add_criterion(llart_m4_r, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r, llart_m1_r, llart_m2_r, llart_m3_r, llart_m4_r)
summary(llart_m4_r)

llart_bf_abun_2_r   <- bf(abundance ~ 1, family = negbinomial())
llart_priors_r_3 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

llart_m5_r <- brm(
  llart_bf_abun_2_r + llart_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_3,
  cores = 4, chains = 4, iter = 2000
)
llart_m5_r <- add_criterion(llart_m5_r, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r, llart_m1_r, llart_m2_r, llart_m3_r, llart_m4_r, llart_m5_r)
summary(llart_m5_r)
bayes_R2(llart_m5_r)

### Moths:
hist(data_all$moths$rr_rich_mn)

#### Full (All paths)

moths_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
moths_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

moths_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)
moths_fit_full_r <- brm(
  moths_bf_abun + moths_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(moths_fit_full_r)
pp_check(moths_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Moths - Abundance")
pp_check(moths_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Moths - Richness")
pp_check(moths_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(moths_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(moths_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(moths_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(moths_fit_full_r, resp = "rrrichmn")[, "Estimate"])

# The very heavy left tail makes the model bad because there is low variance in the data

#### Model selection:
# elpd difference needs to be larger than twice its standard error

moths_fit_full_r <- add_criterion(moths_fit_full_r, "loo", moment_match = TRUE) # improved modelling for highly influential observation

moths_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

moths_m1_r <- brm(
  moths_bf_abun + moths_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r,
  cores = 4, chains = 4, iter = 2000
)
moths_m1_r <- add_criterion(moths_m1_r, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r, moths_m1_r)
summary(moths_m1_r)

moths_bf_r_rich_2    <- bf(rr_rich_mn ~ abundance_s, family = gaussian())

moths_m2_r <- brm(
  moths_bf_abun + moths_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r,
  cores = 4, chains = 4, iter = 2000
)
moths_m2_r <- add_criterion(moths_m2_r, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r, moths_m1_r, moths_m2_r)
summary(moths_m2_r)

moths_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

moths_m3_r <- brm(
  moths_bf_abun_1_r + moths_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r,
  cores = 4, chains = 4, iter = 2000
)
moths_m3_r <- add_criterion(moths_m3_r, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r, moths_m1_r, moths_m2_r, moths_m3_r)
summary(moths_m3_r)

moths_bf_abun_2_r   <- bf(abundance ~ 1, family = negbinomial())
moths_priors_r_2 <- c(
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

moths_m4_r <- brm(
  moths_bf_abun_2_r + moths_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
moths_m4_r <- add_criterion(moths_m4_r, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r, moths_m1_r, moths_m2_r, moths_m3_r, moths_m4_r)
summary(moths_m4_r)
bayes_R2(moths_m4_r)

### Nocturnal insects:

#### Full (All paths)

nocin_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = hurdle_lognormal())
nocin_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

nocin_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)
nocin_fit_full_r <- brm(
  nocin_bf_abun + nocin_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(nocin_fit_full_r)
pp_check(nocin_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Noc Insects - Abundance")
pp_check(nocin_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Noc Insects - Richness")
pp_check(nocin_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(nocin_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(nocin_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(nocin_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(nocin_fit_full_r, resp = "rrrichmn")[, "Estimate"])

# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

nocin_fit_full_r <- add_criterion(nocin_fit_full_r, "loo", moment_match = TRUE)

nocin_bf_r_rich_1    <- bf(rr_rich_mn ~ 1, family = gaussian())
nocin_priors_r_2 <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

nocin_m1_r <- brm(
  nocin_bf_abun + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m1_r <- add_criterion(nocin_m1_r, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r, nocin_m1_r)
summary(nocin_m1_r)

nocin_bf_abun_r_1   <- bf(abundance ~ DeltaIndex1_s, family = hurdle_lognormal())

nocin_m2_r <- brm(
  nocin_bf_abun_r_1 + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m2_r <- add_criterion(nocin_m2_r, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r, nocin_m1_r, nocin_m2_r)
summary(nocin_m2_r)

nocin_bf_abun_r_2   <- bf(abundance ~ 1, family = hurdle_lognormal())
nocin_priors_r_3 <- c(
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

nocin_m3_r <- brm(
  nocin_bf_abun_r_2 + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_3,
  cores = 4, chains = 4, iter = 2000
)
nocin_m3_r <- add_criterion(nocin_m3_r, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r, nocin_m1_r, nocin_m2_r, nocin_m3_r)
summary(nocin_m3_r)
bayes_R2(nocin_m3_r)

### Seedlings:

#### Full (All paths)

sdlngs_bf_abun   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_r_rich    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

sdlngs_priors_r <- c(
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(2, 0.5), class = shape, resp = abundance),
  prior(beta(1, 7), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.3), class = sigma, resp = rrrichmn)
)
sdlngs_fit_full_r <- brm(
  sdlngs_bf_abun + sdlngs_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r,
  cores = 4, chains = 4, iter = 2000
)

summary(sdlngs_fit_full_r)
pp_check(sdlngs_fit_full_r, resp = "abundance", ndraws = 100) + ggtitle("Seedlings - Abundance")
pp_check(sdlngs_fit_full_r, resp = "rrrichmn", ndraws = 100) + ggtitle("Seedlings - Richness")
pp_check(sdlngs_fit_full_r, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_r, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_r, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(sdlngs_fit_full_r, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(sdlngs_fit_full_r, resp = "rrrichmn")[, "Estimate"], fitted(sdlngs_fit_full_r, resp = "rrrichmn")[, "Estimate"])
hist(residuals(sdlngs_fit_full_r, resp = "rrrichmn")[, "Estimate"])

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sdlngs_fit_full_r <- add_criterion(sdlngs_fit_full_r, "loo") 

sdlngs_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

sdlngs_m1_r <- brm(
  sdlngs_bf_abun + sdlngs_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m1_r <- add_criterion(sdlngs_m1_r, "loo")

loo_compare(sdlngs_fit_full_r, sdlngs_m1_r)
summary(sdlngs_m1_r)

sdlngs_bf_abun_1_r   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m2_r <- brm(
  sdlngs_bf_abun_1_r + sdlngs_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m2_r <- add_criterion(sdlngs_m2_r, "loo")

loo_compare(sdlngs_fit_full_r, sdlngs_m1_r, sdlngs_m2_r)
summary(sdlngs_m2_r)

sdlngs_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

sdlngs_m3_r <- brm(
  sdlngs_bf_abun_1_r + sdlngs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m3_r <- add_criterion(sdlngs_m3_r, "loo")

loo_compare(sdlngs_fit_full_r, sdlngs_m1_r, sdlngs_m2_r, sdlngs_m3_r)
summary(sdlngs_m3_r)
bayes_R2(sdlngs_m3_r)

###########################
#### Including RegTime ####
###########################

# for (taxon in names(data_all)) {
#   
#   plot_data <- data_all[[taxon]] %>%
#     mutate(RegTime = if_else(RegTime == 120, 55, RegTime)) %>%
#     select(Plot_ID, RegTime, raw_rich, rr_rich_mn) %>%
#     pivot_longer(cols = c(raw_rich, rr_rich_mn),
#                  names_to = "metric",
#                  values_to = "value") %>%
#     mutate(
#       color_group = case_when(
#         startsWith(Plot_ID, "C") ~ "orange",
#         startsWith(Plot_ID, "P") ~ "green",
#         TRUE ~ "darkgreen"
#       ),
#       metric = factor(metric,
#                       levels = c("raw_rich", "rr_rich_mn"),
#                       labels = c("Raw richness", "Rarefied richness"))
#     )
#   
#   p <- ggplot(plot_data, aes(x = RegTime, y = value, color = color_group)) +
#     geom_point(alpha = 0.7, size = 2) +
#     scale_color_identity(
#       guide = "legend",
#       labels = c("darkgreen" = "Old-growth", "green" = "Pasture", "orange" = "Cacao"),
#       breaks = c("orange", "green", "darkgreen")
#     ) +
#     facet_wrap(~ metric, scales = "free_y") +
#     labs(title = taxon,
#          x = "Recovery time (years)", y = "Richness", color = "Land use") +
#     theme_bw() +
#     theme(legend.position = "bottom")
#   
#   ggsave(paste0("Output/Figures/Response/richness_regtime_", taxon, ".png"),
#          plot = p, width = 8, height = 4)
# }

data_all <- lapply(data_all, function(df) {
  df %>%
    mutate(R_RegTime_s = scale(R_RegTime)[,1],
           MeanIndex1_s  = scale(MeanIndex1)[,1],
           DeltaIndex1_s = scale(DeltaIndex1)[,1],
           abundance_s   = scale(abundance)[,1])
})

### Multicolinearity:

lapply(data_all, function(df) cor(df$MeanIndex1_s, df$DeltaIndex1_s))
lapply(data_all, function(df) cor(df$abundance_s, df$DeltaIndex1_s))
lapply(data_all, function(df) cor(df$MeanIndex1_s, df$abundance_s))

lapply(data_all, function(df) cor(df$MeanIndex1_s, df$R_RegTime_s))
lapply(data_all, function(df) cor(df$R_RegTime_s, df$DeltaIndex1_s))
lapply(data_all, function(df) cor(df$R_RegTime_s, df$abundance_s))

# High correlations between regtime and meanindex, but this isnt an issue because of the model structure

#######################################################################
#### REGTIME SEM with the full data set and non-standardized data: ####
#######################################################################

## SEMs:

### Ants:

#### Full (All paths)

ants_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = poisson())
ants_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

ants_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

ants_fit_full_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(ants_fit_full_ns_rt)
pp_check(ants_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Ants - Abundance")
pp_check(ants_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Ants - Richness")
pp_check(ants_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(ants_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

ants_fit_full_ns_rt <- add_criterion(ants_fit_full_ns_rt, "loo")

ants_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

ants_m1_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
ants_m1_ns_rt <- add_criterion(ants_m1_ns_rt, "loo")

loo_compare(ants_fit_full_ns_rt, ants_m1_ns_rt)
summary(ants_m1_ns_rt)

ants_bf_rich_2    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = poisson())

ants_m2_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
ants_m2_ns_rt <- add_criterion(ants_m2_ns_rt, "loo")

loo_compare(ants_fit_full_ns_rt, ants_m1_ns_rt, ants_m2_ns_rt)
summary(ants_m2_ns_rt)

ants_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = poisson())

ants_m3_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
ants_m3_ns_rt <- add_criterion(ants_m3_ns_rt, "loo")

loo_compare(ants_fit_full_ns_rt, ants_m1_ns_rt, ants_m2_ns_rt, ants_m3_ns_rt)
summary(ants_m3_ns_rt)

ants_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = poisson())

ants_m4_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_1 + ants_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
ants_m4_ns_rt <- add_criterion(ants_m4_ns_rt, "loo")

loo_compare(ants_fit_full_ns_rt, ants_m1_ns_rt, ants_m2_ns_rt, ants_m3_ns_rt, ants_m4_ns_rt)
summary(ants_m4_ns_rt)

ants_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = poisson())

ants_m5_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_2 + ants_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
ants_m5_ns_rt <- add_criterion(ants_m5_ns_rt, "loo")

loo_compare(ants_fit_full_ns_rt, ants_m1_ns_rt, ants_m2_ns_rt, ants_m3_ns_rt, ants_m4_ns_rt, ants_m5_ns_rt)
summary(ants_m5_ns_rt)
bayes_R2(ants_m5_ns_rt)

### Bats:

#### Full (All paths)

bats_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bats_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

bats_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
bats_fit_full_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bats_fit_full_ns_rt)
pp_check(bats_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bats - Abundance")
pp_check(bats_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bats - Richness")
pp_check(bats_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bats_fit_full_ns_rt <- add_criterion(bats_fit_full_ns_rt, "loo")

bats_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

bats_m1_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_1 + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m1_ns_rt <- add_criterion(bats_m1_ns_rt, "loo")

loo_compare(bats_fit_full_ns_rt, bats_m1_ns_rt)
summary(bats_m1_ns_rt)

bats_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

bats_m2_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_2 + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m2_ns_rt <- add_criterion(bats_m2_ns_rt, "loo")

loo_compare(bats_fit_full_ns_rt, bats_m1_ns_rt, bats_m2_ns_rt)
summary(bats_m2_ns_rt)

bats_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
bats_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

bats_m3_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m3_ns_rt <- add_criterion(bats_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_ns_rt, bats_m1_ns_rt, bats_m2_ns_rt, bats_m3_ns_rt)
summary(bats_m3_ns_rt)

bats_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = poisson())

bats_m4_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m4_ns_rt <- add_criterion(bats_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_ns_rt, bats_m1_ns_rt, bats_m2_ns_rt, bats_m3_ns_rt, bats_m4_ns_rt)
summary(bats_m4_ns_rt)

bats_bf_rich_2    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = poisson())

bats_m5_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m5_ns_rt <- add_criterion(bats_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_ns_rt, bats_m1_ns_rt, bats_m2_ns_rt, bats_m3_ns_rt, bats_m4_ns_rt, bats_m5_ns_rt)
summary(bats_m5_ns_rt)

bats_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = poisson())

bats_m6_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m6_ns_rt <- add_criterion(bats_m6_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_ns_rt, bats_m1_ns_rt, bats_m2_ns_rt, bats_m3_ns_rt, bats_m4_ns_rt, bats_m5_ns_rt, bats_m6_ns_rt)
summary(bats_m6_ns_rt)
bayes_R2(bats_m6_ns_rt)

### Bacteria:
# Highly overdispersed data with only n = 32.

#### Full (All paths)

bact_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = lognormal())
bact_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

bact_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)
bact_fit_full_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bact_fit_full_ns_rt)
pp_check(bact_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bact - Abundance")
pp_check(bact_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bact - Richness")
pp_check(bact_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bact_fit_full_ns_rt <- add_criterion(bact_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

bact_bf_abun_1   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s, family = lognormal())

bact_m1_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m1_ns_rt <- add_criterion(bact_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_ns_rt, bact_m1_ns_rt)
summary(bact_m1_ns_rt)

bact_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

bact_m2_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m2_ns_rt <- add_criterion(bact_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_ns_rt, bact_m1_ns_rt, bact_m2_ns_rt)
summary(bact_m2_ns_rt)

bact_bf_rich_2    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = negbinomial())

bact_m3_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m3_ns_rt <- add_criterion(bact_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_ns_rt, bact_m1_ns_rt, bact_m2_ns_rt, bact_m3_ns_rt)
summary(bact_m3_ns_rt)

bact_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

bact_m4_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m4_ns_rt <- add_criterion(bact_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_ns_rt, bact_m1_ns_rt, bact_m2_ns_rt, bact_m3_ns_rt, bact_m4_ns_rt)
summary(bact_m4_ns_rt)

bact_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = lognormal())

bact_m5_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_2 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m5_ns_rt <- add_criterion(bact_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_ns_rt, bact_m1_ns_rt, bact_m2_ns_rt, bact_m3_ns_rt, bact_m4_ns_rt, bact_m5_ns_rt)
summary(bact_m5_ns_rt)

bact_bf_abun_3   <- bf(abundance ~ 1, family = lognormal())
bact_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)
bact_m6_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_3 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m6_ns_rt <- add_criterion(bact_m6_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_ns_rt, bact_m1_ns_rt, bact_m2_ns_rt, bact_m3_ns_rt, bact_m4_ns_rt, bact_m5_ns_rt, bact_m6_ns_rt)
summary(bact_m6_ns_rt)
bayes_R2(bact_m6_ns_rt)

### Bees:

#### Full (All paths)

bees_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bees_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

bees_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(3, 0.5), class = shape, resp = rawrich)
)
bees_fit_full_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bees_fit_full_ns_rt)
pp_check(bees_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bees - Abundance")
pp_check(bees_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bees - Richness")
pp_check(bees_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bees_fit_full_ns_rt <- add_criterion(bees_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

bees_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + abundance_s, family = negbinomial())

bees_m1_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m1_ns_rt <- add_criterion(bees_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_ns_rt, bees_m1_ns_rt)
summary(bees_m1_ns_rt)

bees_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = negbinomial())

bees_m2_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_1 + bees_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m2_ns_rt <- add_criterion(bees_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_ns_rt, bees_m1_ns_rt, bees_m2_ns_rt)
summary(bees_m2_ns_rt)

bees_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s, family = negbinomial())

bees_m3_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_1 + bees_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m3_ns_rt <- add_criterion(bees_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_ns_rt, bees_m1_ns_rt, bees_m2_ns_rt, bees_m3_ns_rt)
summary(bees_m3_ns_rt)

bees_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = negbinomial())

bees_m4_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_1 + bees_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m4_ns_rt <- add_criterion(bees_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_ns_rt, bees_m1_ns_rt, bees_m2_ns_rt, bees_m3_ns_rt, bees_m4_ns_rt)
summary(bees_m4_ns_rt)

bees_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

bees_m5_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m5_ns_rt <- add_criterion(bees_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_ns_rt, bees_m1_ns_rt, bees_m2_ns_rt, bees_m3_ns_rt, bees_m4_ns_rt, bees_m5_ns_rt)
summary(bees_m5_ns_rt)
bayes_R2(bees_m5_ns_rt)

### Dung beetles:

#### Full (All paths)

dbtl_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
dbtl_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

dbtl_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
dbtl_fit_full_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun + dbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(dbtl_fit_full_ns_rt)
pp_check(dbtl_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Dung Beetles - Abundance")
pp_check(dbtl_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Dung Beetles - Richness")
pp_check(dbtl_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

dbtl_fit_full_ns_rt <- add_criterion(dbtl_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

dbtl_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

dbtl_m1_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m1_ns_rt <- add_criterion(dbtl_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full_ns_rt, dbtl_m1_ns_rt)
summary(dbtl_m1_ns_rt)

dbtl_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + abundance_s, family = poisson())

dbtl_m2_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m2_ns_rt <- add_criterion(dbtl_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full_ns_rt, dbtl_m1_ns_rt, dbtl_m2_ns_rt)
summary(dbtl_m2_ns_rt)

dbtl_bf_rich_2    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = poisson())

dbtl_m3_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m3_ns_rt <- add_criterion(dbtl_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full_ns_rt, dbtl_m1_ns_rt, dbtl_m2_ns_rt, dbtl_m3_ns_rt)
summary(dbtl_m3_ns_rt)

dbtl_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

dbtl_m4_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m4_ns_rt <- add_criterion(dbtl_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full_ns_rt, dbtl_m1_ns_rt, dbtl_m2_ns_rt, dbtl_m3_ns_rt, dbtl_m4_ns_rt)
summary(dbtl_m4_ns_rt)

dbtl_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = poisson())

dbtl_m5_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m5_ns_rt <- add_criterion(dbtl_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(dbtl_fit_full_ns_rt, dbtl_m1_ns_rt, dbtl_m2_ns_rt, dbtl_m3_ns_rt, dbtl_m4_ns_rt, dbtl_m5_ns_rt)
summary(dbtl_m5_ns_rt)
bayes_R2(dbtl_m5_ns_rt)

### Saproxylic beetles:

#### Full (All paths)

sbtl_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
sbtl_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

sbtl_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
sbtl_fit_full_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sbtl_fit_full_ns_rt)
pp_check(sbtl_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Saprox Beetles - Abundance")
pp_check(sbtl_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Saprox Beetles - Richness")
pp_check(sbtl_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sbtl_fit_full_ns_rt <- add_criterion(sbtl_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

sbtl_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + abundance_s, family = negbinomial())

sbtl_m1_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

sbtl_m1_ns_rt <- add_criterion(sbtl_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_ns_rt, sbtl_m1_ns_rt)
summary(sbtl_m1_ns_rt)

sbtl_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = negbinomial())

sbtl_m2_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

sbtl_m2_ns_rt <- add_criterion(sbtl_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_ns_rt, sbtl_m1_ns_rt, sbtl_m2_ns_rt)
summary(sbtl_m2_ns_rt)

sbtl_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

sbtl_m3_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_1 + sbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

sbtl_m3_ns_rt <- add_criterion(sbtl_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_ns_rt, sbtl_m1_ns_rt, sbtl_m2_ns_rt, sbtl_m3_ns_rt)
summary(sbtl_m3_ns_rt)

sbtl_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

sbtl_m4_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

sbtl_m4_ns_rt <- add_criterion(sbtl_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_ns_rt, sbtl_m1_ns_rt, sbtl_m2_ns_rt, sbtl_m3_ns_rt, sbtl_m4_ns_rt)
summary(sbtl_m4_ns_rt)

sbtl_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = negbinomial())

sbtl_m5_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m5_ns_rt <- add_criterion(sbtl_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_ns_rt, sbtl_m1_ns_rt, sbtl_m2_ns_rt, sbtl_m3_ns_rt, sbtl_m4_ns_rt, sbtl_m5_ns_rt)
summary(sbtl_m5_ns_rt)

sbtl_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
sbtl_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
sbtl_m6_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_3 + sbtl_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m6_ns_rt <- add_criterion(sbtl_m6_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_ns_rt, sbtl_m1_ns_rt, sbtl_m2_ns_rt, sbtl_m3_ns_rt, sbtl_m4_ns_rt, sbtl_m5_ns_rt, sbtl_m6_ns_rt)
summary(sbtl_m6_ns_rt)
bayes_R2(sbtl_m6_ns_rt)

### Frogs:

#### Full (All paths)

frogs_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
frogs_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = poisson())

frogs_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
frogs_fit_full_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun + frogs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(frogs_fit_full_ns_rt)
pp_check(frogs_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Frogs - Abundance")
pp_check(frogs_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Frogs - Richness")
pp_check(frogs_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

frogs_fit_full_ns_rt <- add_criterion(frogs_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

frogs_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

frogs_m1_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m1_ns_rt <- add_criterion(frogs_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_ns_rt, frogs_m1_ns_rt)
summary(frogs_m1_ns_rt)

frogs_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = poisson())

frogs_m2_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m2_ns_rt <- add_criterion(frogs_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_ns_rt, frogs_m1_ns_rt, frogs_m2_ns_rt)
summary(frogs_m2_ns_rt)

frogs_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

frogs_m3_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m3_ns_rt <- add_criterion(frogs_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_ns_rt, frogs_m1_ns_rt, frogs_m2_ns_rt, frogs_m3_ns_rt)
summary(frogs_m3_ns_rt)

frogs_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = poisson())

frogs_m4_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m4_ns_rt <- add_criterion(frogs_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_ns_rt, frogs_m1_ns_rt, frogs_m2_ns_rt, frogs_m3_ns_rt, frogs_m4_ns_rt)
summary(frogs_m4_ns_rt)

frogs_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = poisson())

frogs_m5_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m5_ns_rt <- add_criterion(frogs_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_ns_rt, frogs_m1_ns_rt, frogs_m2_ns_rt, frogs_m3_ns_rt, frogs_m4_ns_rt, frogs_m5_ns_rt)
# elpd diff almost x2 se. will keep m4
summary(frogs_m4_ns_rt) 
bayes_R2(frogs_m4_ns_rt)

### Frugivorous birds:

#### Full (All paths)

fbirds_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
fbirds_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich),
  prior(beta(2, 8), class = zi, resp = rawrich)
)
fbirds_fit_full_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(fbirds_fit_full_ns_rt)
pp_check(fbirds_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("FBirds - Abundance")
pp_check(fbirds_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("FBirds - Richness")
pp_check(fbirds_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

fbirds_fit_full_ns_rt <- add_criterion(fbirds_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

fbirds_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m1_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_1 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m1_ns_rt <- add_criterion(fbirds_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_ns_rt, fbirds_m1_ns_rt)
summary(fbirds_m1_ns_rt)

fbirds_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_m2_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_1 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m2_ns_rt <- add_criterion(fbirds_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_ns_rt, fbirds_m1_ns_rt, fbirds_m2_ns_rt)
summary(fbirds_m2_ns_rt)

fbirds_bf_abun_2   <- bf(abundance ~ DeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m3_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_2 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m3_ns_rt <- add_criterion(fbirds_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_ns_rt, fbirds_m1_ns_rt, fbirds_m2_ns_rt, fbirds_m3_ns_rt)
summary(fbirds_m3_ns_rt)

fbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
fbirds_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich),
  prior(beta(2, 8), class = zi, resp = rawrich)
)
fbirds_m4_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m4_ns_rt <- add_criterion(fbirds_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_ns_rt, fbirds_m1_ns_rt, fbirds_m2_ns_rt, fbirds_m3_ns_rt, fbirds_m4_ns_rt)
summary(fbirds_m4_ns_rt)

bayes_R2(fbirds_m4_ns_rt)

### Ground-dwelling birds:

#### Full (All paths)

gbirds_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gbirds_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(beta(5, 4), class = zi, resp = rawrich)
)
gbirds_fit_full_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)

summary(gbirds_fit_full_ns_rt)
pp_check(gbirds_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("GBirds - Abundance")
pp_check(gbirds_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("GBirds - Richness")
pp_check(gbirds_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gbirds_fit_full_ns_rt <- add_criterion(gbirds_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

gbirds_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m1_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m1_ns_rt <- add_criterion(gbirds_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_ns_rt, gbirds_m1_ns_rt)
summary(gbirds_m1_ns_rt)

gbirds_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_m2_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m2_ns_rt <- add_criterion(gbirds_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_ns_rt, gbirds_m1_ns_rt, gbirds_m2_ns_rt)
summary(gbirds_m2_ns_rt)

gbirds_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = zero_inflated_poisson())

gbirds_m3_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m3_ns_rt <- add_criterion(gbirds_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_ns_rt, gbirds_m1_ns_rt, gbirds_m2_ns_rt, gbirds_m3_ns_rt)
summary(gbirds_m3_ns_rt)

gbirds_bf_abun_2   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m4_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_2 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m4_ns_rt <- add_criterion(gbirds_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_ns_rt, gbirds_m1_ns_rt, gbirds_m2_ns_rt, gbirds_m3_ns_rt, gbirds_m4_ns_rt)
summary(gbirds_m4_ns_rt)

gbirds_bf_abun_3   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gbirds_m5_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_3 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m5_ns_rt <- add_criterion(gbirds_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_ns_rt, gbirds_m1_ns_rt, gbirds_m2_ns_rt, gbirds_m3_ns_rt, gbirds_m4_ns_rt, gbirds_m5_ns_rt)
summary(gbirds_m5_ns_rt)

gbirds_bf_abun_4   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gbirds_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(beta(5, 4), class = zi, resp = rawrich)
)
gbirds_m6_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_4 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m6_ns_rt <- add_criterion(gbirds_m6_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_ns_rt, gbirds_m1_ns_rt, gbirds_m2_ns_rt, gbirds_m3_ns_rt, gbirds_m4_ns_rt, gbirds_m5_ns_rt, gbirds_m6_ns_rt)
summary(gbirds_m6_ns_rt)
bayes_R2(gbirds_m6_ns_rt)

### Ground mammals:

#### Full (All paths)

gmmls_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gmmls_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich), 
  prior(beta(2, 8), class = zi, resp = rawrich)
)
gmmls_fit_full_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun + gmmls_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(gmmls_fit_full_ns_rt)
pp_check(gmmls_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("GMammals - Abundance")
pp_check(gmmls_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("GMammals - Richness")
pp_check(gmmls_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gmmls_fit_full_ns_rt <- add_criterion(gmmls_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

gmmls_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_m1_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun + gmmls_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m1_ns_rt <- add_criterion(gmmls_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_ns_rt, gmmls_m1_ns_rt)
summary(gmmls_m1_ns_rt)

gmmls_bf_abun_1   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m2_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m2_ns_rt <- add_criterion(gmmls_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_ns_rt, gmmls_m1_ns_rt, gmmls_m2_ns_rt)
summary(gmmls_m2_ns_rt)

gmmls_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = zero_inflated_poisson())

gmmls_m3_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m3_ns_rt <- add_criterion(gmmls_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_ns_rt, gmmls_m1_ns_rt, gmmls_m2_ns_rt, gmmls_m3_ns_rt)
summary(gmmls_m3_ns_rt)

gmmls_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m4_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_2 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m4_ns_rt <- add_criterion(gmmls_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_ns_rt, gmmls_m1_ns_rt, gmmls_m2_ns_rt, gmmls_m3_ns_rt, gmmls_m4_ns_rt)
summary(gmmls_m4_ns_rt)

gmmls_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gmmls_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich), 
  prior(beta(2, 8), class = zi, resp = rawrich)
)

gmmls_m5_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_3 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m5_ns_rt <- add_criterion(gmmls_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_ns_rt, gmmls_m1_ns_rt, gmmls_m2_ns_rt, gmmls_m3_ns_rt, gmmls_m4_ns_rt, gmmls_m5_ns_rt)
summary(gmmls_m5_ns_rt)
bayes_R2(gmmls_m5_ns_rt)

### Leaf-litter arthropods:

#### Full (All paths)

llart_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
llart_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

llart_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(20, 1), class = shape, resp = rawrich)
)
llart_fit_full_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(llart_fit_full_ns_rt)
pp_check(llart_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Arthropods - Abundance")
pp_check(llart_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Arthropods - Richness")
pp_check(llart_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

llart_fit_full_ns_rt <- add_criterion(llart_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

llart_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = negbinomial())

llart_m1_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_1 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m1_ns_rt <- add_criterion(llart_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_ns_rt, llart_m1_ns_rt)
summary(llart_m1_ns_rt)

llart_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

llart_m2_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m2_ns_rt <- add_criterion(llart_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_ns_rt, llart_m1_ns_rt, llart_m2_ns_rt)
summary(llart_m2_ns_rt)

llart_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

llart_m3_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m3_ns_rt <- add_criterion(llart_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_ns_rt, llart_m1_ns_rt, llart_m2_ns_rt, llart_m3_ns_rt)
summary(llart_m3_ns_rt)

llart_bf_rich_2    <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = negbinomial())

llart_m4_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m4_ns_rt <- add_criterion(llart_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_ns_rt, llart_m1_ns_rt, llart_m2_ns_rt, llart_m3_ns_rt, llart_m4_ns_rt)
summary(llart_m4_ns_rt)

llart_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
llart_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(20, 1), class = shape, resp = rawrich)
)

llart_m5_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_3 + llart_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
llart_m5_ns_rt <- add_criterion(llart_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_ns_rt, llart_m1_ns_rt, llart_m2_ns_rt, llart_m3_ns_rt, llart_m4_ns_rt, llart_m5_ns_rt)
summary(llart_m5_ns_rt)
bayes_R2(llart_m5_ns_rt)

### Moths:

#### Full (All paths)

moths_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
moths_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

moths_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(15, 0.5), class = shape, resp = rawrich)
)
moths_fit_full_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(moths_fit_full_ns_rt)
pp_check(moths_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Moths - Abundance")
pp_check(moths_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Moths - Richness")
pp_check(moths_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

moths_fit_full_ns_rt <- add_criterion(moths_fit_full_ns_rt, "loo") # improved modelling for highly influential observation

moths_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = negbinomial())

moths_m1_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m1_ns_rt <- add_criterion(moths_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_ns_rt, moths_m1_ns_rt)
summary(moths_m1_ns_rt)

moths_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

moths_m2_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m2_ns_rt <- add_criterion(moths_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_ns_rt, moths_m1_ns_rt, moths_m2_ns_rt)
summary(moths_m2_ns_rt)

moths_bf_rich_1   <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

moths_m3_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m3_ns_rt <- add_criterion(moths_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_ns_rt, moths_m1_ns_rt, moths_m2_ns_rt, moths_m3_ns_rt)
summary(moths_m3_ns_rt)

moths_bf_rich_2   <- bf(raw_rich ~ DeltaIndex1_s + abundance_s, family = negbinomial())

moths_m4_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m4_ns_rt <- add_criterion(moths_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_ns_rt, moths_m1_ns_rt, moths_m2_ns_rt, moths_m3_ns_rt, moths_m4_ns_rt)
summary(moths_m4_ns_rt)

moths_bf_rich_3   <- bf(raw_rich ~ abundance_s, family = negbinomial())

moths_m5_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m5_ns_rt <- add_criterion(moths_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_ns_rt, moths_m1_ns_rt, moths_m2_ns_rt, moths_m3_ns_rt, moths_m4_ns_rt, moths_m5_ns_rt)
summary(moths_m5_ns_rt)

moths_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
moths_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(15, 0.5), class = shape, resp = rawrich)
)
moths_m6_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_3 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
moths_m6_ns_rt <- add_criterion(moths_m6_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_ns_rt, moths_m1_ns_rt, moths_m2_ns_rt, moths_m3_ns_rt, moths_m4_ns_rt, moths_m5_ns_rt, moths_m6_ns_rt)
summary(moths_m6_ns_rt)
bayes_R2(moths_m6_ns_rt)

### Nocturnal insects:

#### Full (All paths)

nocin_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = hurdle_lognormal())
nocin_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

nocin_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.3), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(18, 1), class = shape, resp = rawrich)
)
nocin_fit_full_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(nocin_fit_full_ns_rt)
pp_check(nocin_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Noc Insects - Abundance")
pp_check(nocin_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Noc Insects - Richness")
pp_check(nocin_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

nocin_fit_full_ns_rt <- add_criterion(nocin_fit_full_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

nocin_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = hurdle_lognormal())

nocin_m1_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m1_ns_rt <- add_criterion(nocin_m1_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_ns_rt, nocin_m1_ns_rt)
summary(nocin_m1_ns_rt)

nocin_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = negbinomial())

nocin_m2_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m2_ns_rt <- add_criterion(nocin_m2_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_ns_rt, nocin_m1_ns_rt, nocin_m2_ns_rt)
summary(nocin_m2_ns_rt)

nocin_bf_rich_2    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = negbinomial())

nocin_m3_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m3_ns_rt <- add_criterion(nocin_m3_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_ns_rt, nocin_m1_ns_rt, nocin_m2_ns_rt, nocin_m3_ns_rt)
summary(nocin_m3_ns_rt)

nocin_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

nocin_m4_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m4_ns_rt <- add_criterion(nocin_m4_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_ns_rt, nocin_m1_ns_rt, nocin_m2_ns_rt, nocin_m3_ns_rt, nocin_m4_ns_rt)
summary(nocin_m4_ns_rt)

nocin_bf_abun_2   <- bf(abundance ~ DeltaIndex1_s, family = hurdle_lognormal())

nocin_m5_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_2 + nocin_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m5_ns_rt <- add_criterion(nocin_m5_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_ns_rt, nocin_m1_ns_rt, nocin_m2_ns_rt, nocin_m3_ns_rt, nocin_m4_ns_rt, nocin_m5_ns_rt)
summary(nocin_m5_ns_rt)

nocin_bf_abun_3   <- bf(abundance ~ 1, family = hurdle_lognormal())
nocin_priors_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 0.3), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(18, 1), class = shape, resp = rawrich)
)
nocin_m6_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m6_ns_rt <- add_criterion(nocin_m6_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_ns_rt, nocin_m1_ns_rt, nocin_m2_ns_rt, nocin_m3_ns_rt, nocin_m4_ns_rt, nocin_m5_ns_rt, nocin_m6_ns_rt)
summary(nocin_m6_ns_rt)
bayes_R2(nocin_m6_ns_rt)

### Seedlings:

#### Full (All paths)

sdlngs_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich    <- bf(raw_rich ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_priors_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(2, 0.5), class = shape, resp = abundance),
  prior(beta(1, 7), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(12, 1), class = shape, resp = rawrich),
  prior(beta(1, 7), class = zi, resp = rawrich)
)
sdlngs_fit_full_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sdlngs_fit_full_ns_rt)
pp_check(sdlngs_fit_full_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Seedlings - Abundance")
pp_check(sdlngs_fit_full_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Seedlings - Richness")
pp_check(sdlngs_fit_full_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sdlngs_fit_full_ns_rt <- add_criterion(sdlngs_fit_full_ns_rt, "loo") 

sdlngs_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m1_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m1_ns_rt <- add_criterion(sdlngs_m1_ns_rt, "loo", moment_match = "TRUE")

loo_compare(sdlngs_fit_full_ns_rt, sdlngs_m1_ns_rt)
summary(sdlngs_m1_ns_rt)

sdlngs_bf_rich_1    <- bf(raw_rich ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m2_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m2_ns_rt <- add_criterion(sdlngs_m2_ns_rt, "loo", moment_match = "TRUE")

loo_compare(sdlngs_fit_full_ns_rt, sdlngs_m1_ns_rt, sdlngs_m2_ns_rt)
summary(sdlngs_m2_ns_rt)

sdlngs_bf_rich_2    <- bf(raw_rich ~ MeanIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m3_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m3_ns_rt <- add_criterion(sdlngs_m3_ns_rt, "loo", moment_match = "TRUE")

loo_compare(sdlngs_fit_full_ns_rt, sdlngs_m1_ns_rt, sdlngs_m2_ns_rt, sdlngs_m3_ns_rt)
summary(sdlngs_m3_ns_rt)

sdlngs_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = zero_inflated_negbinomial())

sdlngs_m4_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_2 + sdlngs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m4_ns_rt <- add_criterion(sdlngs_m4_ns_rt, "loo", moment_match = "TRUE")

loo_compare(sdlngs_fit_full_ns_rt, sdlngs_m1_ns_rt, sdlngs_m2_ns_rt, sdlngs_m3_ns_rt, sdlngs_m4_ns_rt)
summary(sdlngs_m4_ns_rt)

sdlngs_bf_rich_3    <- bf(raw_rich ~ MeanIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m5_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_2 + sdlngs_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m5_ns_rt <- add_criterion(sdlngs_m5_ns_rt, "loo", moment_match = "TRUE")

loo_compare(sdlngs_fit_full_ns_rt, sdlngs_m1_ns_rt, sdlngs_m2_ns_rt, sdlngs_m3_ns_rt, sdlngs_m4_ns_rt, sdlngs_m5_ns_rt)
summary(sdlngs_m5_ns_rt)
bayes_R2(sdlngs_m5_ns_rt)

###################################################################
#### REGTIME SEM with the full data set and standardized data: ####
###################################################################
# To consider sds in the models:
# bf(rr_rich_mn | se(rare_sd, sigma = TRUE) ~ predictors)

# lapply(data_all, function(df) {
#   c(n_total    = nrow(df),
#     n_with_sd  = sum(!is.na(df$rr_rich_sd)),
#     n_lost     = sum(is.na(df$rr_rich_sd)))
# })

## Checking brms SEM model assumptions:

### Scale predictors
# Not needed because same explanatory variables as before
# ATTENTION: if we decide to only go with some plots (to be able to include sd in the models)
# per variable, we will need to rescale them here

### Distributions and transformations

lapply(data_all, function(df) {
  hist(df$rr_rich_mn,      main = unique(df$group), xlab = "rar_richness")
}) # !Ants have the same richness for all plots here, because of same abundance and richness in raw data 

### Overdispersion?
# No sense for gaussian data 

#### Richness:
# Issues:

### Multicolinearity:
# Not needed to test here because explanatory variables are the same as above. 

## SEMs:

### Ants:
# Same richness in all plots because raw richness is the same as abundance in all plots.
# Not even worth running the model

#### Full (All paths)

hist((data_all$ants$rr_rich_mn))

ants_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = poisson())
ants_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(3), class = sigma, resp = rrrichmn)
)

ants_fit_full_r_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ants, prior = ants_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(ants_fit_full_r_rt)
pp_check(ants_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Ants - Abundance")
pp_check(ants_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Ants - Richness")
pp_check(ants_fit_full_r_rt, resp = "abundance", type = "stat_2d",
         stat = c("mean", "sd"))
pp_check(ants_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d",
         stat = c("mean", "sd"))
pp_check(ants_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(ants_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) 
plot(residuals(ants_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(ants_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(ants_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

# !! Not really usable.. the diagnostics are terrible

#### Model selection:
# elpd difference needs to be larger than twice its standard error

### Bats:

#### Full (All paths)

bats_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bats_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bats_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
bats_fit_full_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun + bats_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bats_fit_full_r_rt)
pp_check(bats_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Bats - Abundance")
pp_check(bats_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Bats - Richness")
pp_check(bats_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(bats_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) 
plot(residuals(bats_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(bats_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(bats_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bats_fit_full_r_rt <- add_criterion(bats_fit_full_r_rt, "loo", moment_match = TRUE) 

bats_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = negbinomial())

bats_m1_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_1 + bats_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m1_r_rt <- add_criterion(bats_m1_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt)
summary(bats_m1_r_rt)

bats_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

bats_m2_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_2 + bats_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m2_r_rt <- add_criterion(bats_m2_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt, bats_m2_r_rt)
summary(bats_m2_r_rt)

bats_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = gaussian())

bats_m3_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_2 + bats_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m3_r_rt <- add_criterion(bats_m3_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt, bats_m2_r_rt, bats_m3_r_rt)
summary(bats_m3_r_rt)

bats_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
bats_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

bats_m4_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m4_r_rt <- add_criterion(bats_m4_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt, bats_m2_r_rt, bats_m3_r_rt, bats_m4_r_rt)
summary(bats_m4_r_rt)

bats_bf_r_rich_2    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s, family = gaussian())

bats_m5_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m5_r_rt <- add_criterion(bats_m5_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt, bats_m2_r_rt, bats_m3_r_rt, bats_m4_r_rt, bats_m5_r_rt)
summary(bats_m5_r_rt)

bats_bf_r_rich_3    <- bf(rr_rich_mn ~ R_RegTime_s, family = gaussian())

bats_m6_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m6_r_rt <- add_criterion(bats_m6_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt, bats_m2_r_rt, bats_m3_r_rt, bats_m4_r_rt, bats_m5_r_rt, bats_m6_r_rt)
summary(bats_m6_r_rt)

bats_bf_r_rich_4    <- bf(rr_rich_mn ~ 1, family = gaussian())
bats_priors_r_rt_3 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

bats_m7_r_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_r_rich_4 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bats, prior = bats_priors_r_rt_3,
  cores = 4, chains = 4, iter = 2000
)
bats_m7_r_rt <- add_criterion(bats_m7_r_rt, "loo", moment_match = TRUE) 

loo_compare(bats_fit_full_r_rt, bats_m1_r_rt, bats_m2_r_rt, bats_m3_r_rt, bats_m4_r_rt, bats_m5_r_rt, bats_m6_r_rt, bats_m7_r_rt)
summary(bats_m7_r_rt)
bayes_R2(bats_m7_r_rt)

### Bacteria:

hist(data_all$bact$rr_rich_mn)

#### Full (All paths)

bact_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = lognormal())
bact_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bact_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)
bact_fit_full_r_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bact_fit_full_r_rt)
pp_check(bact_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Bact - Abundance")
pp_check(bact_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Bact - Richness")
pp_check(bact_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(bact_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn") 
plot(residuals(bact_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(bact_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(bact_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bact_fit_full_r_rt <- add_criterion(bact_fit_full_r_rt, "loo")

bact_bf_r_rich_1    <- bf(rr_rich_mn ~ 1, family = gaussian())
bact_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)

bact_m1_r_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m1_r_rt <- add_criterion(bact_m1_r_rt, "loo")

loo_compare(bact_fit_full_r_rt, bact_m1_r_rt)
summary(bact_m1_r_rt)

bact_bf_abun_1   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s, family = lognormal())

bact_m2_r_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m2_r_rt <- add_criterion(bact_m2_r_rt, "loo")

loo_compare(bact_fit_full_r_rt, bact_m1_r_rt, bact_m2_r_rt)
summary(bact_m2_r_rt)

bact_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = lognormal())

bact_m3_r_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_2 + bact_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m3_r_rt <- add_criterion(bact_m3_r_rt, "loo")

loo_compare(bact_fit_full_r_rt, bact_m1_r_rt, bact_m2_r_rt, bact_m3_r_rt)
summary(bact_m3_r_rt)

bact_bf_abun_3   <- bf(abundance ~ 1, family = lognormal())
bact_priors_r_rt_3 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(exponential(0.001), class = sigma, resp = rrrichmn)
)

bact_m4_r_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_3 + bact_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bact, prior = bact_priors_r_rt_3,
  cores = 4, chains = 4, iter = 2000
)
bact_m4_r_rt <- add_criterion(bact_m4_r_rt, "loo")

loo_compare(bact_fit_full_r_rt, bact_m1_r_rt, bact_m2_r_rt, bact_m3_r_rt, bact_m4_r_rt)
summary(bact_m4_r_rt)
bayes_R2(bact_m4_r_rt)

### Bees:

#### Full (All paths)

bees_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
bees_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bees_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)
bees_fit_full_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bees_fit_full_r_rt)
pp_check(bees_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Bees - Abundance")
pp_check(bees_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Bees - Richness")
pp_check(bees_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(bees_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(bees_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(bees_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(bees_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bees_fit_full_r_rt <- add_criterion(bees_fit_full_r_rt, "loo") 

bees_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

bees_m1_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m1_r_rt <- add_criterion(bees_m1_r_rt, "loo")

loo_compare(bees_fit_full_r_rt, bees_m1_r_rt)
summary(bees_m1_r_rt)

bees_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

bees_m2_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m2_r_rt <- add_criterion(bees_m2_r_rt, "loo")

loo_compare(bees_fit_full_r_rt, bees_m1_r_rt, bees_m2_r_rt)
summary(bees_m2_r_rt)

bees_bf_r_rich_3    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

bees_m3_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m3_r_rt <- add_criterion(bees_m3_r_rt, "loo")

loo_compare(bees_fit_full_r_rt, bees_m1_r_rt, bees_m2_r_rt, bees_m3_r_rt)
summary(bees_m3_r_rt)

bees_bf_r_rich_4    <- bf(rr_rich_mn ~ 1, family = gaussian())
bees_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

bees_m4_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_r_rich_4 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bees_m4_r_rt <- add_criterion(bees_m4_r_rt, "loo")

loo_compare(bees_fit_full_r_rt, bees_m1_r_rt, bees_m2_r_rt, bees_m3_r_rt, bees_m4_r_rt)
summary(bees_m4_r_rt)

bees_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = negbinomial())

bees_m5_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_1 + bees_bf_r_rich_4 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bees_m5_r_rt <- add_criterion(bees_m5_r_rt, "loo")

loo_compare(bees_fit_full_r_rt, bees_m1_r_rt, bees_m2_r_rt, bees_m3_r_rt, bees_m4_r_rt, bees_m5_r_rt)
summary(bees_m5_r_rt)

bees_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

bees_m6_r_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_r_rich_4 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$bees, prior = bees_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bees_m6_r_rt <- add_criterion(bees_m6_r_rt, "loo")

loo_compare(bees_fit_full_r_rt, bees_m1_r_rt, bees_m2_r_rt, bees_m3_r_rt, bees_m4_r_rt, bees_m5_r_rt, bees_m6_r_rt)
summary(bees_m6_r_rt)
bayes_R2(bees_m6_r_rt)

### Dung beetles:

hist((data_all$dbtl$rr_rich_mn))

#### Full (All paths)

dbtl_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
dbtl_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

dbtl_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(2), class = sigma, resp = rrrichmn)
)
dbtl_fit_full_r_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun + dbtl_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(dbtl_fit_full_r_rt)
pp_check(dbtl_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Dung Beetles - Abundance")
pp_check(dbtl_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Dung Beetles - Richness")
pp_check(dbtl_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(dbtl_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(dbtl_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(dbtl_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(dbtl_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

# The model is systematically overestimating low-richness plots and underestimating high-richness plots
# due to the three peak structure in the distribution.

#### Model selection:
# elpd difference needs to be larger than twice its standard error

dbtl_fit_full_r_rt <- add_criterion(dbtl_fit_full_r_rt, "loo") 

dbtl_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

dbtl_m1_r_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m1_r_rt <- add_criterion(dbtl_m1_r_rt, "loo")

loo_compare(dbtl_fit_full_r_rt, dbtl_m1_r_rt)
summary(dbtl_m1_r_rt)

dbtl_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = gaussian())

dbtl_m2_r_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m2_r_rt <- add_criterion(dbtl_m2_r_rt, "loo")

loo_compare(dbtl_fit_full_r_rt, dbtl_m1_r_rt, dbtl_m2_r_rt)
summary(dbtl_m2_r_rt)

dbtl_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

dbtl_m3_r_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m3_r_rt <- add_criterion(dbtl_m3_r_rt, "loo")

loo_compare(dbtl_fit_full_r_rt, dbtl_m1_r_rt, dbtl_m2_r_rt, dbtl_m3_r_rt)
summary(dbtl_m3_r_rt)

dbtl_bf_r_rich_2    <- bf(rr_rich_mn ~ R_RegTime_s + abundance_s, family = gaussian())

dbtl_m4_r_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m4_r_rt <- add_criterion(dbtl_m4_r_rt, "loo")

loo_compare(dbtl_fit_full_r_rt, dbtl_m1_r_rt, dbtl_m2_r_rt, dbtl_m3_r_rt, dbtl_m4_r_rt)
summary(dbtl_m4_r_rt)

dbtl_bf_r_rich_3    <- bf(rr_rich_mn ~ R_RegTime_s, family = gaussian())

dbtl_m5_r_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$dbtl, prior = dbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m5_r_rt <- add_criterion(dbtl_m5_r_rt, "loo")

loo_compare(dbtl_fit_full_r_rt, dbtl_m1_r_rt, dbtl_m2_r_rt, dbtl_m3_r_rt, dbtl_m4_r_rt, dbtl_m5_r_rt)
summary(dbtl_m5_r_rt)
bayes_R2(dbtl_m5_r_rt)

### Saproxylic beetles:

#### Full (All paths)

sbtl_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
sbtl_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

sbtl_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)
sbtl_fit_full_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sbtl_fit_full_r_rt)
pp_check(sbtl_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Saprox Beetles - Abundance")
pp_check(sbtl_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Saprox Beetles - Richness")
pp_check(sbtl_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(sbtl_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(sbtl_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(sbtl_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(sbtl_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sbtl_fit_full_r_rt <- add_criterion(sbtl_fit_full_r_rt, "loo", moment_match = TRUE) 

sbtl_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

sbtl_m1_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m1_r_rt <- add_criterion(sbtl_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r_rt, sbtl_m1_r_rt)
summary(sbtl_m1_r_rt)

sbtl_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s, family = gaussian())

sbtl_m2_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m2_r_rt <- add_criterion(sbtl_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r_rt, sbtl_m1_r_rt, sbtl_m2_r_rt)
summary(sbtl_m2_r_rt)

sbtl_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

sbtl_m3_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_1 + sbtl_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m3_r_rt <- add_criterion(sbtl_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r_rt, sbtl_m1_r_rt, sbtl_m2_r_rt, sbtl_m3_r_rt)
summary(sbtl_m3_r_rt)

sbtl_bf_r_rich_3    <- bf(rr_rich_mn ~ MeanIndex1_s, family = gaussian())

sbtl_m4_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_1 + sbtl_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m4_r_rt <- add_criterion(sbtl_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r_rt, sbtl_m1_r_rt, sbtl_m2_r_rt, sbtl_m3_r_rt, sbtl_m4_r_rt)
summary(sbtl_m4_r_rt)

sbtl_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

sbtl_m5_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m5_r_rt <- add_criterion(sbtl_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r_rt, sbtl_m1_r_rt, sbtl_m2_r_rt, sbtl_m3_r_rt, sbtl_m4_r_rt, sbtl_m5_r_rt)
summary(sbtl_m5_r_rt)

sbtl_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
sbtl_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.8), class = sigma, resp = rrrichmn)
)
sbtl_m6_r_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_3 + sbtl_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sbtl, prior = sbtl_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m6_r_rt <- add_criterion(sbtl_m6_r_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_r_rt, sbtl_m1_r_rt, sbtl_m2_r_rt, sbtl_m3_r_rt, sbtl_m4_r_rt, sbtl_m5_r_rt, sbtl_m6_r_rt)
summary(sbtl_m6_r_rt)
bayes_R2(sbtl_m6_r_rt)

### Frogs:

#### Full (All paths)

frogs_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
frogs_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

frogs_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.7), class = sigma, resp = rrrichmn)
)
frogs_fit_full_r_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun + frogs_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(frogs_fit_full_r_rt)
pp_check(frogs_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Frogs - Abundance")
pp_check(frogs_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Frogs - Richness")
pp_check(frogs_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(frogs_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(frogs_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(frogs_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(frogs_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

frogs_fit_full_r_rt <- add_criterion(frogs_fit_full_r_rt, "loo") 

frogs_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

frogs_m1_r_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m1_r_rt <- add_criterion(frogs_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r_rt, frogs_m1_r_rt)
summary(frogs_m1_r_rt)

frogs_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = gaussian())

frogs_m2_r_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m2_r_rt <- add_criterion(frogs_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r_rt, frogs_m1_r_rt, frogs_m2_r_rt)
summary(frogs_m2_r_rt)

frogs_bf_r_rich_2    <- bf(rr_rich_mn ~ R_RegTime_s + abundance_s, family = gaussian())

frogs_m3_r_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m3_r_rt <- add_criterion(frogs_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r_rt, frogs_m1_r_rt, frogs_m2_r_rt, frogs_m3_r_rt)
summary(frogs_m3_r_rt)

frogs_bf_r_rich_3    <- bf(rr_rich_mn ~ R_RegTime_s, family = gaussian())

frogs_m4_r_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m4_r_rt <- add_criterion(frogs_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r_rt, frogs_m1_r_rt, frogs_m2_r_rt, frogs_m3_r_rt, frogs_m4_r_rt)
summary(frogs_m4_r_rt)

frogs_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

frogs_m5_r_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$frogs, prior = frogs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m5_r_rt <- add_criterion(frogs_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_r_rt, frogs_m1_r_rt, frogs_m2_r_rt, frogs_m3_r_rt, frogs_m4_r_rt, frogs_m5_r_rt)
summary(frogs_m5_r_rt)
bayes_R2(frogs_m5_r_rt)

### Frugivorous birds:

#### Full (All paths)

fbirds_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
fbirds_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

fbirds_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
fbirds_fit_full_r_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun + fbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(fbirds_fit_full_r_rt)
pp_check(fbirds_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Frug Birds - Abundance")
pp_check(fbirds_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Frug Birds - Richness")
pp_check(fbirds_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(fbirds_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(fbirds_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(fbirds_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(fbirds_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
# OK

#### Model selection:
# elpd difference needs to be larger than twice its standard error

fbirds_fit_full_r_rt <- add_criterion(fbirds_fit_full_r_rt, "loo", moment_match = TRUE)

fbirds_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

fbirds_m1_r_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun + fbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m1_r_rt <- add_criterion(fbirds_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r_rt, fbirds_m1_r_rt)
summary(fbirds_m1_r_rt)

fbirds_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m2_r_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_1 + fbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m2_r_rt <- add_criterion(fbirds_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r_rt, fbirds_m1_r_rt, fbirds_m2_r_rt)
summary(fbirds_m2_r_rt)

fbirds_bf_abun_2   <- bf(abundance ~ DeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m3_r_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_2 + fbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m3_r_rt <- add_criterion(fbirds_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r_rt, fbirds_m1_r_rt, fbirds_m2_r_rt, fbirds_m3_r_rt)
summary(fbirds_m3_r_rt)

fbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
fbirds_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(2, 8), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
fbirds_m4_r_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m4_r_rt <- add_criterion(fbirds_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r_rt, fbirds_m1_r_rt, fbirds_m2_r_rt, fbirds_m3_r_rt, fbirds_m4_r_rt)
summary(fbirds_m4_r_rt)

fbirds_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

fbirds_m5_r_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$f_birds, prior = fbirds_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m5_r_rt <- add_criterion(fbirds_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_r_rt, fbirds_m1_r_rt, fbirds_m2_r_rt, fbirds_m3_r_rt, fbirds_m4_r_rt, fbirds_m5_r_rt)
summary(fbirds_m5_r_rt)
bayes_R2(fbirds_m5_r_rt)

### Ground-dwelling birds:

#### Full (All paths)

gbirds_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gbirds_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

gbirds_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
gbirds_fit_full_r_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun + gbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)

summary(gbirds_fit_full_r_rt)
pp_check(gbirds_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Ground Birds - Abundance")
pp_check(gbirds_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Ground Birds - Richness")
pp_check(gbirds_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(gbirds_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(gbirds_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(gbirds_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(gbirds_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

# Model is systematically overpredicting for high-fitted-value plots 
# and underpredicting for low ones.

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gbirds_fit_full_r_rt <- add_criterion(gbirds_fit_full_r_rt, "loo", moment_match = TRUE)

gbirds_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m1_r_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m1_r_rt <- add_criterion(gbirds_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r_rt, gbirds_m1_r_rt)
summary(gbirds_m1_r_rt)

gbirds_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = gaussian())

gbirds_m2_r_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m2_r_rt <- add_criterion(gbirds_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r_rt, gbirds_m1_r_rt, gbirds_m2_r_rt)
summary(gbirds_m2_r_rt)

gbirds_bf_r_rich_2    <- bf(rr_rich_mn ~ R_RegTime_s + abundance_s, family = gaussian())

gbirds_m3_r_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m3_r_rt <- add_criterion(gbirds_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r_rt, gbirds_m1_r_rt, gbirds_m2_r_rt, gbirds_m3_r_rt)
summary(gbirds_m3_r_rt)

gbirds_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gbirds_m4_r_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_2 + gbirds_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m4_r_rt <- add_criterion(gbirds_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r_rt, gbirds_m1_r_rt, gbirds_m2_r_rt, gbirds_m3_r_rt, gbirds_m4_r_rt)
summary(gbirds_m4_r_rt)

gbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gbirds_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(beta(5, 4), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gbirds_m5_r_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_3 + gbirds_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_birds, prior = gbirds_priors_r_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m5_r_rt <- add_criterion(gbirds_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_r_rt, gbirds_m1_r_rt, gbirds_m2_r_rt, gbirds_m3_r_rt, gbirds_m4_r_rt, gbirds_m5_r_rt)
summary(gbirds_m5_r_rt)

bayes_R2(gbirds_m5_r_rt)

### Ground mammals:

#### Full (All paths)

gmmls_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
gmmls_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

gmmls_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
gmmls_fit_full_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun + gmmls_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(gmmls_fit_full_r_rt)
pp_check(gmmls_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Ground Mammals - Abundance")
pp_check(gmmls_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Ground Mammals - Richness")
pp_check(gmmls_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(gmmls_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(gmmls_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(gmmls_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(gmmls_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
# Not great, but not too bad neither

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gmmls_fit_full_r_rt <- add_criterion(gmmls_fit_full_r_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

gmmls_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = gaussian())

gmmls_m1_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun + gmmls_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m1_r_rt <- add_criterion(gmmls_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt)
summary(gmmls_m1_r_rt)

gmmls_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

gmmls_m2_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m2_r_rt <- add_criterion(gmmls_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt, gmmls_m2_r_rt)
summary(gmmls_m2_r_rt)

gmmls_bf_r_rich_2    <- bf(rr_rich_mn ~ R_RegTime_s + abundance_s, family = gaussian())

gmmls_m3_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m3_r_rt <- add_criterion(gmmls_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt, gmmls_m2_r_rt, gmmls_m3_r_rt)
summary(gmmls_m3_r_rt)

gmmls_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m4_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_2 + gmmls_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m4_r_rt <- add_criterion(gmmls_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt, gmmls_m2_r_rt, gmmls_m3_r_rt, gmmls_m4_r_rt)
summary(gmmls_m4_r_rt)

gmmls_bf_abun_3   <- bf(abundance ~ MeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m5_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_3 + gmmls_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m5_r_rt <- add_criterion(gmmls_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt, gmmls_m2_r_rt, gmmls_m3_r_rt, gmmls_m4_r_rt, gmmls_m5_r_rt)
summary(gmmls_m5_r_rt)

gmmls_bf_r_rich_3    <- bf(rr_rich_mn ~ R_RegTime_s, family = gaussian())

gmmls_m6_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_3 + gmmls_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m6_r_rt <- add_criterion(gmmls_m6_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt, gmmls_m2_r_rt, gmmls_m3_r_rt, gmmls_m4_r_rt, gmmls_m5_r_rt)
summary(gmmls_m6_r_rt)

gmmls_bf_abun_4   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gmmls_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1.5, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

gmmls_m7_r_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_4 + gmmls_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$g_mmls, prior = gmmls_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m7_r_rt <- add_criterion(gmmls_m7_r_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_r_rt, gmmls_m1_r_rt, gmmls_m2_r_rt, gmmls_m3_r_rt, gmmls_m4_r_rt, gmmls_m5_r_rt)
summary(gmmls_m7_r_rt)

bayes_R2(gmmls_m7_r_rt)

### Leaf-litter arthropods:

#### Full (All paths)
llart_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
llart_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

llart_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
llart_fit_full_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun + llart_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(llart_fit_full_r_rt)
pp_check(llart_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Arthropods - Abundance")
pp_check(llart_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Arthropods - Richness")
pp_check(llart_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(llart_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(llart_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(llart_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(llart_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

llart_fit_full_r_rt <- add_criterion(llart_fit_full_r_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

llart_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + DeltaIndex1_s + abundance_s, family = gaussian())

llart_m1_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun + llart_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m1_r_rt <- add_criterion(llart_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt)
summary(llart_m1_r_rt)

llart_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = negbinomial())

llart_m2_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_1 + llart_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m2_r_rt <- add_criterion(llart_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt, llart_m2_r_rt)
summary(llart_m2_r_rt)

llart_bf_abun_2   <- bf(abundance ~ MeanIndex1_s, family = negbinomial())

llart_m3_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m3_r_rt <- add_criterion(llart_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt, llart_m2_r_rt, llart_m3_r_rt)
summary(llart_m3_r_rt)

llart_bf_r_rich_2    <- bf(rr_rich_mn ~ DeltaIndex1_s + abundance_s, family = gaussian())

llart_m4_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m4_r_rt <- add_criterion(llart_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt, llart_m2_r_rt, llart_m3_r_rt, llart_m4_r_rt)
summary(llart_m4_r_rt)

llart_bf_r_rich_3    <- bf(rr_rich_mn ~ DeltaIndex1_s, family = gaussian())

llart_m5_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m5_r_rt <- add_criterion(llart_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt, llart_m2_r_rt, llart_m3_r_rt, llart_m4_r_rt, llart_m5_r_rt)
summary(llart_m5_r_rt)

llart_bf_r_rich_4    <- bf(rr_rich_mn ~ 1, family = gaussian())
llart_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)

llart_m6_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_r_rich_4 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
llart_m6_r_rt <- add_criterion(llart_m6_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt, llart_m2_r_rt, llart_m3_r_rt, llart_m4_r_rt, llart_m5_r_rt, llart_m6_r_rt)
summary(llart_m6_r_rt)

llart_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
llart_priors_r_rt_3 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(exponential(1), class = sigma, resp = rrrichmn)
)
llart_m7_r_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_3 + llart_bf_r_rich_4 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$ll_art, prior = llart_priors_r_rt_3,
  cores = 4, chains = 4, iter = 2000
)
llart_m7_r_rt <- add_criterion(llart_m7_r_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_r_rt, llart_m1_r_rt, llart_m2_r_rt, llart_m3_r_rt, llart_m4_r_rt, llart_m5_r_rt, llart_m6_r_rt, llart_m7_r_rt)
summary(llart_m7_r_rt)

bayes_R2(llart_m5_r)

### Moths:
hist(data_all$moths$rr_rich_mn)

#### Full (All paths)

moths_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = negbinomial())
moths_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

moths_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

moths_fit_full_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun + moths_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(moths_fit_full_r_rt)
pp_check(moths_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Moths - Abundance")
pp_check(moths_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Moths - Richness")
pp_check(moths_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(moths_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(moths_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(moths_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(moths_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

# The very heavy left tail makes the model bad because there is low variance in the data

#### Model selection:
# elpd difference needs to be larger than twice its standard error

moths_fit_full_r_rt <- add_criterion(moths_fit_full_r_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

moths_bf_r_rich_1    <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

moths_m1_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun + moths_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m1_r_rt <- add_criterion(moths_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r_rt, moths_m1_r_rt)
summary(moths_m1_r_rt)

moths_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

moths_m2_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun + moths_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m2_r_rt <- add_criterion(moths_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r_rt, moths_m1_r_rt, moths_m2_r_rt)
summary(moths_m2_r_rt)

moths_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = negbinomial())

moths_m3_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m3_r_rt <- add_criterion(moths_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r_rt, moths_m1_r_rt, moths_m2_r_rt, moths_m3_r_rt)
summary(moths_m3_r_rt)

moths_bf_r_rich_3    <- bf(rr_rich_mn ~ abundance_s, family = gaussian())

moths_m4_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m4_r_rt <- add_criterion(moths_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r_rt, moths_m1_r_rt, moths_m2_r_rt, moths_m3_r_rt, moths_m4_r_rt)
summary(moths_m4_r_rt)

moths_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

moths_m5_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m5_r_rt <- add_criterion(moths_m5_r_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r_rt, moths_m1_r_rt, moths_m2_r_rt, moths_m3_r_rt, moths_m4_r_rt, moths_m5_r_rt)
summary(moths_m5_r_rt)

moths_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
moths_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.2), class = sigma, resp = rrrichmn)
)

moths_m6_r_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_3 + moths_bf_r_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$moths, prior = moths_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
moths_m6_r_rt <- add_criterion(moths_m6_r_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_r_rt, moths_m1_r_rt, moths_m2_r_rt, moths_m3_r_rt, moths_m4_r_rt, moths_m5_r_rt, moths_m6_r_rt)
summary(moths_m6_r_rt)
bayes_R2(moths_m6_r_rt)

### Nocturnal insects:

#### Full (All paths)

nocin_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = hurdle_lognormal())
nocin_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

nocin_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)
nocin_fit_full_r_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun + nocin_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(nocin_fit_full_r_rt)
pp_check(nocin_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Noc Insects - Abundance")
pp_check(nocin_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Noc Insects - Richness")
pp_check(nocin_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(nocin_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(nocin_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(nocin_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(nocin_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

# Ok

#### Model selection:
# elpd difference needs to be larger than twice its standard error

nocin_fit_full_r_rt <- add_criterion(nocin_fit_full_r_rt, "loo", moment_match = TRUE)

nocin_bf_r_rich_1    <- bf(rr_rich_mn ~ 1, family = gaussian())
nocin_priors_r_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

nocin_m1_r_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m1_r_rt <- add_criterion(nocin_m1_r_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r_rt, nocin_m1_r_rt)
summary(nocin_m1_r_rt)

nocin_bf_abun_1   <- bf(abundance ~ MeanIndex1_s + DeltaIndex1_s, family = hurdle_lognormal())

nocin_m2_r_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m2_r_rt <- add_criterion(nocin_m2_r_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r_rt, nocin_m1_r_rt, nocin_m2_r_rt)
summary(nocin_m2_r_rt)

nocin_bf_abun_2   <- bf(abundance ~ DeltaIndex1_s, family = hurdle_lognormal())

nocin_m3_r_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_2 + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m3_r_rt <- add_criterion(nocin_m3_r_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r_rt, nocin_m1_r_rt, nocin_m2_r_rt, nocin_m3_r_rt)
summary(nocin_m3_r_rt)

nocin_bf_abun_3   <- bf(abundance ~ 1, family = hurdle_lognormal())
nocin_priors_r_rt_3 <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(exponential(0.005), class = sigma, resp = rrrichmn)
)

nocin_m4_r_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$noc_insc, prior = nocin_priors_r_rt_3,
  cores = 4, chains = 4, iter = 2000
)
nocin_m4_r_rt <- add_criterion(nocin_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_r_rt, nocin_m1_r_rt, nocin_m2_r_rt, nocin_m3_r_rt, nocin_m4_r_rt)
summary(nocin_m4_r_rt)
bayes_R2(nocin_m4_r_rt)

### Seedlings:

#### Full (All paths)

sdlngs_bf_mean <- bf(MeanIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_delta <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_abun   <- bf(abundance ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_r_rich    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

sdlngs_priors_r_rt <- c(
  prior(normal(0, 1), class = b, resp = MeanIndex1),
  prior(exponential(1), class = sigma, resp = MeanIndex1),
  prior(normal(0, 1), class = b, resp = DeltaIndex1),
  prior(exponential(1), class = sigma, resp = DeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(2, 0.5), class = shape, resp = abundance),
  prior(beta(1, 7), class = zi, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn),
  prior(exponential(0.3), class = sigma, resp = rrrichmn)
)
sdlngs_fit_full_r_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun + sdlngs_bf_r_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sdlngs_fit_full_r_rt)
pp_check(sdlngs_fit_full_r_rt, resp = "abundance", ndraws = 100) + ggtitle("Seedlings - Abundance")
pp_check(sdlngs_fit_full_r_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Seedlings - Richness")
pp_check(sdlngs_fit_full_r_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_r_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_r_rt, type = "stat", stat = "min", resp = "rrrichmn") # should not go below 0
pp_check(sdlngs_fit_full_r_rt, type = "stat", stat = "max",  resp = "rrrichmn",) # should not exceed 5
plot(residuals(sdlngs_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"], fitted(sdlngs_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])
hist(residuals(sdlngs_fit_full_r_rt, resp = "rrrichmn")[, "Estimate"])

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sdlngs_fit_full_r_rt <- add_criterion(sdlngs_fit_full_r_rt, "loo") 

sdlngs_bf_r_rich_1    <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + abundance_s, family = gaussian())

sdlngs_m1_r_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun + sdlngs_bf_r_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m1_r_rt <- add_criterion(sdlngs_m1_r_rt, "loo")

loo_compare(sdlngs_fit_full_r_rt, sdlngs_m1_r_rt)
summary(sdlngs_m1_r_rt)

sdlngs_bf_r_rich_2    <- bf(rr_rich_mn ~ MeanIndex1_s + abundance_s, family = gaussian())

sdlngs_m2_r_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun + sdlngs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m2_r_rt <- add_criterion(sdlngs_m2_r_rt, "loo")

loo_compare(sdlngs_fit_full_r_rt, sdlngs_m1_r_rt, sdlngs_m2_r_rt)
summary(sdlngs_m2_r_rt)

sdlngs_bf_abun_1   <- bf(abundance ~ R_RegTime_s + DeltaIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m3_r_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m3_r_rt <- add_criterion(sdlngs_m3_r_rt, "loo")

loo_compare(sdlngs_fit_full_r_rt, sdlngs_m1_r_rt, sdlngs_m2_r_rt, sdlngs_m3_r_rt)
summary(sdlngs_m3_r_rt)

sdlngs_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = zero_inflated_negbinomial())

sdlngs_m4_r_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_2 + sdlngs_bf_r_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_all$sdlngs, prior = sdlngs_priors_r_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m4_r_rt <- add_criterion(sdlngs_m4_r_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_r_rt, sdlngs_m1_r_rt, sdlngs_m2_r_rt, sdlngs_m3_r_rt, sdlngs_m4_r_rt)
summary(sdlngs_m4_r_rt)
bayes_R2(sdlngs_m4_r_rt)

#############################
#### Dividing per legacy ####
#############################

###########################################################################
#### SEM with the pasture data set, non-standardized data and RegTime: ####
###########################################################################

# At first I am doing things with R_Regtime (ranked), as Nico suggested.
# However, in the future, I should also try the RegTime (not ranked) + IsOldGrowth
# But given the fact that I have few OG plots, it might be simpler and more honest to just use RegTime with the 120-year assignment

## Checking brms SEM model assumptions:

### Scale predictors

data_pasture <- lapply(data_pasture, function(df) {
  df %>%
    mutate(R_RegTime_s = scale(R_RegTime)[,1],
           PMeanIndex1_s  = scale(PMeanIndex1)[,1],
           PDeltaIndex1_s = scale(PDeltaIndex1)[,1],
           abundance_s   = scale(abundance)[,1])
})

### Distributions and transformations

lapply(data_pasture, function(df) {
  par(mfrow = c(1,2))
  hist(df$PMeanIndex1_s, main = unique(df$group), xlab = "MeanIndex")
  hist(df$PDeltaIndex1_s,      main = unique(df$group), xlab = "DeltaIndex")
})

lapply(data_pasture, function(df) {
  par(mfrow = c(1,2))
  hist(df$abundance, main = unique(df$group), xlab = "abundance")
  hist(df$raw_rich,      main = unique(df$group), xlab = "richness")
}) # Ants have the same abundance and richness because abundance is actually detection

### Overdispersion?

lapply(data_pasture, function(df) {
  c(mean_abund = mean(df$abundance),
    var_abund  = var(df$abundance),
    ratio_abund = var(df$abundance) / mean(df$abundance),
    mean_rich  = mean(df$raw_rich),
    var_rich   = var(df$raw_rich),
    ratio_rich = var(df$raw_rich) / mean(df$raw_rich),
    zeros_abund = mean(df$abundance == 0),
    zeros_rich  = mean(df$raw_rich == 0))
})

#### Ants: negbinomial, negbinomial, 
#### Bats: negbinomial, poisson
#### Bacteria: negbinomial, negbinomial
#### Bees: negbinomial, negbinomial
#### Dung-beetles: negbinomial, poisson
#### Saproxylic beetles: negbinomial, negbinomial
#### Frogs: negbinomial, poisson
#### Frugivorous birds: zeroinflatednegbinomial, zeroinflatednegbinomial
#### Ground birds: zeroinflatednegbinomial, zeroinflatedpoisson
#### Ground mammals: zeroinflatednegbinomial, zeroinflatedpoisson
#### Leaf-litter arthropods: negbinomial, negbinomial
#### Moths:
#### Nocturnal insects:
#### Seedlings:

### Multicolinearity:

lapply(data_pasture, function(df) cor(df$PMeanIndex1_s, df$R_RegTime_s))
lapply(data_pasture, function(df) cor(df$PDeltaIndex1_s, df$R_RegTime_s))
lapply(data_pasture, function(df) cor(df$abundance_s, df$R_RegTime_s))

lapply(data_pasture, function(df) cor(df$PMeanIndex1_s, df$PDeltaIndex1_s))
lapply(data_pasture, function(df) cor(df$abundance_s, df$PDeltaIndex1_s))
lapply(data_pasture, function(df) cor(df$PMeanIndex1_s, df$abundance_s))

####: RegTime is highly correlated with mean and delta, which are also highly correlated amongst each other
    # This is why we added RegTime to the model. The variance in the first axes of the PCA of both mean and delta
    # are mostly owrganized according to RegTime, creating this correlation that does not exist between
    # the means and deltas of each variable. So, by including RegTime as an exogenous variable in the model,
    # we correct this and see the real relation between mean and delta on abundance and richness.
## SEMs:

### Ants:

#### Full (All paths)

# The model doesnt really work because abundance and richness are the same

ants_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
ants_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

ants_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
ants_fit_full_p_ns_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ants, prior = ants_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(ants_fit_full_p_ns_rt)
pp_check(ants_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Ants - Abundance")
pp_check(ants_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Ants - Richness")
pp_check(ants_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(ants_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

### Bats:

#### Full (All paths)

bats_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
bats_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

bats_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
bats_fit_full_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bats_fit_full_p_ns_rt)
pp_check(bats_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bats - Abundance")
pp_check(bats_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bats - Richness")
pp_check(bats_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bats_fit_full_p_ns_rt <- add_criterion(bats_fit_full_p_ns_rt, "loo", moment_match = TRUE)

bats_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + abundance_s, family = poisson())

bats_m1_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m1_p_ns_rt <- add_criterion(bats_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt)
summary(bats_m1_p_ns_rt)

bats_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

bats_m2_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_1 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m2_p_ns_rt <- add_criterion(bats_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt)
summary(bats_m2_p_ns_rt)

bats_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = negbinomial())

bats_m3_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_2 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m3_p_ns_rt <- add_criterion(bats_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt, bats_m3_p_ns_rt)
summary(bats_m3_p_ns_rt)

bats_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())

bats_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

bats_m4_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m4_p_ns_rt <- add_criterion(bats_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt, bats_m3_p_ns_rt, bats_m4_p_ns_rt)
summary(bats_m4_p_ns_rt)

bats_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = poisson())

bats_m5_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m5_p_ns_rt <- add_criterion(bats_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt, bats_m3_p_ns_rt, bats_m4_p_ns_rt, bats_m5_p_ns_rt)
summary(bats_m5_p_ns_rt)
bayes_R2(bats_m5_p_ns_rt)

### Bacteria:
# Highly overdispersed data with only n = 32.

#### Full (All paths)

bact_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = lognormal())
bact_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

bact_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)
bact_fit_full_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bact_fit_full_p_ns_rt)
pp_check(bact_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bact - Abundance")
pp_check(bact_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bact - Richness")
pp_check(bact_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bact_fit_full_p_ns_rt <- add_criterion(bact_fit_full_p_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

bact_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + abundance_s, family = negbinomial())

bact_m1_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

bact_m1_p_ns_rt <- add_criterion(bact_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt)
summary(bact_m1_p_ns_rt)

bact_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = negbinomial())

bact_m2_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m2_p_ns_rt <- add_criterion(bact_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt)
summary(bact_m2_p_ns_rt)

bact_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s, family = lognormal())

bact_m3_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m3_p_ns_rt <- add_criterion(bact_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt)
summary(bact_m3_p_ns_rt)

bact_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

bact_m4_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m4_p_ns_rt <- add_criterion(bact_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt, bact_m4_p_ns_rt)
summary(bact_m4_p_ns_rt)

bact_bf_abun_2   <- bf(abundance ~ R_RegTime_s , family = lognormal())

bact_m5_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_2 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m5_p_ns_rt <- add_criterion(bact_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt, bact_m4_p_ns_rt, bact_m5_p_ns_rt)
summary(bact_m5_p_ns_rt)

bact_bf_abun_3   <- bf(abundance ~ 1 , family = lognormal())
bact_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)

bact_m6_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_3 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m6_p_ns_rt <- add_criterion(bact_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt, bact_m4_p_ns_rt, bact_m5_p_ns_rt, bact_m6_p_ns_rt)
summary(bact_m6_p_ns_rt)
bayes_R2(bact_m6_p_ns_rt)

### Bees:

#### Full (All paths)

bees_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
bees_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

bees_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
bees_fit_full_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bees_fit_full_p_ns_rt)
pp_check(bees_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bees - Abundance")
pp_check(bees_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bees - Richness")
pp_check(bees_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bees_fit_full_p_ns_rt <- add_criterion(bees_fit_full_p_ns_rt, "loo", moment_match = TRUE)

bees_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

bees_m1_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_1 + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m1_p_ns_rt <- add_criterion(bees_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt)
summary(bees_m1_p_ns_rt)

bees_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

bees_m2_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m2_p_ns_rt <- add_criterion(bees_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt)
summary(bees_m2_p_ns_rt)

bees_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

bees_m3_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m3_p_ns_rt <- add_criterion(bees_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt, bees_m3_p_ns_rt)
summary(bees_m3_p_ns_rt)

bees_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = negbinomial())

bees_m4_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m4_p_ns_rt <- add_criterion(bees_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt, bees_m3_p_ns_rt, bees_m4_p_ns_rt)
summary(bees_m4_p_ns_rt)

bees_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

bees_m5_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m5_p_ns_rt <- add_criterion(bees_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt, bees_m3_p_ns_rt, bees_m4_p_ns_rt, bees_m5_p_ns_rt)
summary(bees_m5_p_ns_rt)
bayes_R2(bees_m5_p_ns_rt)

### Dung beetles:

#### Full (All paths)

dbtl_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
dbtl_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

dbtl_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
dbtl_fit_full_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun + dbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(dbtl_fit_full_p_ns_rt)
pp_check(dbtl_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Dung Beetles - Abundance")
pp_check(dbtl_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Dung Beetles - Richness")
pp_check(dbtl_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

dbtl_fit_full_p_ns_rt <- add_criterion(dbtl_fit_full_p_ns_rt, "loo")

dbtl_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

dbtl_m1_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m1_p_ns_rt <- add_criterion(dbtl_m1_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt)
summary(dbtl_m1_p_ns_rt)

dbtl_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

dbtl_m2_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m2_p_ns_rt <- add_criterion(dbtl_m2_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt, dbtl_m2_p_ns_rt)
summary(dbtl_m2_p_ns_rt)

dbtl_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = poisson())

dbtl_m3_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m3_p_ns_rt <- add_criterion(dbtl_m3_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt, dbtl_m2_p_ns_rt, dbtl_m3_p_ns_rt)
summary(dbtl_m3_p_ns_rt)

dbtl_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = negbinomial())

dbtl_m4_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m4_p_ns_rt <- add_criterion(dbtl_m4_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt, dbtl_m2_p_ns_rt, dbtl_m3_p_ns_rt, dbtl_m4_p_ns_rt)
summary(dbtl_m4_p_ns_rt)
bayes_R2(dbtl_m4_p_ns_rt)

### Saproxylic beetles:

#### Full (All paths)

sbtl_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
sbtl_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

sbtl_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
  )

sbtl_fit_full_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sbtl_fit_full_p_ns_rt)
pp_check(sbtl_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Saprox Beetles - Abundance")
pp_check(sbtl_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Saprox Beetles - Richness")
pp_check(sbtl_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sbtl_fit_full_p_ns_rt <- add_criterion(sbtl_fit_full_p_ns_rt, "loo", moment_match = TRUE)

sbtl_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

sbtl_m1_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m1_p_ns_rt <- add_criterion(sbtl_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt)
summary(sbtl_m1_p_ns_rt)

sbtl_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s, family = negbinomial())

sbtl_m2_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_1 + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m2_p_ns_rt <- add_criterion(sbtl_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt)
summary(sbtl_m2_p_ns_rt)

sbtl_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

sbtl_m3_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m3_p_ns_rt <- add_criterion(sbtl_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt, sbtl_m3_p_ns_rt)
summary(sbtl_m3_p_ns_rt)

sbtl_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = negbinomial())

sbtl_m4_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m4_p_ns_rt <- add_criterion(sbtl_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt, sbtl_m3_p_ns_rt, sbtl_m4_p_ns_rt)
summary(sbtl_m4_p_ns_rt)

sbtl_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = negbinomial())

sbtl_m5_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m5_p_ns_rt <- add_criterion(sbtl_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt, sbtl_m3_p_ns_rt, sbtl_m4_p_ns_rt, sbtl_m5_p_ns_rt)
summary(sbtl_m5_p_ns_rt)
bayes_R2(sbtl_m5_p_ns_rt)

### Frogs:

#### Full (All paths)

frogs_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
frogs_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

frogs_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
frogs_fit_full_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun + frogs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(frogs_fit_full_p_ns_rt)
pp_check(frogs_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Frogs - Abundance")
pp_check(frogs_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Frogs - Richness")
pp_check(frogs_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

frogs_fit_full_p_ns_rt <- add_criterion(frogs_fit_full_p_ns_rt, "loo", moment_match = TRUE)

frogs_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = poisson())

frogs_m1_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m1_p_ns_rt <- add_criterion(frogs_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt)
summary(frogs_m1_p_ns_rt)

frogs_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

frogs_m2_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m2_p_ns_rt <- add_criterion(frogs_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt)
summary(frogs_m2_p_ns_rt)

frogs_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = poisson())

frogs_m3_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m3_p_ns_rt <- add_criterion(frogs_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt, frogs_m3_p_ns_rt)
summary(frogs_m3_p_ns_rt)

frogs_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = negbinomial())

frogs_m4_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m4_p_ns_rt <- add_criterion(frogs_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt, frogs_m3_p_ns_rt, frogs_m4_p_ns_rt)
summary(frogs_m4_p_ns_rt)

frogs_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = poisson())

frogs_m5_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m5_p_ns_rt <- add_criterion(frogs_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt, frogs_m3_p_ns_rt, frogs_m4_p_ns_rt, frogs_m5_p_ns_rt)
summary(frogs_m4_p_ns_rt) # Difference between 4 and 5 is not above the threshold,
bayes_R2(frogs_m4_p_ns_rt) # but 4 still ranks higher

### Frugivorous birds:

#### Full (All paths)

fbirds_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
fbirds_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
fbirds_fit_full_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(fbirds_fit_full_p_ns_rt)
pp_check(fbirds_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("FBirds - Abundance")
pp_check(fbirds_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("FBirds - Richness")
pp_check(fbirds_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

fbirds_fit_full_p_ns_rt <- add_criterion(fbirds_fit_full_p_ns_rt, "loo", moment_match = TRUE)

fbirds_bf_abun_1   <- bf(abundance ~ PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m1_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_1 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m1_p_ns_rt <- add_criterion(fbirds_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt)
summary(fbirds_m1_p_ns_rt)

fbirds_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m2_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_2 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m2_p_ns_rt <- add_criterion(fbirds_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt)
summary(fbirds_m2_p_ns_rt)

fbirds_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_m3_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_2 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m3_p_ns_rt <- add_criterion(fbirds_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt)
summary(fbirds_m3_p_ns_rt)

fbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
fbirds_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)

fbirds_m4_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m4_p_ns_rt <- add_criterion(fbirds_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt, fbirds_m4_p_ns_rt)
summary(fbirds_m4_p_ns_rt)

fbirds_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_m5_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m5_p_ns_rt <- add_criterion(fbirds_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt, fbirds_m4_p_ns_rt, fbirds_m5_p_ns_rt)
summary(fbirds_m5_p_ns_rt)

fbirds_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = zero_inflated_negbinomial())

fbirds_m6_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m6_p_ns_rt <- add_criterion(fbirds_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt, fbirds_m4_p_ns_rt, fbirds_m5_p_ns_rt, fbirds_m6_p_ns_rt)
summary(fbirds_m6_p_ns_rt)
bayes_R2(fbirds_m6_p_ns_rt)

### Ground-dwelling birds:

#### Full (All paths)

gbirds_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
gbirds_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
gbirds_fit_full_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)

summary(gbirds_fit_full_p_ns_rt)
pp_check(gbirds_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("GBirds - Abundance")
pp_check(gbirds_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("GBirds - Richness")
pp_check(gbirds_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gbirds_fit_full_p_ns_rt <- add_criterion(gbirds_fit_full_p_ns_rt, "loo", moment_match = TRUE)

gbirds_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m1_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m1_p_ns_rt <- add_criterion(gbirds_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt)
summary(gbirds_m1_p_ns_rt)

gbirds_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m2_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_2 + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m2_p_ns_rt <- add_criterion(gbirds_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt)
summary(gbirds_m2_p_ns_rt)

gbirds_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_m3_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_2 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m3_p_ns_rt <- add_criterion(gbirds_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt, gbirds_m3_p_ns_rt)
summary(gbirds_m3_p_ns_rt)

gbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gbirds_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

gbirds_m4_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_3 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m4_p_ns_rt <- add_criterion(gbirds_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt, gbirds_m3_p_ns_rt, gbirds_m4_p_ns_rt)
summary(gbirds_m4_p_ns_rt)

gbirds_bf_rich_2    <- bf(raw_rich ~ PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_m5_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_3 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m5_p_ns_rt <- add_criterion(gbirds_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt, gbirds_m3_p_ns_rt, gbirds_m4_p_ns_rt, gbirds_m5_p_ns_rt)
summary(gbirds_m5_p_ns_rt)
bayes_R2(gbirds_m5_p_ns_rt)

### Ground mammals:

#### Full (All paths)

gmmls_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
gmmls_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
gmmls_fit_full_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun + gmmls_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(gmmls_fit_full_p_ns_rt)
pp_check(gmmls_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("GMammals - Abundance")
pp_check(gmmls_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("GMammals - Richness")
pp_check(gmmls_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gmmls_fit_full_p_ns_rt <- add_criterion(gmmls_fit_full_p_ns_rt, "loo", moment_match = TRUE)

gmmls_bf_abun_1   <- bf(abundance ~ PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

gmmls_m1_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m1_p_ns_rt <- add_criterion(gmmls_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt)
summary(gmmls_m1_p_ns_rt)

gmmls_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_m2_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m2_p_ns_rt <- add_criterion(gmmls_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt)
summary(gmmls_m2_p_ns_rt)

gmmls_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = zero_inflated_poisson())

gmmls_m3_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m3_p_ns_rt <- add_criterion(gmmls_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt, gmmls_m3_p_ns_rt)
summary(gmmls_m3_p_ns_rt)

gmmls_bf_abun_2   <- bf(abundance ~ PMeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m4_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_2 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m4_p_ns_rt <- add_criterion(gmmls_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt, gmmls_m3_p_ns_rt, gmmls_m4_p_ns_rt)
summary(gmmls_m4_p_ns_rt)

gmmls_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = zero_inflated_poisson())

gmmls_m5_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_2 + gmmls_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m5_p_ns_rt <- add_criterion(gmmls_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt, gmmls_m3_p_ns_rt, gmmls_m4_p_ns_rt, gmmls_m5_p_ns_rt)
summary(gmmls_m5_p_ns_rt)
bayes_R2(gmmls_m5_p_ns_rt)

### Leaf-litter arthropods:

#### Full (All paths)

llart_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
llart_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

llart_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(8, 1), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(3, 0.5), class = shape, resp = rawrich)
)
llart_fit_full_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(llart_fit_full_p_ns_rt)
pp_check(llart_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Arthropods - Abundance")
pp_check(llart_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Arthropods - Richness")
pp_check(llart_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

llart_fit_full_p_ns_rt <- add_criterion(llart_fit_full_p_ns_rt, "loo", moment_match = TRUE)

llart_bf_abun_1   <- bf(abundance ~ PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())

llart_m1_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_1 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m1_p_ns_rt <- add_criterion(llart_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt)
summary(llart_m1_p_ns_rt)

llart_bf_abun_2   <- bf(abundance ~ PMeanIndex1_s, family = negbinomial())

llart_m2_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m2_p_ns_rt <- add_criterion(llart_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt)
summary(llart_m2_p_ns_rt)

llart_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

llart_m3_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m3_p_ns_rt <- add_criterion(llart_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt, llart_m3_p_ns_rt)
summary(llart_m3_p_ns_rt)

llart_bf_rich_2    <- bf(raw_rich ~ PDeltaIndex1_s + abundance_s, family = negbinomial())

llart_m4_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m4_p_ns_rt <- add_criterion(llart_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt, llart_m3_p_ns_rt, llart_m4_p_ns_rt)
summary(llart_m4_p_ns_rt)

llart_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

llart_m5_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m5_p_ns_rt <- add_criterion(llart_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt, llart_m3_p_ns_rt, llart_m4_p_ns_rt, llart_m5_p_ns_rt)
summary(llart_m5_p_ns_rt)
bayes_R2(llart_m5_p_ns_rt)

### Moths:

#### Full (All paths)

moths_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
moths_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

moths_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(8, 1), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(4, 0.5), class = shape, resp = rawrich)
)
moths_fit_full_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(moths_fit_full_p_ns_rt)
pp_check(moths_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Moths - Abundance")
pp_check(moths_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Moths - Richness")
pp_check(moths_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

moths_fit_full_p_ns_rt <- add_criterion(moths_fit_full_p_ns_rt, "loo", moment_match = TRUE)

moths_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

moths_m1_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m1_p_ns_rt <- add_criterion(moths_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt)
summary(moths_m1_p_ns_rt)

moths_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + abundance_s, family = negbinomial())

moths_m2_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m2_p_ns_rt <- add_criterion(moths_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt)
summary(moths_m2_p_ns_rt)

moths_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = negbinomial())

moths_m3_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m3_p_ns_rt <- add_criterion(moths_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt)
summary(moths_m3_p_ns_rt)

moths_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

moths_m4_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m4_p_ns_rt <- add_criterion(moths_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt, moths_m4_p_ns_rt)
summary(moths_m4_p_ns_rt)

moths_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

moths_m5_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m5_p_ns_rt <- add_criterion(moths_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt, moths_m4_p_ns_rt, moths_m5_p_ns_rt)
summary(moths_m5_p_ns_rt)

moths_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
moths_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(8, 1), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(4, 0.5), class = shape, resp = rawrich)
)

moths_m6_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_3 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
moths_m6_p_ns_rt <- add_criterion(moths_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt, moths_m4_p_ns_rt, moths_m5_p_ns_rt, moths_m6_p_ns_rt)
summary(moths_m6_p_ns_rt)
bayes_R2(moths_m6_p_ns_rt)

### Nocturnal insects:

#### Full (All paths)

nocin_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = hurdle_lognormal())
nocin_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

nocin_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich)
)
nocin_fit_full_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(nocin_fit_full_p_ns_rt)
pp_check(nocin_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Noc Insects - Abundance")
pp_check(nocin_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Noc Insects - Richness")
pp_check(nocin_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

nocin_fit_full_p_ns_rt <- add_criterion(nocin_fit_full_p_ns_rt, "loo", moment_match = TRUE)

nocin_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s, family = hurdle_lognormal())

nocin_m1_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m1_p_ns_rt <- add_criterion(nocin_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt)
summary(nocin_m1_p_ns_rt)

nocin_bf_abun_2   <- bf(abundance ~ PMeanIndex1_s, family = hurdle_lognormal())

nocin_m2_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_2 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m2_p_ns_rt <- add_criterion(nocin_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt)
summary(nocin_m2_p_ns_rt)

nocin_bf_abun_3   <- bf(abundance ~ 1, family = hurdle_lognormal())
nocin_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich)
)

nocin_m3_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m3_p_ns_rt <- add_criterion(nocin_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt)
summary(nocin_m3_p_ns_rt)

nocin_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

nocin_m4_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m4_p_ns_rt <- add_criterion(nocin_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt, nocin_m4_p_ns_rt)
summary(nocin_m4_p_ns_rt)

nocin_bf_rich_2    <- bf(raw_rich ~ PDeltaIndex1_s + abundance_s, family = negbinomial())

nocin_m5_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m5_p_ns_rt <- add_criterion(nocin_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt, nocin_m4_p_ns_rt, nocin_m5_p_ns_rt)
summary(nocin_m5_p_ns_rt)

nocin_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

nocin_m6_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m6_p_ns_rt <- add_criterion(nocin_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt, nocin_m4_p_ns_rt, nocin_m5_p_ns_rt, nocin_m6_p_ns_rt)
summary(nocin_m6_p_ns_rt)
bayes_R2(nocin_m6_p_ns_rt)

### Seedlings:

#### Full (All paths)

sdlngs_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich)
)
sdlngs_fit_full_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sdlngs_fit_full_p_ns_rt)
pp_check(sdlngs_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Seedlings - Abundance")
pp_check(sdlngs_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Seedlings - Richness")
pp_check(sdlngs_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sdlngs_fit_full_p_ns_rt <- add_criterion(sdlngs_fit_full_p_ns_rt, "loo", moment_match = TRUE)

sdlngs_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m1_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m1_p_ns_rt <- add_criterion(sdlngs_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_p_ns_rt, sdlngs_m1_p_ns_rt)
summary(sdlngs_m1_p_ns_rt)

sdlngs_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m2_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m2_p_ns_rt <- add_criterion(sdlngs_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_p_ns_rt, sdlngs_m1_p_ns_rt, sdlngs_m2_p_ns_rt)
summary(sdlngs_m2_p_ns_rt)

sdlngs_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m4_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_2 + sdlngs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m4_p_ns_rt <- add_criterion(sdlngs_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_p_ns_rt, sdlngs_m1_p_ns_rt, sdlngs_m2_p_ns_rt, sdlngs_m4_p_ns_rt)
summary(sdlngs_m4_p_ns_rt)
bayes_R2(sdlngs_m4_p_ns_rt)

#######################################################################
#### SEM with the pasture data set, standardized data and RegTime: ####
#######################################################################

# At first I am doing things with R_Regtime (ranked), as Nico suggested.
# However, in the future, I should also try the RegTime (not ranked) + IsOldGrowth
# But given the fact that I have few OG plots, it might be simpler and more honest to just use RegTime with the 120-year assignment

## Checking brms SEM model assumptions:

### Distributions and transformations

lapply(data_pasture, function(df) {
  par(mfrow = c(1,1))
  hist(df$rr_rich_mn,      main = unique(df$group), xlab = "richness")
})
hist((data_pasture$ants$rr_rich_mn)) # all transformations are bad. very high spike to the right
hist(exp(data_pasture$dbtl$rr_rich_mn))
hist((data_pasture$g_birds$rr_rich_mn)) # all transformations are bad. very high spike to the left
hist(exp(data_pasture$g_mmls$rr_rich_mn))
hist((data_pasture$ll_art$rr_rich_mn)^3)
hist((data_pasture$sdlngs$rr_rich_mn)) # all transformations are bad. bimodal distribution

## SEMs:

### Ants:

#### Full (All paths)

# The model doesnt really work because abundance and richness are the same

ants_bf_mean <- bf(CMeanIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_delta <- bf(CDeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_abun   <- bf(abundance ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s, family = negbinomial())
ants_bf_rich    <- bf(rr_rich_mn ~ R_RegTime_s + CMeanIndex1_s + CDeltaIndex1_s + abundance_s, family = gaussian())

ants_priors_p_s_rt <- c(
  prior(normal(0, 1), class = b, resp = CMeanIndex1),
  prior(normal(0, 1), class = b, resp = CDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rrrichmn)
)
ants_fit_full_p_s_rt <- brm(
  ants_bf_mean + ants_bf_delta + ants_bf_abun + ants_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ants, prior = ants_priors_p_s_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(ants_fit_full_p_s_rt)
pp_check(ants_fit_full_p_s_rt, resp = "abundance", ndraws = 100) + ggtitle("Ants - Abundance")
pp_check(ants_fit_full_p_s_rt, resp = "rrrichmn", ndraws = 100) + ggtitle("Ants - Richness")
pp_check(ants_fit_full_p_s_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(ants_fit_full_p_s_rt, resp = "rrrichmn", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

ants_fit_full_p_s_rt <- add_criterion(ants_fit_full_p_s_rt, "loo")

### Bats:

#### Full (All paths)

bats_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bats_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
bats_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

bats_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
bats_fit_full_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun + bats_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bats_fit_full_p_ns_rt)
pp_check(bats_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bats - Abundance")
pp_check(bats_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bats - Richness")
pp_check(bats_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bats_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bats_fit_full_p_ns_rt <- add_criterion(bats_fit_full_p_ns_rt, "loo", moment_match = TRUE)

bats_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + abundance_s, family = poisson())

bats_m1_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m1_p_ns_rt <- add_criterion(bats_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt)
summary(bats_m1_p_ns_rt)

bats_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

bats_m2_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_1 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m2_p_ns_rt <- add_criterion(bats_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt)
summary(bats_m2_p_ns_rt)

bats_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = negbinomial())

bats_m3_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_2 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bats_m3_p_ns_rt <- add_criterion(bats_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt, bats_m3_p_ns_rt)
summary(bats_m3_p_ns_rt)

bats_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())

bats_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

bats_m4_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m4_p_ns_rt <- add_criterion(bats_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt, bats_m3_p_ns_rt, bats_m4_p_ns_rt)
summary(bats_m4_p_ns_rt)

bats_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = poisson())

bats_m5_p_ns_rt <- brm(
  bats_bf_mean + bats_bf_delta + bats_bf_abun_3 + bats_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bats, prior = bats_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bats_m5_p_ns_rt <- add_criterion(bats_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bats_fit_full_p_ns_rt, bats_m1_p_ns_rt, bats_m2_p_ns_rt, bats_m3_p_ns_rt, bats_m4_p_ns_rt, bats_m5_p_ns_rt)
summary(bats_m5_p_ns_rt)
bayes_R2(bats_m5_p_ns_rt)

### Bacteria:
# Highly overdispersed data with only n = 32.

#### Full (All paths)

bact_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bact_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = lognormal())
bact_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

bact_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)
bact_fit_full_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bact_fit_full_p_ns_rt)
pp_check(bact_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bact - Abundance")
pp_check(bact_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bact - Richness")
pp_check(bact_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bact_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bact_fit_full_p_ns_rt <- add_criterion(bact_fit_full_p_ns_rt, "loo", moment_match = TRUE) # improved modelling for highly influential observation

bact_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + abundance_s, family = negbinomial())

bact_m1_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

bact_m1_p_ns_rt <- add_criterion(bact_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt)
summary(bact_m1_p_ns_rt)

bact_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = negbinomial())

bact_m2_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun + bact_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m2_p_ns_rt <- add_criterion(bact_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt)
summary(bact_m2_p_ns_rt)

bact_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s, family = lognormal())

bact_m3_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m3_p_ns_rt <- add_criterion(bact_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt)
summary(bact_m3_p_ns_rt)

bact_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

bact_m4_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_1 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m4_p_ns_rt <- add_criterion(bact_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt, bact_m4_p_ns_rt)
summary(bact_m4_p_ns_rt)

bact_bf_abun_2   <- bf(abundance ~ R_RegTime_s , family = lognormal())

bact_m5_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_2 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bact_m5_p_ns_rt <- add_criterion(bact_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt, bact_m4_p_ns_rt, bact_m5_p_ns_rt)
summary(bact_m5_p_ns_rt)

bact_bf_abun_3   <- bf(abundance ~ 1 , family = lognormal())
bact_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 0.5), class = sigma, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(0.5, 0.5), class = shape, resp = rawrich)
)

bact_m6_p_ns_rt <- brm(
  bact_bf_mean + bact_bf_delta + bact_bf_abun_3 + bact_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bact, prior = bact_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
bact_m6_p_ns_rt <- add_criterion(bact_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bact_fit_full_p_ns_rt, bact_m1_p_ns_rt, bact_m2_p_ns_rt, bact_m3_p_ns_rt, bact_m4_p_ns_rt, bact_m5_p_ns_rt, bact_m6_p_ns_rt)
summary(bact_m6_p_ns_rt)
bayes_R2(bact_m6_p_ns_rt)

### Bees:

#### Full (All paths)

bees_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
bees_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
bees_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

bees_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
bees_fit_full_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(bees_fit_full_p_ns_rt)
pp_check(bees_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Bees - Abundance")
pp_check(bees_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Bees - Richness")
pp_check(bees_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(bees_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

bees_fit_full_p_ns_rt <- add_criterion(bees_fit_full_p_ns_rt, "loo", moment_match = TRUE)

bees_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

bees_m1_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_1 + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m1_p_ns_rt <- add_criterion(bees_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt)
summary(bees_m1_p_ns_rt)

bees_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

bees_m2_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m2_p_ns_rt <- add_criterion(bees_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt)
summary(bees_m2_p_ns_rt)

bees_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

bees_m3_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m3_p_ns_rt <- add_criterion(bees_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt, bees_m3_p_ns_rt)
summary(bees_m3_p_ns_rt)

bees_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = negbinomial())

bees_m4_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m4_p_ns_rt <- add_criterion(bees_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt, bees_m3_p_ns_rt, bees_m4_p_ns_rt)
summary(bees_m4_p_ns_rt)

bees_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

bees_m5_p_ns_rt <- brm(
  bees_bf_mean + bees_bf_delta + bees_bf_abun_2 + bees_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$bees, prior = bees_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
bees_m5_p_ns_rt <- add_criterion(bees_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(bees_fit_full_p_ns_rt, bees_m1_p_ns_rt, bees_m2_p_ns_rt, bees_m3_p_ns_rt, bees_m4_p_ns_rt, bees_m5_p_ns_rt)
summary(bees_m5_p_ns_rt)
bayes_R2(bees_m5_p_ns_rt)

### Dung beetles:

#### Full (All paths)

dbtl_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
dbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
dbtl_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

dbtl_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
dbtl_fit_full_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun + dbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(dbtl_fit_full_p_ns_rt)
pp_check(dbtl_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Dung Beetles - Abundance")
pp_check(dbtl_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Dung Beetles - Richness")
pp_check(dbtl_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(dbtl_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

dbtl_fit_full_p_ns_rt <- add_criterion(dbtl_fit_full_p_ns_rt, "loo")

dbtl_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

dbtl_m1_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m1_p_ns_rt <- add_criterion(dbtl_m1_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt)
summary(dbtl_m1_p_ns_rt)

dbtl_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

dbtl_m2_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m2_p_ns_rt <- add_criterion(dbtl_m2_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt, dbtl_m2_p_ns_rt)
summary(dbtl_m2_p_ns_rt)

dbtl_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = poisson())

dbtl_m3_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_1 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m3_p_ns_rt <- add_criterion(dbtl_m3_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt, dbtl_m2_p_ns_rt, dbtl_m3_p_ns_rt)
summary(dbtl_m3_p_ns_rt)

dbtl_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = negbinomial())

dbtl_m4_p_ns_rt <- brm(
  dbtl_bf_mean + dbtl_bf_delta + dbtl_bf_abun_2 + dbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$dbtl, prior = dbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
dbtl_m4_p_ns_rt <- add_criterion(dbtl_m4_p_ns_rt, "loo")

loo_compare(dbtl_fit_full_p_ns_rt, dbtl_m1_p_ns_rt, dbtl_m2_p_ns_rt, dbtl_m3_p_ns_rt, dbtl_m4_p_ns_rt)
summary(dbtl_m4_p_ns_rt)
bayes_R2(dbtl_m4_p_ns_rt)

### Saproxylic beetles:

#### Full (All paths)

sbtl_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
sbtl_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
sbtl_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

sbtl_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)

sbtl_fit_full_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sbtl_fit_full_p_ns_rt)
pp_check(sbtl_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Saprox Beetles - Abundance")
pp_check(sbtl_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Saprox Beetles - Richness")
pp_check(sbtl_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sbtl_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sbtl_fit_full_p_ns_rt <- add_criterion(sbtl_fit_full_p_ns_rt, "loo", moment_match = TRUE)

sbtl_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

sbtl_m1_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m1_p_ns_rt <- add_criterion(sbtl_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt)
summary(sbtl_m1_p_ns_rt)

sbtl_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s, family = negbinomial())

sbtl_m2_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_1 + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m2_p_ns_rt <- add_criterion(sbtl_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt)
summary(sbtl_m2_p_ns_rt)

sbtl_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

sbtl_m3_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m3_p_ns_rt <- add_criterion(sbtl_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt, sbtl_m3_p_ns_rt)
summary(sbtl_m3_p_ns_rt)

sbtl_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = negbinomial())

sbtl_m4_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m4_p_ns_rt <- add_criterion(sbtl_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt, sbtl_m3_p_ns_rt, sbtl_m4_p_ns_rt)
summary(sbtl_m4_p_ns_rt)

sbtl_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = negbinomial())

sbtl_m5_p_ns_rt <- brm(
  sbtl_bf_mean + sbtl_bf_delta + sbtl_bf_abun_2 + sbtl_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sbtl, prior = sbtl_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sbtl_m5_p_ns_rt <- add_criterion(sbtl_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sbtl_fit_full_p_ns_rt, sbtl_m1_p_ns_rt, sbtl_m2_p_ns_rt, sbtl_m3_p_ns_rt, sbtl_m4_p_ns_rt, sbtl_m5_p_ns_rt)
summary(sbtl_m5_p_ns_rt)
bayes_R2(sbtl_m5_p_ns_rt)

### Frogs:

#### Full (All paths)

frogs_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
frogs_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
frogs_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = poisson())

frogs_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
frogs_fit_full_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun + frogs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(frogs_fit_full_p_ns_rt)
pp_check(frogs_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Frogs - Abundance")
pp_check(frogs_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Frogs - Richness")
pp_check(frogs_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(frogs_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

frogs_fit_full_p_ns_rt <- add_criterion(frogs_fit_full_p_ns_rt, "loo", moment_match = TRUE)

frogs_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = poisson())

frogs_m1_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m1_p_ns_rt <- add_criterion(frogs_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt)
summary(frogs_m1_p_ns_rt)

frogs_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

frogs_m2_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m2_p_ns_rt <- add_criterion(frogs_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt)
summary(frogs_m2_p_ns_rt)

frogs_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = poisson())

frogs_m3_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_1 + frogs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m3_p_ns_rt <- add_criterion(frogs_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt, frogs_m3_p_ns_rt)
summary(frogs_m3_p_ns_rt)

frogs_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = negbinomial())

frogs_m4_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m4_p_ns_rt <- add_criterion(frogs_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt, frogs_m3_p_ns_rt, frogs_m4_p_ns_rt)
summary(frogs_m4_p_ns_rt)

frogs_bf_rich_3    <- bf(raw_rich ~ R_RegTime_s, family = poisson())

frogs_m5_p_ns_rt <- brm(
  frogs_bf_mean + frogs_bf_delta + frogs_bf_abun_2 + frogs_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$frogs, prior = frogs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
frogs_m5_p_ns_rt <- add_criterion(frogs_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(frogs_fit_full_p_ns_rt, frogs_m1_p_ns_rt, frogs_m2_p_ns_rt, frogs_m3_p_ns_rt, frogs_m4_p_ns_rt, frogs_m5_p_ns_rt)
summary(frogs_m4_p_ns_rt) # Difference between 4 and 5 is not above the threshold,
bayes_R2(frogs_m4_p_ns_rt) # but 4 still ranks higher

### Frugivorous birds:

#### Full (All paths)

fbirds_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
fbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
fbirds_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)
fbirds_fit_full_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(fbirds_fit_full_p_ns_rt)
pp_check(fbirds_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("FBirds - Abundance")
pp_check(fbirds_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("FBirds - Richness")
pp_check(fbirds_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(fbirds_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

fbirds_fit_full_p_ns_rt <- add_criterion(fbirds_fit_full_p_ns_rt, "loo", moment_match = TRUE)

fbirds_bf_abun_1   <- bf(abundance ~ PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m1_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_1 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m1_p_ns_rt <- add_criterion(fbirds_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt)
summary(fbirds_m1_p_ns_rt)

fbirds_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = zero_inflated_negbinomial())

fbirds_m2_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_2 + fbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m2_p_ns_rt <- add_criterion(fbirds_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt)
summary(fbirds_m2_p_ns_rt)

fbirds_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_m3_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_2 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m3_p_ns_rt <- add_criterion(fbirds_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt)
summary(fbirds_m3_p_ns_rt)

fbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
fbirds_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(1, 0.5), class = shape, resp = rawrich)
)

fbirds_m4_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m4_p_ns_rt <- add_criterion(fbirds_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt, fbirds_m4_p_ns_rt)
summary(fbirds_m4_p_ns_rt)

fbirds_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = zero_inflated_negbinomial())

fbirds_m5_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m5_p_ns_rt <- add_criterion(fbirds_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt, fbirds_m4_p_ns_rt, fbirds_m5_p_ns_rt)
summary(fbirds_m5_p_ns_rt)

fbirds_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = zero_inflated_negbinomial())

fbirds_m6_p_ns_rt <- brm(
  fbirds_bf_mean + fbirds_bf_delta + fbirds_bf_abun_3 + fbirds_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$f_birds, prior = fbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
fbirds_m6_p_ns_rt <- add_criterion(fbirds_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(fbirds_fit_full_p_ns_rt, fbirds_m1_p_ns_rt, fbirds_m2_p_ns_rt, fbirds_m3_p_ns_rt, fbirds_m4_p_ns_rt, fbirds_m5_p_ns_rt, fbirds_m6_p_ns_rt)
summary(fbirds_m6_p_ns_rt)
bayes_R2(fbirds_m6_p_ns_rt)

### Ground-dwelling birds:

#### Full (All paths)

gbirds_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
gbirds_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
gbirds_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
gbirds_fit_full_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)

summary(gbirds_fit_full_p_ns_rt)
pp_check(gbirds_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("GBirds - Abundance")
pp_check(gbirds_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("GBirds - Richness")
pp_check(gbirds_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gbirds_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gbirds_fit_full_p_ns_rt <- add_criterion(gbirds_fit_full_p_ns_rt, "loo", moment_match = TRUE)

gbirds_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m1_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_1 + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m1_p_ns_rt <- add_criterion(gbirds_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt)
summary(gbirds_m1_p_ns_rt)

gbirds_bf_abun_2   <- bf(abundance ~ PDeltaIndex1_s, family = zero_inflated_negbinomial())

gbirds_m2_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_2 + gbirds_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m2_p_ns_rt <- add_criterion(gbirds_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt)
summary(gbirds_m2_p_ns_rt)

gbirds_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_m3_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_2 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m3_p_ns_rt <- add_criterion(gbirds_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt, gbirds_m3_p_ns_rt)
summary(gbirds_m3_p_ns_rt)

gbirds_bf_abun_3   <- bf(abundance ~ 1, family = zero_inflated_negbinomial())
gbirds_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(1, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)

gbirds_m4_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_3 + gbirds_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m4_p_ns_rt <- add_criterion(gbirds_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt, gbirds_m3_p_ns_rt, gbirds_m4_p_ns_rt)
summary(gbirds_m4_p_ns_rt)

gbirds_bf_rich_2    <- bf(raw_rich ~ PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gbirds_m5_p_ns_rt <- brm(
  gbirds_bf_mean + gbirds_bf_delta + gbirds_bf_abun_3 + gbirds_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_birds, prior = gbirds_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000, control = list(adapt_delta = 0.9)
)
gbirds_m5_p_ns_rt <- add_criterion(gbirds_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gbirds_fit_full_p_ns_rt, gbirds_m1_p_ns_rt, gbirds_m2_p_ns_rt, gbirds_m3_p_ns_rt, gbirds_m4_p_ns_rt, gbirds_m5_p_ns_rt)
summary(gbirds_m5_p_ns_rt)
bayes_R2(gbirds_m5_p_ns_rt)

### Ground mammals:

#### Full (All paths)

gmmls_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
gmmls_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
gmmls_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(3, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich)
)
gmmls_fit_full_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun + gmmls_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(gmmls_fit_full_p_ns_rt)
pp_check(gmmls_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("GMammals - Abundance")
pp_check(gmmls_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("GMammals - Richness")
pp_check(gmmls_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(gmmls_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

gmmls_fit_full_p_ns_rt <- add_criterion(gmmls_fit_full_p_ns_rt, "loo", moment_match = TRUE)

gmmls_bf_abun_1   <- bf(abundance ~ PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

gmmls_m1_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m1_p_ns_rt <- add_criterion(gmmls_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt)
summary(gmmls_m1_p_ns_rt)

gmmls_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_poisson())

gmmls_m2_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m2_p_ns_rt <- add_criterion(gmmls_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt)
summary(gmmls_m2_p_ns_rt)

gmmls_bf_rich_2    <- bf(raw_rich ~ R_RegTime_s + abundance_s, family = zero_inflated_poisson())

gmmls_m3_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_1 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m3_p_ns_rt <- add_criterion(gmmls_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt, gmmls_m3_p_ns_rt)
summary(gmmls_m3_p_ns_rt)

gmmls_bf_abun_2   <- bf(abundance ~ PMeanIndex1_s, family = zero_inflated_negbinomial())

gmmls_m4_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_2 + gmmls_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m4_p_ns_rt <- add_criterion(gmmls_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt, gmmls_m3_p_ns_rt, gmmls_m4_p_ns_rt)
summary(gmmls_m4_p_ns_rt)

gmmls_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = zero_inflated_poisson())

gmmls_m5_p_ns_rt <- brm(
  gmmls_bf_mean + gmmls_bf_delta + gmmls_bf_abun_2 + gmmls_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$g_mmls, prior = gmmls_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
gmmls_m5_p_ns_rt <- add_criterion(gmmls_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(gmmls_fit_full_p_ns_rt, gmmls_m1_p_ns_rt, gmmls_m2_p_ns_rt, gmmls_m3_p_ns_rt, gmmls_m4_p_ns_rt, gmmls_m5_p_ns_rt)
summary(gmmls_m5_p_ns_rt)
bayes_R2(gmmls_m5_p_ns_rt)

### Leaf-litter arthropods:

#### Full (All paths)

llart_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
llart_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
llart_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

llart_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(8, 1), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(3, 0.5), class = shape, resp = rawrich)
)
llart_fit_full_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(llart_fit_full_p_ns_rt)
pp_check(llart_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Arthropods - Abundance")
pp_check(llart_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Arthropods - Richness")
pp_check(llart_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(llart_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

llart_fit_full_p_ns_rt <- add_criterion(llart_fit_full_p_ns_rt, "loo", moment_match = TRUE)

llart_bf_abun_1   <- bf(abundance ~ PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())

llart_m1_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_1 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m1_p_ns_rt <- add_criterion(llart_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt)
summary(llart_m1_p_ns_rt)

llart_bf_abun_2   <- bf(abundance ~ PMeanIndex1_s, family = negbinomial())

llart_m2_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m2_p_ns_rt <- add_criterion(llart_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt)
summary(llart_m2_p_ns_rt)

llart_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

llart_m3_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m3_p_ns_rt <- add_criterion(llart_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt, llart_m3_p_ns_rt)
summary(llart_m3_p_ns_rt)

llart_bf_rich_2    <- bf(raw_rich ~ PDeltaIndex1_s + abundance_s, family = negbinomial())

llart_m4_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m4_p_ns_rt <- add_criterion(llart_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt, llart_m3_p_ns_rt, llart_m4_p_ns_rt)
summary(llart_m4_p_ns_rt)

llart_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

llart_m5_p_ns_rt <- brm(
  llart_bf_mean + llart_bf_delta + llart_bf_abun_2 + llart_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$ll_art, prior = llart_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
llart_m5_p_ns_rt <- add_criterion(llart_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(llart_fit_full_p_ns_rt, llart_m1_p_ns_rt, llart_m2_p_ns_rt, llart_m3_p_ns_rt, llart_m4_p_ns_rt, llart_m5_p_ns_rt)
summary(llart_m5_p_ns_rt)
bayes_R2(llart_m5_p_ns_rt)

### Moths:

#### Full (All paths)

moths_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
moths_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = negbinomial())
moths_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

moths_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(8, 1), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(4, 0.5), class = shape, resp = rawrich)
)
moths_fit_full_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(moths_fit_full_p_ns_rt)
pp_check(moths_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Moths - Abundance")
pp_check(moths_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Moths - Richness")
pp_check(moths_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(moths_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

moths_fit_full_p_ns_rt <- add_criterion(moths_fit_full_p_ns_rt, "loo", moment_match = TRUE)

moths_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = negbinomial())

moths_m1_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m1_p_ns_rt <- add_criterion(moths_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt)
summary(moths_m1_p_ns_rt)

moths_bf_rich_1    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + abundance_s, family = negbinomial())

moths_m2_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m2_p_ns_rt <- add_criterion(moths_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt)
summary(moths_m2_p_ns_rt)

moths_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = negbinomial())

moths_m3_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m3_p_ns_rt <- add_criterion(moths_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt)
summary(moths_m3_p_ns_rt)

moths_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

moths_m4_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_1 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m4_p_ns_rt <- add_criterion(moths_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt, moths_m4_p_ns_rt)
summary(moths_m4_p_ns_rt)

moths_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = negbinomial())

moths_m5_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_2 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
moths_m5_p_ns_rt <- add_criterion(moths_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt, moths_m4_p_ns_rt, moths_m5_p_ns_rt)
summary(moths_m5_p_ns_rt)

moths_bf_abun_3   <- bf(abundance ~ 1, family = negbinomial())
moths_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(gamma(8, 1), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(4, 0.5), class = shape, resp = rawrich)
)

moths_m6_p_ns_rt <- brm(
  moths_bf_mean + moths_bf_delta + moths_bf_abun_3 + moths_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$moths, prior = moths_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
moths_m6_p_ns_rt <- add_criterion(moths_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(moths_fit_full_p_ns_rt, moths_m1_p_ns_rt, moths_m2_p_ns_rt, moths_m3_p_ns_rt, moths_m4_p_ns_rt, moths_m5_p_ns_rt, moths_m6_p_ns_rt)
summary(moths_m6_p_ns_rt)
bayes_R2(moths_m6_p_ns_rt)

### Nocturnal insects:

#### Full (All paths)

nocin_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
nocin_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = hurdle_lognormal())
nocin_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

nocin_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich)
)
nocin_fit_full_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(nocin_fit_full_p_ns_rt)
pp_check(nocin_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Noc Insects - Abundance")
pp_check(nocin_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Noc Insects - Richness")
pp_check(nocin_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(nocin_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

nocin_fit_full_p_ns_rt <- add_criterion(nocin_fit_full_p_ns_rt, "loo", moment_match = TRUE)

nocin_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s, family = hurdle_lognormal())

nocin_m1_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_1 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m1_p_ns_rt <- add_criterion(nocin_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt)
summary(nocin_m1_p_ns_rt)

nocin_bf_abun_2   <- bf(abundance ~ PMeanIndex1_s, family = hurdle_lognormal())

nocin_m2_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_2 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
nocin_m2_p_ns_rt <- add_criterion(nocin_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt)
summary(nocin_m2_p_ns_rt)

nocin_bf_abun_3   <- bf(abundance ~ 1, family = hurdle_lognormal())
nocin_priors_p_ns_rt_2 <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich)
)

nocin_m3_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m3_p_ns_rt <- add_criterion(nocin_m3_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt)
summary(nocin_m3_p_ns_rt)

nocin_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = negbinomial())

nocin_m4_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m4_p_ns_rt <- add_criterion(nocin_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt, nocin_m4_p_ns_rt)
summary(nocin_m4_p_ns_rt)

nocin_bf_rich_2    <- bf(raw_rich ~ PDeltaIndex1_s + abundance_s, family = negbinomial())

nocin_m5_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m5_p_ns_rt <- add_criterion(nocin_m5_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt, nocin_m4_p_ns_rt, nocin_m5_p_ns_rt)
summary(nocin_m5_p_ns_rt)

nocin_bf_rich_3    <- bf(raw_rich ~ abundance_s, family = negbinomial())

nocin_m6_p_ns_rt <- brm(
  nocin_bf_mean + nocin_bf_delta + nocin_bf_abun_3 + nocin_bf_rich_3 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$noc_insc, prior = nocin_priors_p_ns_rt_2,
  cores = 4, chains = 4, iter = 2000
)
nocin_m6_p_ns_rt <- add_criterion(nocin_m6_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(nocin_fit_full_p_ns_rt, nocin_m1_p_ns_rt, nocin_m2_p_ns_rt, nocin_m3_p_ns_rt, nocin_m4_p_ns_rt, nocin_m5_p_ns_rt, nocin_m6_p_ns_rt)
summary(nocin_m6_p_ns_rt)
bayes_R2(nocin_m6_p_ns_rt)

### Seedlings:

#### Full (All paths)

sdlngs_bf_mean <- bf(PMeanIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_delta <- bf(PDeltaIndex1 ~ R_RegTime_s, family = gaussian())
sdlngs_bf_abun   <- bf(abundance ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich    <- bf(raw_rich ~ R_RegTime_s + PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_priors_p_ns_rt <- c(
  prior(normal(0, 1), class = b, resp = PMeanIndex1),
  prior(normal(0, 1), class = b, resp = PDeltaIndex1),
  prior(normal(0, 1), class = b, resp = abundance),
  prior(gamma(4, 0.5), class = shape, resp = abundance),
  prior(normal(0, 1), class = b, resp = rawrich),
  prior(gamma(8, 1), class = shape, resp = rawrich)
)
sdlngs_fit_full_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)

summary(sdlngs_fit_full_p_ns_rt)
pp_check(sdlngs_fit_full_p_ns_rt, resp = "abundance", ndraws = 100) + ggtitle("Seedlings - Abundance")
pp_check(sdlngs_fit_full_p_ns_rt, resp = "rawrich", ndraws = 100) + ggtitle("Seedlings - Richness")
pp_check(sdlngs_fit_full_p_ns_rt, resp = "abundance", type = "stat_2d", 
         stat = c("mean", "sd"))
pp_check(sdlngs_fit_full_p_ns_rt, resp = "rawrich", type = "stat_2d", 
         stat = c("mean", "sd"))

#### Model selection:
# elpd difference needs to be larger than twice its standard error

sdlngs_fit_full_p_ns_rt <- add_criterion(sdlngs_fit_full_p_ns_rt, "loo", moment_match = TRUE)

sdlngs_bf_abun_1   <- bf(abundance ~ R_RegTime_s + PDeltaIndex1_s, family = zero_inflated_negbinomial())

sdlngs_m1_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m1_p_ns_rt <- add_criterion(sdlngs_m1_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_p_ns_rt, sdlngs_m1_p_ns_rt)
summary(sdlngs_m1_p_ns_rt)

sdlngs_bf_rich_1    <- bf(raw_rich ~ PMeanIndex1_s + PDeltaIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m2_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_1 + sdlngs_bf_rich_1 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m2_p_ns_rt <- add_criterion(sdlngs_m2_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_p_ns_rt, sdlngs_m1_p_ns_rt, sdlngs_m2_p_ns_rt)
summary(sdlngs_m2_p_ns_rt)

sdlngs_bf_abun_2   <- bf(abundance ~ R_RegTime_s, family = zero_inflated_negbinomial())
sdlngs_bf_rich_2    <- bf(raw_rich ~ PMeanIndex1_s + abundance_s, family = zero_inflated_negbinomial())

sdlngs_m4_p_ns_rt <- brm(
  sdlngs_bf_mean + sdlngs_bf_delta + sdlngs_bf_abun_2 + sdlngs_bf_rich_2 + set_rescor(FALSE), # covariance between abundance and richness already accounted for in the model
  data = data_pasture$sdlngs, prior = sdlngs_priors_p_ns_rt,
  cores = 4, chains = 4, iter = 2000
)
sdlngs_m4_p_ns_rt <- add_criterion(sdlngs_m4_p_ns_rt, "loo", moment_match = TRUE)

loo_compare(sdlngs_fit_full_p_ns_rt, sdlngs_m1_p_ns_rt, sdlngs_m2_p_ns_rt, sdlngs_m4_p_ns_rt)
summary(sdlngs_m4_p_ns_rt)
bayes_R2(sdlngs_m4_p_ns_rt)