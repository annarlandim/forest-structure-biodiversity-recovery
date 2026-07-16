##################################
## Checking variables relations ##
##################################

resp_data <- readRDS("Data/Processed/resp_data.RDS")
str(resp_data)
exp_data <- read.csv("Data/Processed/pca_indexes.csv")
str(exp_data)

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))
range(global_rank$R_RegTime_global)
global_rank %>% filter(RegTime == 120) %>% distinct(R_RegTime_global)

data_all <-Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, 
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global), 
              by = "Plot_ID")
}, resp_data, names(resp_data))

str(data_all)

data_all_long <- bind_rows(data_all) %>% 
  mutate(log_abund = log1p(abundance))%>% 
  mutate(log_rich = log1p(raw_rich))

str(data_all_long)
data_all_long %>% 
  distinct(RegTime, R_RegTime) %>% 
  arrange(RegTime) %>%
  count(RegTime) %>%
  filter(n > 1)  
exp_data %>% 
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  count(RegTime) %>%
  arrange(RegTime)

# checking the families

data_all_long %>%
  group_by(group) %>%
  summarise(
    mean_abund = mean(abundance),
    var_abund  = var(abundance),
    var_mean_ratio_ab = var_abund / mean_abund   
  ) %>%
  arrange(desc(var_mean_ratio_ab))
data_all_long %>%
  group_by(group) %>%
  summarise(
    mean_rich = mean(raw_rich),
    var_rich  = var(raw_rich),
    var_mean_ratio_rich = var_rich / mean_rich   
  ) %>%
  arrange(desc(var_mean_ratio_rich))

### Certain:
#### Abundance:
      # Poisson:
      # Negbinomial: noc_insc, ll_art, sbtl, moths, bees, sdlngs, f_birds
#### Richness:
      # Poisson:
      # Negbinomial: noc_insc, moths, ll_art, 

taxa_abund_check <- c("frogs", "g_birds", "ants")
taxa_abund_check <- c("bats", "dbtl", "g_mmls")


taxa_rich_check  <- c("sdlngs", "f_birds", "bees", "sbtl", "ants", 
                      "g_mmls", "frogs", "dbtl", "g_birds", "bats")

check_family <- function(taxon_name, response_var, predictors_formula) {
  
  taxon_data <- data_all[[taxon_name]]
  
  form_pois <- bf(as.formula(paste(response_var, "~", predictors_formula)), 
                  family = poisson())
  form_nb   <- bf(as.formula(paste(response_var, "~", predictors_formula)), 
                  family = negbinomial())
  
  fit_pois <- brm(form_pois, data = taxon_data, cores = 4 
                  # refresh = 0, silent = 2
                  )
  fit_nb   <- brm(form_nb,   data = taxon_data, cores = 4 
                  # refresh = 0, silent = 2
                  )
  
  fit_pois <- add_criterion(fit_pois, "loo")
  fit_nb   <- add_criterion(fit_nb,   "loo")
  
  comp <- loo_compare(fit_pois, fit_nb)
  
  # loo_compare ordena pelo melhor primeiro -- precisamos saber qual linha é qual
  best_model  <- rownames(comp)[1]
  elpd_diff   <- comp[2, "elpd_diff"]
  se_diff     <- comp[2, "se_diff"]
  
  tibble(
    taxon        = taxon_name,
    response     = response_var,
    best_model   = if_else(grepl("fit_nb", best_model), "negbinomial", "poisson"),
    elpd_diff    = elpd_diff,
    se_diff      = se_diff,
    ratio        = abs(elpd_diff) / se_diff,
    decisive     = abs(elpd_diff) > 2 * se_diff,
    fit_pois     = list(fit_pois),
    fit_nb       = list(fit_nb)
  )
}


abund_predictors <- "scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1)"

abund_results <- map_dfr(
  taxa_abund_check, 
  ~ check_family(.x, "abundance", abund_predictors)
)

abund_results %>% select(taxon, response, best_model, elpd_diff, se_diff, ratio, decisive)
ants_row <- abund_results %>% filter(taxon == "ants")

fit_pois_ants <- ants_row$fit_pois[[1]]
fit_nb_ants   <- ants_row$fit_nb[[1]]

summary(fit_nb_ants)
loo(fit_nb_ants)
pp_check(fit_nb_ants, type = "stat", stat = "var")
pp_check(fit_pois_ants, type = "stat", stat = "var")

# Poisson: ants
# Negbinomial: noc_insc, ll_art, sbtl, moths, bees, sdlngs, f_birds, frogs, g_birds, bats, dbtl, g_mmls

rich_predictors <- "scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) + scale(abundance)"

rich_results <- map_dfr(
  taxa_rich_check, 
  ~ check_family(.x, "raw_rich", rich_predictors)
)

rich_results %>% select(taxon, response, best_model, elpd_diff, se_diff, ratio, decisive)

convergence_check <- rich_results %>%
  mutate(
    rhat_max_pois  = map_dbl(fit_pois, ~ max(rhat(.x), na.rm = TRUE)),
    rhat_max_nb    = map_dbl(fit_nb,   ~ max(rhat(.x), na.rm = TRUE))
  ) %>%
  select(taxon, rhat_max_pois, rhat_max_nb)

convergence_check %>% arrange(desc(rhat_max_nb))

# Poisson: ants, bees, f_birds, dbtl, g_birds, bats, frogs, g_mmls, sbtl, sdlngs
# Negbinomial: noc_insc, moths, ll_art, 

## Checking predictors transformations:

plot_relationship <- function(data, response, predictor) {
  ggplot(data, aes(x = .data[[predictor]], y = .data[[response]])) +
    geom_point(alpha = 0.5, size = 1) +
    geom_smooth(method = "loess", se = TRUE, span = 1.2, linewidth = 0.6) +
    facet_wrap(~ group, scales = "free") +
    labs(title = paste(response, "~", predictor)) +
    theme_classic(base_size = 9)
}

test_transformation <- function(taxon_name, response_var, explanatory_var, 
                                transform_type = c("quadratic", "log"),
                                base_predictors, family_choice,
                                adapt_delta_val = NULL) {
  
  transform_type <- match.arg(transform_type)
  taxon_data <- data_all[[taxon_name]]
  
  # --- base model: linear --------------------------
  form_linear <- as.formula(
    paste(response_var, "~", paste(base_predictors, collapse = " + "))
  )
  
  # --- alternative model -----
  if (transform_type == "quadratic") {
    extra_term <- paste0("I(", explanatory_var, "^2)")
    predictors_alt <- c(base_predictors, extra_term)
    
  } else if (transform_type == "log") {
    # cuidado: log só é válido para variáveis não-negativas (ex.: RegTime).
    # Não use para MeanIndex1/DeltaIndex1 (scores de PCA, podem ser negativos).
    if (any(taxon_data[[explanatory_var]] < 0, na.rm = TRUE)) {
      stop(explanatory_var, " tem valores negativos — log não é válido aqui.")
    }
    log_var_name <- paste0("log_", explanatory_var)
    taxon_data[[log_var_name]] <- log(taxon_data[[explanatory_var]] + 1)
    predictors_alt <- setdiff(base_predictors, explanatory_var)
    predictors_alt <- c(predictors_alt, log_var_name)
  }
  
  form_alt <- as.formula(
    paste(response_var, "~", paste(predictors_alt, collapse = " + "))
  )
  
  control_args <- if (!is.null(adapt_delta_val)) {
    list(adapt_delta = adapt_delta_val)
  } else {
    NULL
  }
  
  fit_linear <- brm(bf(form_linear, family = family_choice),
                    data = taxon_data, cores = 4, 
                    control = control_args)
  fit_alt    <- brm(bf(form_alt, family = family_choice),
                    data = taxon_data, cores = 4, 
                    control = control_args)
  
  fit_linear <- add_criterion(fit_linear, "loo")
  fit_alt    <- add_criterion(fit_alt,    "loo")
  
  comp <- loo_compare(fit_linear, fit_alt)
  
  tibble(
    taxon        = taxon_name,
    response     = response_var,
    explanatory  = explanatory_var,
    transform    = transform_type,
    best         = if_else(grepl("fit_alt", rownames(comp)[1]), transform_type, "linear"),
    elpd_diff    = comp[2, "elpd_diff"],
    se_diff      = comp[2, "se_diff"],
    ratio        = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
    fit_linear   = list(fit_linear),
    fit_alt      = list(fit_alt)
  )
}

plot_relationship(data_all_long, "log_abund", "R_RegTime")
## Raw: ants, dbtl, sbtl, sdlngs, bees, frogs, bats, g_birds, g_mmls, ll_art, noc_insc, moths
## Quadratic (adding I(R_RegTime^2)): f_birds 
f_birds_data <- data_all$f_birds

fit_linear <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + DeltaIndex1, family = negbinomial()),
                  data = f_birds_data, cores = 4)

fit_quad   <- brm(bf(abundance ~ R_RegTime + I(R_RegTime^2) + MeanIndex1 + DeltaIndex1, 
                     family = negbinomial()),
                  data = f_birds_data, cores = 4)

fit_linear <- add_criterion(fit_linear, "loo")
fit_quad   <- add_criterion(fit_quad, "loo")
loo_compare(fit_linear, fit_quad)

moths_data <- data_all$moths

fit_linear <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + DeltaIndex1, family = negbinomial()),
                  data = moths_data, cores = 4)

fit_quad   <- brm(bf(abundance ~ R_RegTime + I(R_RegTime^2) + MeanIndex1 + DeltaIndex1, 
                     family = negbinomial()),
                  data = moths_data, cores = 4)

fit_linear <- add_criterion(fit_linear, "loo",  moment_match = TRUE)
fit_quad   <- add_criterion(fit_quad, "loo")
loo_compare(fit_linear, fit_quad)

log_regtime_abund_candidates <- tribble(
  ~taxon,   ~family,
  "ants",   poisson(),
  "dbtl",   negbinomial(),
  "sbtl",   negbinomial(),
  "sdlngs", negbinomial()
)

log_regtime_abund_results <- pmap_dfr(log_regtime_abund_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "abundance",
    explanatory_var  = "R_RegTime",
    transform_type   = "log",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1"),
    family_choice    = family,
    adapt_delta_val  = 0.95
  )
})
log_regtime_abund_results

plot_relationship(data_all_long, "log_abund", "MeanIndex1")
## Raw: all

dbtl_data <- data_all$dbtl

fit_linear <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + DeltaIndex1, family = negbinomial()),
                  data = dbtl_data, cores = 4)

fit_quad   <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + I(MeanIndex1^2) + DeltaIndex1, 
                     family = negbinomial()),
                  data = dbtl_data, cores = 4)
fit_linear <- add_criterion(fit_linear, "loo",  moment_match = TRUE)
fit_quad   <- add_criterion(fit_quad, "loo",  moment_match = TRUE)
loo_compare(fit_linear, fit_quad) # no diff, staying with linear

fbirds_data <- data_all$f_birds

fit_linear <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + DeltaIndex1, family = negbinomial()),
                  data = fbirds_data, cores = 4)

fit_quad   <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + I(MeanIndex1^2) + DeltaIndex1, 
                     family = negbinomial()),
                  data = fbirds_data, cores = 4)
fit_linear <- add_criterion(fit_linear, "loo",  moment_match = TRUE)
fit_quad   <- add_criterion(fit_quad, "loo",  moment_match = TRUE)
loo_compare(fit_linear, fit_quad) # no diff, staying with linear

sdlngs_data <- data_all$sdlngs

fit_linear <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + DeltaIndex1, family = negbinomial()),
                  data = sdlngs_data, cores = 4)

fit_quad   <- brm(bf(abundance ~ R_RegTime + MeanIndex1 + I(MeanIndex1^2) + DeltaIndex1, 
                     family = negbinomial()),
                  data = sdlngs_data, cores = 4)
fit_linear <- add_criterion(fit_linear, "loo",  moment_match = TRUE)
fit_quad   <- add_criterion(fit_quad, "loo",  moment_match = TRUE)
loo_compare(fit_linear, fit_quad) # no diff, staying with linear

plot_relationship(data_all_long, "log_abund", "DeltaIndex1")
## Raw: all
## 
quad_candidates <- tribble(
  ~taxon,   ~family,
  "ants",   poisson(),
  "dbtl",   negbinomial(),
  "frogs",  negbinomial(),
  "g_mmls", negbinomial(),
  "sbtl",   negbinomial()
)

delta_quad_results <- pmap_dfr(quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "abundance",
    explanatory_var  = "DeltaIndex1",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1"),
    family_choice    = family
  )
})
delta_quad_results

plot_relationship(data_all_long, "log_rich",  "R_RegTime")
# Raw: all

log_candidates_rich <- c("ants", "dbtl", "g_mmls", "sbtl", "sdlngs")

log_test_results <- map_dfr(log_candidates_rich, function(tx) {
  test_transformation(
    taxon_name       = tx,
    response_var     = "raw_rich",
    explanatory_var  = "R_RegTime",
    transform_type   = "log",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = poisson()
  )
})

regtime_rich_quad_candidates <- tribble(
  ~taxon,     ~family,
  "bees",     negbinomial(),
  "f_birds",  poisson(),
  "moths",    negbinomial()
)

regtime_rich_quad_results <- pmap_dfr(regtime_rich_quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "raw_rich",
    explanatory_var  = "R_RegTime",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = family
  )
})
regtime_rich_quad_results

fit_bees_quad    <- brm(bf(raw_rich ~ R_RegTime + I(R_RegTime^2) + MeanIndex1 + DeltaIndex1 + scale(abundance), 
                           family = negbinomial()),
                        data = data_all$bees, cores = 4)
rhat(fit_bees_quad) %>% max(na.rm = TRUE)
fit_moths_quad    <- brm(bf(raw_rich ~ R_RegTime + I(R_RegTime^2) + MeanIndex1 + DeltaIndex1 + scale(abundance), 
                           family = negbinomial()),
                        data = data_all$moths, cores = 4)
rhat(fit_moths_quad) %>% max(na.rm = TRUE)
fit_fbirds_quad    <- brm(bf(raw_rich ~ R_RegTime + I(R_RegTime^2) + MeanIndex1 + DeltaIndex1 + scale(abundance), 
                           family = negbinomial()),
                        data = data_all$f_birds, cores = 4)
rhat(fit_fbirds_quad) %>% max(na.rm = TRUE)


plot_relationship(data_all_long, "log_rich",  "MeanIndex1")
## Raw: all - fbirds
## Quadratic: f_birds (but maybe also try one with raw)
mean_rich_quad_candidates <- tribble(
  ~taxon,    ~family,
  "dbtl",    poisson(),
  "sbtl",    poisson(),
  "sdlngs",  poisson(),
  "bees",    poisson(),
  "moths",   negbinomial()
)

mean_rich_quad_results <- pmap_dfr(mean_rich_quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "raw_rich",
    explanatory_var  = "MeanIndex1",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = family
  )
})
mean_rich_quad_results

# f_birds: testing the three models 
fbirds_data <- data_all$f_birds

fit_linear_fb <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + scale(abundance), 
                        family = poisson()),
                     data = fbirds_data, cores = 4)

fit_quad_regtime_fb <- brm(bf(raw_rich ~ R_RegTime + I(R_RegTime^2) + MeanIndex1 + DeltaIndex1 + scale(abundance), 
                              family = poisson()),
                           data = fbirds_data, cores = 4)

fit_quad_mean_fb <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + I(MeanIndex1^2) + DeltaIndex1 + scale(abundance), 
                           family = poisson()),
                        data = fbirds_data, cores = 4)

fit_linear_fb       <- add_criterion(fit_linear_fb, "loo")
fit_quad_regtime_fb <- add_criterion(fit_quad_regtime_fb, "loo")
fit_quad_mean_fb    <- add_criterion(fit_quad_mean_fb, "loo")

loo_compare(fit_linear_fb, fit_quad_regtime_fb, fit_quad_mean_fb)

plot_relationship(data_all_long, "log_rich",  "DeltaIndex1")
## Raw: all
delta_rich_quad_candidates <- tribble(
  ~taxon,   ~family,
  "ants",   poisson(),
  "dbtl",   poisson(),
  "f_birds", poisson(),
  "frogs",  poisson(),
  "g_mmls", poisson()
)

delta_rich_quad_results <- pmap_dfr(delta_rich_quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "raw_rich",
    explanatory_var  = "DeltaIndex1",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = family
  )
})
delta_rich_quad_results

plot_relationship(data_all_long, "log_rich",  "abundance")
## Raw: bees and frogs
## Log: all - bees and frogs

log_abund_rich_candidates <- tribble(
  ~taxon,     ~family,
  "ants",     poisson(),
  "bats",     negbinomial(),
  "bees",     negbinomial(),
  "dbtl",     poisson(),
  "f_birds",  poisson(),
  "frogs",    poisson(),
  "g_birds",  poisson(),
  "g_mmls",   poisson(),
  "ll_art",   negbinomial(),
  "moths",    negbinomial(),
  "noc_insc", negbinomial(),
  "sbtl",     poisson(),
  "sdlngs",   poisson()
)

log_abund_rich_results <- pmap_dfr(log_abund_rich_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "raw_rich",
    explanatory_var  = "abundance",
    transform_type   = "log",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = family
  )
})
log_abund_rich_results

moths_row <- log_abund_rich_results %>% filter(taxon == "moths")
fit_linear_moths <- moths_row$fit_linear[[1]]
fit_alt_moths    <- moths_row$fit_alt[[1]]  # supondo que a coluna exista, senão pegue de fit_log

rhat(fit_linear_moths) %>% max(na.rm = TRUE)
rhat(fit_alt_moths) %>% max(na.rm = TRUE)

fit_log_moths_retry <- brm(
  bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + log(abundance + 1), 
     family = negbinomial()),
  data = data_all$moths, 
  cores = 4, 
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)

rhat(fit_log_moths_retry) %>% max(na.rm = TRUE)

fit_log_moths_retry <- add_criterion(fit_log_moths_retry, "loo")
fit_linear_moths     <- add_criterion(fit_linear_moths, "loo")  # já tínhamos esse convergido

loo_compare(fit_linear_moths, fit_log_moths_retry)

### For the pooled model: ###

data_pooled <- data_all_long %>%
  mutate(
    RegTime_s     = as.numeric(scale(R_RegTime)),
    MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(DeltaIndex1)),
    log_abund_s   = as.numeric(scale(log(abundance + 1)))
  )

# Try 1: random slopes 
fit_pooled_rich_explore <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s | group),
     family = negbinomial()),
  data = data_pooled,
  cores = 4, chains = 4, iter = 1000, warmup = 500,  # exploratory, few iterations
  control = list(adapt_delta = 0.9)
)

rhat(fit_pooled_rich_explore) %>% max(na.rm = TRUE)

fit_pooled_rich_full <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s | group),
     family = negbinomial()),
  data = data_pooled,
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)

rhat(fit_pooled_rich_full) %>% max(na.rm = TRUE)

# finding divergences:

np <- nuts_params(fit_pooled_rich_full)
sum(np$Value[np$Parameter == "divergent__"])  
summary(fit_pooled_rich_full)$random$group

# --- 3. Goodness-of-fit -------------------------------------------------
pp_check(fit_pooled_rich_full, type = "stat", stat = "var")
pp_check(fit_pooled_rich_full, type = "stat", stat = "mean")

# --- 4. LOO ---------------------------------------------------------
fit_pooled_rich_full <- add_criterion(fit_pooled_rich_full, "loo")
loo(fit_pooled_rich_full)

# --- 5. Checagem por grupo -----------------------------------------
pp_check(fit_pooled_rich_full, type = "stat_grouped", group = "group", stat = "mean")

## Abundance: 

prior_shape <- prior(gamma(2, 0.1), class = "shape")
fit_pooled_abund_explore <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s | group),
     family = negbinomial()),
  data = data_pooled,
  prior = prior_shape,
  cores = 4, chains = 4, iter = 1000, warmup = 500,
  control = list(adapt_delta = 0.9)
)

rhat(fit_pooled_abund_explore) %>% max(na.rm = TRUE)

fit_pooled_abund_full <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s | group),
     family = negbinomial()),
  data = data_pooled,
  prior = prior_shape,
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)

rhat(fit_pooled_abund_full) %>% max(na.rm = TRUE)

# --- Componentes de variância e correlações -----------------------------
summary(fit_pooled_abund_full)$random$group

# --- Divergências ---------------------------------------------------
np <- nuts_params(fit_pooled_abund_full)
sum(np$Value[np$Parameter == "divergent__"])

# --- Goodness-of-fit agregado ----------------------------------------
pp_check(fit_pooled_abund_full, type = "stat", stat = "var")
pp_check(fit_pooled_abund_full, type = "stat", stat = "mean")

# --- Goodness-of-fit por grupo — a checagem mais importante aqui,     
#     dado o risco do shape único mencionado acima                     
pp_check(fit_pooled_abund_full, type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_pooled_abund_full, type = "stat_grouped", group = "group", stat = "var")

# --- LOO --------------------------------------------------------------
fit_pooled_abund_full <- add_criterion(fit_pooled_abund_full, "loo")
loo(fit_pooled_abund_full)

## Trying varying the variance prior per group
get_prior(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s | group),
     shape ~ (1 | group)),
  family = negbinomial(),
  data = data_pooled
)
fit_pooled_abund_shapevar <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s | group),
     shape ~ (1 | group)),
  family = negbinomial(),
  data = data_pooled,
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)

rhat(fit_pooled_abund_shapevar) %>% max(na.rm = TRUE)

# --- Componentes de variância e correlações -----------------------------
summary(fit_pooled_abund_shapevar)$random$group

# --- Divergências ---------------------------------------------------
np <- nuts_params(fit_pooled_abund_shapevar)
sum(np$Value[np$Parameter == "divergent__"])

# --- Goodness-of-fit agregado ----------------------------------------
pp_check(fit_pooled_abund_shapevar, type = "stat", stat = "var")
pp_check(fit_pooled_abund_shapevar, type = "stat", stat = "mean")

# --- Goodness-of-fit por grupo — a checagem mais importante aqui,     
#     dado o risco do shape único mencionado acima                     
pp_check(fit_pooled_abund_shapevar, type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_pooled_abund_shapevar, type = "stat_grouped", group = "group", stat = "var")

# --- LOO --------------------------------------------------------------
fit_pooled_abund_shapevar <- add_criterion(fit_pooled_abund_shapevar, "loo")
loo(fit_pooled_abund_shapevar)

loo_compare(fit_pooled_abund_full, fit_pooled_abund_shapevar)
loo_result <- loo(fit_pooled_abund_shapevar)
pareto_k <- loo_result$diagnostics$pareto_k
problematic_idx <- which(pareto_k > 0.7)

data_pooled[problematic_idx, c("Plot_ID", "group", "abundance")]
