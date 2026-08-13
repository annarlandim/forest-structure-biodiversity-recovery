##################################
## Checking variables relations ##
##################################

resp_data <- readRDS("Data/Processed/resp_data.RDS")
str(resp_data)
exp_data <- read.csv("Data/Processed/pca_indexes.csv")
str(exp_data)

pca_ind_rec <- read.csv("Data/Processed/pca_indexes_rec.csv")

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))
range(global_rank$R_RegTime_global)
global_rank %>% filter(RegTime == 120) %>% distinct(R_RegTime_global)

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(pca_ind_rec %>% select(-R_RegTime), by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime,
           MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
              by = "Plot_ID") %>%
    filter(!is.na(MeanIndex1))
}, resp_data, names(resp_data))
str(data_rec)

data_rec_long <- bind_rows(data_rec) %>% 
  mutate(log_abund = log1p(abundance))%>% 
  mutate(log_rich = log1p(raw_rich))

str(data_rec_long)
data_rec_long %>% 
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

data_rec_long %>%
  group_by(group) %>%
  summarise(
    mean_abund = mean(abundance),
    var_abund  = var(abundance),
    var_mean_ratio_ab = var_abund / mean_abund   
  ) %>%
  arrange(desc(var_mean_ratio_ab))
data_rec_long %>%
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
# Negbinomial: all
# zeroinflated nb: g_birds, trmt
#### Richness:
# Poisson: seedlings, fbirds, bees, g_mmls, bats, dbtl, frogs, ants, sbtl
# zero inflated poisson: g_birds, trmt
# Negbinomial: noc_insc, moths, ll_art, 

taxa_abund_check <- NA


taxa_rich_check  <- c("bees", "sdlngs", "f_birds")

check_family <- function(taxon_name, response_var, predictors_formula) {
  
  taxon_data <- data_rec[[taxon_name]]
  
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


# abund_predictors <- "scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1)"
# 
# abund_results <- map_dfr(
#   taxa_abund_check, 
#   ~ check_family(.x, "abundance", abund_predictors)
# )
# 
# abund_results %>% select(taxon, response, best_model, elpd_diff, se_diff, ratio, decisive)
# ants_row <- abund_results %>% filter(taxon == "ants")

# fit_pois_ants <- ants_row$fit_pois[[1]]
# fit_nb_ants   <- ants_row$fit_nb[[1]]
# 
# summary(fit_nb_ants)
# loo(fit_nb_ants)
# pp_check(fit_nb_ants, type = "stat", stat = "var")
# pp_check(fit_pois_ants, type = "stat", stat = "var")

# Poisson: 
# Negbinomial: 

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

# Poisson: f_birds, sdlngs
# Negbinomial: moths


## ZERO INFLATION

map_dfr(names(data_rec), function(t) {
  df <- data_rec[[t]]
  tibble(taxon          = t,
         pct_zero_abund = mean(df$abundance == 0),
         pct_zero_rich  = mean(df$raw_rich == 0),
         inconsistent   = sum(df$abundance == 0 & df$raw_rich > 0))
})


check_zero_fit <- function(fit, response_col) {
  yrep  <- posterior_predict(fit)
  y_obs <- fit$data[[response_col]]
  
  rep_zero_pct <- apply(yrep, 1, function(x) mean(x == 0))
  
  tibble(
    obs_zero_pct      = mean(y_obs == 0),
    rep_zero_pct_mean = mean(rep_zero_pct),
    pct_rank          = mean(rep_zero_pct < mean(y_obs == 0))
  )
}
# pct_rank near 0.5 -> base family already handles the zeros, skip the ZI test
# pct_rank near 0   -> model produces FEWER zeros than observed -> ZI likely needed

# free screen using fits you already have from check_family():
check_zero_fit(rich_results %>% filter(taxon == "f_birds") %>% pull(fit_pois) %>% .[[1]],
               "raw_rich")
check_zero_fit(rich_results %>% filter(taxon == "sdlngs") %>% pull(fit_pois) %>% .[[1]],
               "raw_rich")


# ---- formal comparison: base family vs zero-inflated ----------------------
test_zero_inflation <- function(taxon_name, response_var, base_predictors,
                                base_family = c("poisson", "negbinomial"),
                                adapt_delta_val = 0.95) {
  
  base_family <- match.arg(base_family)
  taxon_data  <- data_rec[[taxon_name]]
  
  form <- as.formula(paste(response_var, "~", paste(base_predictors, collapse = " + ")))
  
  fam_base <- switch(base_family,
                     poisson     = poisson(),
                     negbinomial = negbinomial())
  fam_zi   <- switch(base_family,
                     poisson     = zero_inflated_poisson(),
                     negbinomial = zero_inflated_negbinomial())
  
  fit_base <- brm(bf(form, family = fam_base), data = taxon_data,
                  cores = 4, control = list(adapt_delta = adapt_delta_val))
  fit_zi   <- brm(bf(form, family = fam_zi), data = taxon_data,
                  cores = 4, control = list(adapt_delta = adapt_delta_val))
  
  fit_base <- add_criterion(fit_base, "loo", moment_match = TRUE)
  fit_zi   <- add_criterion(fit_zi,   "loo", moment_match = TRUE)
  
  comp <- loo_compare(fit_base, fit_zi)
  
  tibble(
    taxon       = taxon_name,
    response    = response_var,
    base_family = base_family,
    best        = if_else(grepl("fit_zi", rownames(comp)[1]), "zero_inflated", "base"),
    elpd_diff   = comp[2, "elpd_diff"],
    se_diff     = comp[2, "se_diff"],
    ratio       = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
    decisive    = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
    rhat_base   = max(rhat(fit_base), na.rm = TRUE),
    rhat_zi     = max(rhat(fit_zi),   na.rm = TRUE),
    fit_base    = list(fit_base),
    fit_zi      = list(fit_zi)
  )
}

abund_base_zi <- c("R_RegTime", "MeanIndex1", "DeltaIndex1")
rich_base_zi  <- c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)")

# g_birds excluded: 64.4% zeros is unambiguous, fitted directly below.
# dbtl included at 11.1% - drop the two dbtl rows if you want a tighter batch.
zero_candidates <- tribble(
  ~taxon,     ~response_var, ~which_pred, ~base_family,
  "f_birds",  "raw_rich",    "rich",      "poisson",
  "f_birds",  "abundance",   "abund",     "negbinomial",
  "g_mmls",   "raw_rich",    "rich",      "poisson",
  "g_mmls",   "abundance",   "abund",     "negbinomial",
  "sdlngs",   "raw_rich",    "rich",      "poisson",
  "sdlngs",   "abundance",   "abund",     "negbinomial",
  "dbtl",     "raw_rich",    "rich",      "poisson",
  "dbtl",     "abundance",   "abund",     "negbinomial"
)

zero_results <- pmap_dfr(zero_candidates, function(taxon, response_var, which_pred, base_family) {
  preds <- if (which_pred == "rich") rich_base_zi else abund_base_zi
  test_zero_inflation(taxon, response_var, preds, base_family, adapt_delta_val = 0.95)
})

zero_results %>%
  select(taxon, response, base_family, best, elpd_diff, se_diff,
         ratio, decisive, rhat_base, rhat_zi)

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
  taxon_data <- data_rec[[taxon_name]]
  
  form_linear <- as.formula(paste(response_var, "~", paste(base_predictors, collapse = " + ")))
  
  if (transform_type == "quadratic") {
    extra_term <- paste0("I(", explanatory_var, "^2)")
    predictors_alt <- c(base_predictors, extra_term)
  } else if (transform_type == "log") {
    if (any(taxon_data[[explanatory_var]] < 0, na.rm = TRUE)) {
      stop(explanatory_var, " negative values — log not valid.")
    }
    log_var_name <- paste0("log_", explanatory_var)
    taxon_data[[log_var_name]] <- log(taxon_data[[explanatory_var]] + 1)
    predictors_alt <- setdiff(base_predictors, explanatory_var)
    predictors_alt <- c(predictors_alt, log_var_name)
  }
  
  form_alt <- as.formula(paste(response_var, "~", paste(predictors_alt, collapse = " + ")))
  control_args <- if (!is.null(adapt_delta_val)) list(adapt_delta = adapt_delta_val) else NULL
  
  fit_linear <- brm(bf(form_linear, family = family_choice),
                    data = taxon_data, cores = 4, control = control_args,
                    save_pars = save_pars(all = TRUE))          # <-- added
  fit_alt    <- brm(bf(form_alt, family = family_choice),
                    data = taxon_data, cores = 4, control = control_args,
                    save_pars = save_pars(all = TRUE))          # <-- added
  
  fit_linear <- add_criterion(fit_linear, "loo", moment_match = TRUE)
  fit_alt    <- add_criterion(fit_alt,    "loo", moment_match = TRUE)
  
  comp <- loo_compare(fit_linear, fit_alt)
  
  tibble(
    taxon = taxon_name, response = response_var, explanatory = explanatory_var,
    transform = transform_type,
    best = if_else(grepl("fit_alt", rownames(comp)[1]), transform_type, "linear"),
    elpd_diff = comp[2, "elpd_diff"], se_diff = comp[2, "se_diff"],
    ratio = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
    decisive = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
    fit_linear = list(fit_linear), fit_alt = list(fit_alt)
  )
}

plot_relationship(data_rec_long, "log_abund", "RegTime")

plot_relationship(data_rec_long, "log_abund", "R_RegTime")
## Raw: all

log_regtime_abund_candidates <- tribble(
  ~taxon,   ~family,
  # "bats",   negbinomial(),
  # "dbtl",   negbinomial(),
  # "frogs",  negbinomial(),
  # "sbtl",   negbinomial(),
  # "sdlngs", negbinomial(),
  # "f_birds", negbinomial()
  "sbtl", negbinomial()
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

regtime_quad_candidates <- tribble(
  ~taxon,    ~family,
  # "f_birds", negbinomial(),
  # "moths",   negbinomial()
  "sbtl", negbinomial()
  # "trmt", zero_inflated_negbinomial()
)

regtime_quad_results <- pmap_dfr(regtime_quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "abundance",
    explanatory_var  = "R_RegTime",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1"),
    family_choice    = family,
    adapt_delta_val  = 0.95
  )
})

regtime_quad_results

fit_linear_fbirds <- regtime_quad_results %>% filter(taxon == "f_birds") %>% pull(fit_linear) %>% .[[1]]
fit_quad_fbirds <- regtime_quad_results %>% filter(taxon == "f_birds") %>% pull(fit_alt) %>% .[[1]]
fit_log_fbirds <- log_regtime_abund_results %>% filter(taxon == "f_birds") %>% pull(fit_alt) %>% .[[1]]

loo_compare(fit_linear_fbirds, fit_quad_fbirds, fit_log_fbirds)

fit_linear_sbtl <- regtime_quad_results %>% filter(taxon == "sbtl") %>% pull(fit_linear) %>% .[[1]]
fit_quad_sbtl <- regtime_quad_results %>% filter(taxon == "sbtl") %>% pull(fit_alt) %>% .[[1]]
fit_log_sbtl <- log_regtime_abund_results %>% filter(taxon == "sbtl") %>% pull(fit_alt) %>% .[[1]]

loo_compare(fit_linear_sbtl, fit_quad_sbtl, fit_log_sbtl)

plot_relationship(data_rec_long, "log_abund", "MeanIndex1")
## Raw: all

mean_quad_candidates <- tribble(
  ~taxon,   ~family,
  "dbtl",   negbinomial(),
  "f_birds", negbinomial(),
  "sbtl",   negbinomial()
)

mean_quad_results <- pmap_dfr(mean_quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "abundance",
    explanatory_var  = "MeanIndex1",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1"),
    family_choice    = family,
    adapt_delta_val  = 0.95
  )
})
mean_quad_results

plot_relationship(data_rec_long, "log_abund", "DeltaIndex1")
## Raw: all

quad_candidates <- tribble(
  ~taxon,   ~family,
  "ants",   negbinomial(),
  "dbtl",   negbinomial(),
  "frogs",  negbinomial()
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

plot_relationship(data_rec_long, "log_rich",  "RegTime")
plot_relationship(data_rec_long, "log_rich",  "R_RegTime")
# Raw: all

richtime_quad_candidates <- tribble(
  ~taxon,  ~family,
  "bees",  poisson(),      
  "moths", negbinomial()
)

richtime_quad_results <- pmap_dfr(richtime_quad_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "raw_rich",
    explanatory_var  = "R_RegTime",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = family,
    adapt_delta_val  = 0.95
  )
})

richtime_quad_results

plot_relationship(data_rec_long, "log_rich",  "MeanIndex1")
## Raw: all 

mean_rich_quad_candidates <- tribble(
  ~taxon,    ~family,
  "dbtl",    poisson(),
  "sbtl",    poisson(),
  "f_birds",  poisson()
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

check_conv <- function(res) {
  res %>% mutate(rhat_lin = map_dbl(fit_linear, ~ max(rhat(.x), na.rm = TRUE)),
                 rhat_alt = map_dbl(fit_alt,    ~ max(rhat(.x), na.rm = TRUE)),
                 decisive = abs(elpd_diff) > 2 * se_diff) %>%
    select(taxon, explanatory, ratio, decisive, rhat_lin, rhat_alt)
}
check_conv(mean_rich_quad_results)

plot_relationship(data_rec_long, "log_rich",  "DeltaIndex1")
## Raw: all
delta_rich_quad_candidates <- tribble(
  ~taxon,   ~family,
  # "ants",   poisson(),
  # "dbtl",   poisson(),
  # "f_birds", poisson(),
  # "frogs",  poisson(),
  # "g_mmls", poisson()
  "sbtl", poisson()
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

check_conv(delta_rich_quad_results)

plot_relationship(data_rec_long, "log_rich",  "abundance")
## Raw: moths, noc_insc, bees, ants, sbtl
## Log: bats, fbirds, frogs, llart, seedlings, dbtl, gmmls, trmt
## Quadratic: gbirds

check_log_vs_linear <- function(taxon_name, family_choice, base_predictors,
                                adapt_delta_val = 0.95) {
  
  df <- data_rec[[taxon_name]]
  
  form_linear <- as.formula(
    paste("raw_rich ~", paste(c(base_predictors, "scale(abundance)"), collapse = " + "))
  )
  form_log <- as.formula(
    paste("raw_rich ~", paste(c(base_predictors, "scale(log(abundance + 1))"), collapse = " + "))
  )
  
  fit_linear <- brm(bf(form_linear, family = family_choice),
                    data = df, cores = 4,
                    control = list(adapt_delta = adapt_delta_val),
                    save_pars = save_pars(all = TRUE))
  fit_log <- brm(bf(form_log, family = family_choice),
                 data = df, cores = 4,
                 control = list(adapt_delta = adapt_delta_val),
                 save_pars = save_pars(all = TRUE))
  
  loo_linear <- loo(fit_linear)
  loo_log    <- loo(fit_log)
  
  comp <- loo_compare(loo_linear, loo_log)
  
  tibble(
    taxon      = taxon_name,
    best       = rownames(comp)[1],
    elpd_diff  = comp[2, "elpd_diff"],
    se_diff    = comp[2, "se_diff"],
    ratio      = abs(comp[2, "elpd_diff"]) / comp[2, "se_diff"],
    decisive   = abs(comp[2, "elpd_diff"]) > 2 * comp[2, "se_diff"],
    rhat_lin   = max(brms::rhat(fit_linear), na.rm = TRUE),
    rhat_log   = max(brms::rhat(fit_log),    na.rm = TRUE),
    fit_linear = list(fit_linear),
    fit_log    = list(fit_log)
  )
}

base_preds <- c("R_RegTime", "MeanIndex1", "DeltaIndex1")

log_check_results <- bind_rows(
  # check_log_vs_linear("bats",    poisson(),     base_preds),
  # check_log_vs_linear("dbtl",    poisson(),     base_preds),
  # check_log_vs_linear("f_birds", poisson(),     base_preds),
  # check_log_vs_linear("frogs",   poisson(),     base_preds),
  # check_log_vs_linear("ll_art",  negbinomial(), base_preds),
  # check_log_vs_linear("sdlngs",  poisson(),     base_preds),
  # check_log_vs_linear("g_mmls",  poisson(),     base_preds),
  check_log_vs_linear("moths", negbinomial(),     base_preds)#,
  # check_log_vs_linear("noc_insc",   negbinomial(),     base_preds),
  # check_log_vs_linear("bees",  poisson(), base_preds),
  # check_log_vs_linear("ants",  poisson(),     base_preds),
  # check_log_vs_linear("sbtl",  poisson(),     base_preds)
  # check_log_vs_linear("trmt",  zero_inflated_poisson(),     base_preds)
)

log_check_results %>% select(taxon, best, elpd_diff, se_diff, ratio, decisive, rhat_lin, rhat_log)

fit_linear_moths <- brm(bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                             scale(abundance),
                           family = negbinomial()),
                  data = data_rec$moths, cores = 4,
                  control = list(adapt_delta = 0.99, max_treedepth = 12),
                  save_pars = save_pars(all = TRUE))
fit_log_moths <- brm(bf(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                          scale(log(abundance + 1)),
                        family = negbinomial()),
                     data = data_rec$moths, cores = 4,
                     control = list(adapt_delta = 0.99, max_treedepth = 12),
                     save_pars = save_pars(all = TRUE))

loo_linear_moths <- loo(fit_linear_moths)
loo_log_moths    <- loo(fit_log_moths)

loo_compare(loo_linear_moths, loo_log_moths)

max(rhat(fit_log_moths), na.rm = TRUE)
sum(nuts_params(fit_log_moths)$Value[nuts_params(fit_log_moths)$Parameter == "divergent__"])

max(rhat(fit_linear_moths), na.rm = TRUE)
sum(nuts_params(fit_linear_moths)$Value[nuts_params(fit_linear_moths)$Parameter == "divergent__"])

quad_abund_rich_candidates <- tribble(
  ~taxon,     ~family,
  # "bees",     negbinomial(),
  # "g_birds",  zero_inflated_poisson()
  "trmt",  zero_inflated_poisson()
)

quad_abund_rich_results <- pmap_dfr(quad_abund_rich_candidates, function(taxon, family) {
  test_transformation(
    taxon_name       = taxon,
    response_var     = "raw_rich",
    explanatory_var  = "scale(abundance)",
    transform_type   = "quadratic",
    base_predictors  = c("R_RegTime", "MeanIndex1", "DeltaIndex1", "scale(abundance)"),
    family_choice    = family,
    adapt_delta_val  = 0.95
  )
})
quad_abund_rich_results

fit_quad_trmt <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + scale(abundance) +
                          I(scale(abundance)^2),
                        family = zero_inflated_poisson()),
                     data = data_rec$trmt, cores = 4,
                     control = list(adapt_delta = 0.95),
                     save_pars = save_pars(all = TRUE))
fit_quad_trmt <- add_criterion(fit_quad_trmt, "loo")

fit_linear_trmt <- log_check_results %>% filter(taxon == "trmt") %>% pull(fit_linear) %>% .[[1]]
fit_linear_trmt <- add_criterion(fit_linear_trmt, "loo")

fit_log_trmt    <- log_check_results %>% filter(taxon == "trmt") %>% pull(fit_log)    %>% .[[1]]
fit_log_trmt <- add_criterion(fit_log_trmt, "loo")

loo_compare(fit_quad_trmt, fit_linear_trmt, fit_log_trmt)

fit_linear_bees <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + scale(abundance),
                          family = negbinomial()),
                       data = data_rec$bees, cores = 4,
                       control = list(adapt_delta = 0.95),
                       save_pars = save_pars(all = TRUE))

fit_quad_bees <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + scale(abundance) +
                          I(scale(abundance)^2),
                        family = negbinomial()),
                     data = data_rec$bees, cores = 4,
                     control = list(adapt_delta = 0.95),
                     save_pars = save_pars(all = TRUE))

max(brms::rhat(fit_linear_bees), na.rm = TRUE)
max(brms::rhat(fit_quad_bees), na.rm = TRUE)

any(is.na(log_lik(fit_linear_bees)))
any(is.na(log_lik(fit_quad_bees)))

loo_linear_bees <- loo(fit_linear_bees)
loo_quad_bees   <- loo(fit_quad_bees)
loo_linear_bees
loo_quad_bees
loo_compare(loo_linear_bees, loo_quad_bees)

fit_linear_gbirds_test <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + scale(abundance),
                                 family = zero_inflated_poisson()),
                              data = data_rec$g_birds, cores = 4,
                              control = list(adapt_delta = 0.95),
                              save_pars = save_pars(all = TRUE))

fit_quad_gbirds_test <- brm(bf(raw_rich ~ R_RegTime + MeanIndex1 + DeltaIndex1 + scale(abundance) +
                                 I(scale(abundance)^2),
                               family = zero_inflated_poisson()),
                            data = data_rec$g_birds, cores = 4,
                            control = list(adapt_delta = 0.95),
                            save_pars = save_pars(all = TRUE))

max(brms::rhat(fit_linear_gbirds_test), na.rm = TRUE)
max(brms::rhat(fit_quad_gbirds_test), na.rm = TRUE)
any(is.na(log_lik(fit_linear_gbirds_test)))
any(is.na(log_lik(fit_quad_gbirds_test)))


loo_linear_gbirds <- loo(fit_linear_gbirds_test)
loo_quad_gbirds   <- loo(fit_quad_gbirds_test)
loo_linear_gbirds
loo_quad_gbirds
loo_compare(loo_linear_gbirds, loo_quad_gbirds)
loo_quad_gbirds_mm <- loo(fit_quad_gbirds_test, moment_match = TRUE)
loo_compare(loo_linear_gbirds, loo_quad_gbirds_mm)

#--------- Mean and Delta -----------
## Mean: log in both RegTime and R_RegTime
## Delta: linear in both

plot_level <- data_rec$ants %>%
  distinct(Plot_ID, RegTime, R_RegTime, MeanIndex1, DeltaIndex1)

# visual first
ggplot(plot_level, aes(RegTime, MeanIndex1)) +
  geom_point() + geom_smooth(method = "loess", span = 1.2) + theme_classic()
ggplot(plot_level, aes(RegTime, DeltaIndex1)) +
  geom_point() + geom_smooth(method = "loess", span = 1.2) + theme_classic()

ggplot(plot_level, aes(R_RegTime, MeanIndex1)) +
  geom_point() + geom_smooth(method = "loess", span = 1.2) + theme_classic()
ggplot(plot_level, aes(R_RegTime, DeltaIndex1)) +
  geom_point() + geom_smooth(method = "loess", span = 1.2) + theme_classic()

# MeanIndex1: log (saturating, monotonic) — note R_RegTime is a rank
# starting at 1, so it's strictly positive and log() is valid directly

## Reg Time
fit_mean_lin_rg <- brm(MeanIndex1 ~ scale(RegTime), data = plot_level,
                    cores = 4, save_pars = save_pars(all = TRUE))
fit_mean_log_rg <- brm(MeanIndex1 ~ scale(log(RegTime +1)), data = plot_level,
                    cores = 4, save_pars = save_pars(all = TRUE))
loo_compare(loo(fit_mean_lin_rg), loo(fit_mean_log_rg))

## R_RegTime
fit_mean_lin <- brm(MeanIndex1 ~ scale(R_RegTime), data = plot_level,
                    cores = 4, save_pars = save_pars(all = TRUE))
fit_mean_log <- brm(MeanIndex1 ~ scale(log(R_RegTime)), data = plot_level,
                    cores = 4, save_pars = save_pars(all = TRUE))
loo_compare(loo(fit_mean_lin), loo(fit_mean_log))


# DeltaIndex1: quadratic (non-monotonic)

## RegTime

fit_delta_lin_rg  <- brm(DeltaIndex1 ~ scale(RegTime), data = plot_level,
                      cores = 4, save_pars = save_pars(all = TRUE))
fit_delta_quad_rg <- brm(DeltaIndex1 ~ scale(RegTime) + I(scale(RegTime)^2),
                      data = plot_level, cores = 4, save_pars = save_pars(all = TRUE))
loo_compare(loo(fit_delta_lin_rg), loo(fit_delta_quad_rg))

## R_RegTime
fit_delta_lin  <- brm(DeltaIndex1 ~ scale(R_RegTime), data = plot_level,
                      cores = 4, save_pars = save_pars(all = TRUE))
fit_delta_quad <- brm(DeltaIndex1 ~ scale(R_RegTime) + I(scale(R_RegTime)^2),
                      data = plot_level, cores = 4, save_pars = save_pars(all = TRUE))
loo_compare(loo(fit_delta_lin), loo(fit_delta_quad))

# Number of plots per taxon in data_rec, and which taxa deviate from
# the full 45-plot set (relevant for deciding whether the shared
# structural equations need to be re-estimated per taxon-subset).

plot_counts <- map_dfr(names(data_rec), function(taxon) {
  tibble(taxon = taxon, n_plots = nrow(data_rec[[taxon]]))
}) %>%
  arrange(n_plots)

plot_counts

# flag which taxa have fewer than the full 45
plot_counts %>% filter(n_plots < 45)

make_plot_level <- function(taxon_name) {
  data_rec[[taxon_name]] %>%
    distinct(Plot_ID, R_RegTime, MeanIndex1, DeltaIndex1)
}

plot_relationship_single <- function(taxon_name) {
  pl <- make_plot_level(taxon_name)
  
  p1 <- ggplot(pl, aes(R_RegTime, MeanIndex1)) +
    geom_point() + geom_smooth(method = "loess", span = 1.2) +
    labs(title = paste(taxon_name, "- MeanIndex1")) + theme_classic()
  
  p2 <- ggplot(pl, aes(R_RegTime, DeltaIndex1)) +
    geom_point() + geom_smooth(method = "loess", span = 1.2) +
    labs(title = paste(taxon_name, "- DeltaIndex1")) + theme_classic()
  
  list(mean_plot = p1, delta_plot = p2)
}

plot_relationship_single("frogs")
plot_relationship_single("ll_art")
plot_relationship_single("sdlngs")

test_mean_delta <- function(taxon_name) {
  pl <- make_plot_level(taxon_name)
  
  fit_mean_lin  <- brm(MeanIndex1 ~ scale(R_RegTime), data = pl,
                       cores = 4, save_pars = save_pars(all = TRUE))
  fit_mean_log  <- brm(MeanIndex1 ~ scale(log(R_RegTime)), data = pl,
                       cores = 4, save_pars = save_pars(all = TRUE))
  fit_mean_quad <- brm(MeanIndex1 ~ scale(R_RegTime) + I(scale(R_RegTime)^2), data = pl,
                       cores = 4, save_pars = save_pars(all = TRUE))
  
  fit_delta_lin  <- brm(DeltaIndex1 ~ scale(R_RegTime), data = pl,
                        cores = 4, save_pars = save_pars(all = TRUE))
  fit_delta_quad <- brm(DeltaIndex1 ~ scale(R_RegTime) + I(scale(R_RegTime)^2), data = pl,
                        cores = 4, save_pars = save_pars(all = TRUE))
  
  list(
    taxon = taxon_name,
    mean_comp  = loo_compare(loo(fit_mean_lin), loo(fit_mean_log), loo(fit_mean_quad)),
    delta_comp = loo_compare(loo(fit_delta_lin), loo(fit_delta_quad))
  )
}

results_frogs  <- test_mean_delta("frogs")
results_llart  <- test_mean_delta("ll_art")
results_sdlngs <- test_mean_delta("sdlngs")

results_frogs$mean_comp;  results_frogs$delta_comp
results_llart$mean_comp; results_llart$delta_comp
results_sdlngs$mean_comp; results_sdlngs$delta_comp

################### For the pooled model: ###

data_pooled <- data_rec_long %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s     = as.numeric(scale(R_RegTime)),
    MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(DeltaIndex1))
  )

# sanity: per-taxon scaling should give mean ~0 / sd ~1 within each group
data_pooled %>%
  group_by(group) %>%
  summarise(mean_la = mean(log_abund_s), sd_la = sd(log_abund_s))

# visual check of the shared log transform
data_pooled %>%
  ggplot(aes(x = log_abund_s, y = raw_rich)) +
  geom_point(alpha = 0.4, size = 1) +
  geom_smooth(method = "loess", se = TRUE, span = 1.2, linewidth = 0.6) +
  facet_wrap(~ group, scales = "free_y") +
  theme_classic(base_size = 9)


#############################################################
## STEP 1 — RE-TEST: correlated vs uncorrelated random slopes
##
## On data_all this failed: correlation CIs spanned +-1 with only
## 13 taxa. data_rec has FEWER plots per taxon (45 vs 62), so it
## should not improve - but confirm rather than assume. Cheap
## exploratory run is enough to see it fail (or not).
#############################################################

fit_cor_test <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s | group),
     family = negbinomial()),
  data = data_pooled,
  cores = 4, chains = 4, iter = 1000, warmup = 500,
  control = list(adapt_delta = 0.9)
)

max(rhat(fit_cor_test), na.rm = TRUE)
sum(nuts_params(fit_cor_test)$Value[nuts_params(fit_cor_test)$Parameter == "divergent__"])

# THE decisive check: do the correlation CIs span +-1?
summary(fit_cor_test)$random$group
# If the cor(...) rows have CIs like [-0.9, 0.9], they are not identified
# -> use || (uncorrelated) below, and report this check in the methods.


#############################################################
## STEP 2 — RE-TEST: does shape ~ (1|group) need a tight prior?
##
## On data_all, shape ~ (1|group) funnelled badly and needed
## exponential(2) on the shape random-effect SD just to converge.
## Old-growth plots are gone from data_rec, which may have reduced
## the spread of per-taxon overdispersion. Genuinely open question.
##
## Fit three versions and compare.
#############################################################

# per-taxon abundance dispersion, to see how wide the shape spread is here
data_pooled %>%
  group_by(group) %>%
  summarise(ratio_ab = var(abundance) / mean(abundance)) %>%
  arrange(desc(ratio_ab))

# 2a. single shared shape (simplest)
fit_ab_sharedshape <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
     family = negbinomial()),
  data = data_pooled,
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)
max(rhat(fit_ab_sharedshape), na.rm = TRUE)
sum(nuts_params(fit_ab_sharedshape)$Value[nuts_params(fit_ab_sharedshape)$Parameter == "divergent__"])

# 2b. group-varying shape, NO special prior (does it converge unaided now?)
fit_ab_shapevar_noprior <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)
max(rhat(fit_ab_shapevar_noprior), na.rm = TRUE)
sum(nuts_params(fit_ab_shapevar_noprior)$Value[nuts_params(fit_ab_shapevar_noprior)$Parameter == "divergent__"])

# 2c. group-varying shape WITH the tight prior (the data_all fix)
prior_shapevar <- prior(exponential(2), class = "sd", dpar = "shape")

fit_ab_shapevar_prior <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  prior = prior_shapevar,
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)
max(rhat(fit_ab_shapevar_prior), na.rm = TRUE)
sum(nuts_params(fit_ab_shapevar_prior)$Value[nuts_params(fit_ab_shapevar_prior)$Parameter == "divergent__"])

# DECISION: use the simplest version that converges cleanly (R-hat <= 1.01,
# ~no divergences). If 2b converges, the tight prior is no longer needed and
# that is worth reporting as a data_rec-specific improvement.

fit_ab_sharedshape      <- add_criterion(fit_ab_sharedshape,      "loo", moment_match = TRUE)
fit_ab_shapevar_noprior <- add_criterion(fit_ab_shapevar_noprior, "loo", moment_match = TRUE)
fit_ab_shapevar_prior   <- add_criterion(fit_ab_shapevar_prior,   "loo", moment_match = TRUE)

loo_compare(fit_ab_sharedshape, fit_ab_shapevar_noprior, fit_ab_shapevar_prior)
# On data_all the group-varying shape gained ~110 elpd over shared shape.
# Check whether that still holds, and apply the 2*se_diff rule.


#############################################################
## STEP 3 — FINAL ABUNDANCE MODEL
##
## Step 2 result: shared shape decisively worse (elpd_diff -80.8,
## se_diff 12.6). 2b (no prior) vs 2c (exponential(2) prior) are
## statistically identical (elpd_diff -0.1, se_diff 0.6) and 2b
## converges cleanly unaided (R-hat 1.007, 0 divergences, fewer
## problematic pareto-k points than 2c: 2 vs 5). Using 2b - NO
## shape prior needed on data_rec, unlike data_all.
#############################################################

fit_pooled_abund_final <- brm(
  bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(rhat(fit_pooled_abund_final), na.rm = TRUE)
sum(nuts_params(fit_pooled_abund_final)$Value[nuts_params(fit_pooled_abund_final)$Parameter == "divergent__"])
summary(fit_pooled_abund_final)

pp_check(fit_pooled_abund_final, type = "stat", stat = "mean")
pp_check(fit_pooled_abund_final, type = "stat", stat = "sd")
# the important one, given the shared-shape risk:
pp_check(fit_pooled_abund_final, type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_pooled_abund_final, type = "stat_grouped", group = "group", stat = "sd")

loo_abund_check <- loo(fit_pooled_abund_final)
loo_abund_check   # check pareto-k table; only moment-match below if it's bad
# fit_pooled_abund_final <- add_criterion(fit_pooled_abund_final, "loo", moment_match = TRUE)
fit_pooled_abund_final$criteria$loo <- loo_abund_check


#############################################################
## STEP 4 — RICHNESS MODEL
##
## Per-taxon families on data_rec are mixed: Poisson for 9 taxa,
## NB for noc_insc / moths / ll_art, ZI-Poisson for g_birds.
## A single NB with shape ~ (1|group) can absorb this: a large
## per-taxon shape reproduces Poisson-like behaviour. A single
## SHARED shape cannot. So shape ~ (1|group) is not optional here.
#############################################################

## Following the abundance result: fit BOTH with and without a shape
## prior, using distinct names, and formally compare - same logic as
## Step 2. Don't assume abundance's answer carries over to richness.

fit_rich_shapevar_noprior <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)
max(rhat(fit_rich_shapevar_noprior), na.rm = TRUE)
sum(nuts_params(fit_rich_shapevar_noprior)$Value[nuts_params(fit_rich_shapevar_noprior)$Parameter == "divergent__"])

fit_rich_shapevar_prior <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  prior = prior_shapevar,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.95, max_treedepth = 12)
)
max(rhat(fit_rich_shapevar_prior), na.rm = TRUE)
sum(nuts_params(fit_rich_shapevar_prior)$Value[nuts_params(fit_rich_shapevar_prior)$Parameter == "divergent__"])

# formal comparison, same rule as Step 2
loo_rich_noprior <- loo(fit_rich_shapevar_noprior, moment_match = TRUE)
loo_rich_prior   <- loo(fit_rich_shapevar_prior, moment_match = TRUE)
loo_rich_noprior
loo_rich_prior
loo_compare(loo_rich_prior, loo_rich_noprior)
# if non-decisive (ratio < 2), prefer no-prior for consistency with the
# abundance model and fewer assumptions to justify in methods.

# scale up the WINNING version only, as fit_pooled_rich_final
fit_pooled_rich_final <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  # prior = prior_shapevar,   # uncomment only if the prior version won above
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(rhat(fit_pooled_rich_final), na.rm = TRUE)
sum(nuts_params(fit_pooled_rich_final)$Value[nuts_params(fit_pooled_rich_final)$Parameter == "divergent__"])
summary(fit_pooled_rich_final)
summary(fit_pooled_rich_final)$random$group

pp_check(fit_pooled_rich_final, type = "stat", stat = "mean")
pp_check(fit_pooled_rich_final, type = "stat", stat = "sd")
pp_check(fit_pooled_rich_final, type = "stat_grouped", group = "group", stat = "mean")
pp_check(fit_pooled_rich_final, type = "stat_grouped", group = "group", stat = "sd")

loo_result <- loo(fit_pooled_rich_final)
loo_result   # check pareto-k table; moment-match only if it's bad
fit_pooled_rich_final$criteria$loo <- loo_result
problematic_idx <- which(loo_result$diagnostics$pareto_k > 0.7)
data_pooled[problematic_idx, c("Plot_ID", "group", "abundance", "raw_rich")]


#############################################################
## STEP 5 — OPTIONAL: zero-inflation in the pooled richness model
##
## g_birds needs ZI individually (64.4% zeros). zi ~ (1|group)
## lets the ZI probability vary by taxon and shrink toward zero
## for taxa that do not need it. But it adds a second funnel-prone
## hierarchical term on top of shape ~ (1|group) - watch
## convergence closely. If it will not converge, note the
## limitation instead of forcing it.
#############################################################

fit_pooled_rich_zi <- brm(
  bf(raw_rich ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
     shape ~ (1 | group),
     zi ~ (1 | group),
     family = zero_inflated_negbinomial()),
  data = data_pooled,
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 2000, warmup = 1000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

max(rhat(fit_pooled_rich_zi), na.rm = TRUE)
sum(nuts_params(fit_pooled_rich_zi)$Value[nuts_params(fit_pooled_rich_zi)$Parameter == "divergent__"])

loo_zi_check <- loo(fit_pooled_rich_zi)
loo_zi_check   # check pareto-k table; moment-match both models only if needed
fit_pooled_rich_zi$criteria$loo <- loo_zi_check
loo_compare(fit_pooled_rich_final, fit_pooled_rich_zi)
# apply the 2*se_diff rule; only adopt ZI if decisive AND convergence is clean