#############################################################
## S2_02_pooled_SEM.R
## SI land-use legacy: pooled main SEM (07_pooled_SEM.R construction) with legacy added to all four equations
##
## Input : Data/Processed/*
## Output: Output/Legacy/fits/fit_pooled_sem_hs_rec_simp_legacy.rds
## Paths are relative to the project root via here().
#############################################################
set.seed(1212)

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/exp_data.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))
resp_data[["noc_insc"]] <- NULL

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

add_legacy <- function(d) {
  d %>% mutate(Legacy01 = case_when(
    grepl("cacao",   Treatment2, ignore.case = TRUE) ~ 0,
    grepl("pasture", Treatment2, ignore.case = TRUE) ~ 1))
}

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
    filter(!is.na(MeanIndex1)) %>%
    add_legacy()
}, resp_data, names(resp_data))
stopifnot(!anyNA(bind_rows(data_rec)$Legacy01))

# plot-level data (45 recovery plots), global-rank R_RegTime as in the SEMs
plot_data <- pca_ind_rec %>%
  select(-R_RegTime) %>%
  filter(!Plot_ID %in% c("PR35", "CR15")) %>%
  left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
            by = "Plot_ID") %>%
  add_legacy()

hs_prior_biv <- c(
  prior(horseshoe(df = 3), class = "b", resp = "abundance"),
  prior(horseshoe(df = 3), class = "b", resp = "rawrich"),
  prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
  prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1")
)


data_pooled <- bind_rows(data_rec) %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(RegTime_s     = as.numeric(scale(R_RegTime)),
         MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
         DeltaIndex1_s = as.numeric(scale(DeltaIndex1)),
         logRegTime_s  = as.numeric(scale(log(R_RegTime))),
         Legacy_s      = as.numeric(scale(Legacy01)))   # global, like other plot-level predictors


bf_abund <- bf(abundance ~ MeanIndex1_s + Legacy_s + (1 + MeanIndex1_s + Legacy_s || group),
               shape ~ (1 | group), family = negbinomial())
bf_rich  <- bf(raw_rich ~ RegTime_s + DeltaIndex1_s + log_abund_s + Legacy_s +
                 (1 + RegTime_s + DeltaIndex1_s + log_abund_s + Legacy_s || group),
               shape ~ (1 | group), family = negbinomial())
bf_mean  <- bf(MeanIndex1  ~ logRegTime_s + Legacy_s, family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ RegTime_s + Legacy_s,    family = gaussian())

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich"))
pri <- c(hs_prior_biv, shape_sd_prior)

fit_pooled_leg <- brm(
  bf_mean + bf_delta + bf_abund + bf_rich + set_rescor(FALSE),
  data = data_pooled, prior = pri, save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12), seed = 1412
)
max(brms::rhat(fit_pooled_leg), na.rm = TRUE)
sum(nuts_params(fit_pooled_leg)$Value[nuts_params(fit_pooled_leg)$Parameter == "divergent__"])
summary(fit_pooled_leg)

saveRDS(fit_pooled_leg, here("Output/Legacy/fits/fit_pooled_sem_hs_rec_simp_legacy.rds"))
