#############################################################
## S3_02_pooled_SEM.R
## SI rarefied richness: pooled hypothesis-specified models, horseshoe priors (11 assemblages)
##
## Input : Data/Processed/*
## Output: Output/Rarefied/Models/fit_pooled_simp_hs_rare_{abund,rich}.rds
##
## Two single-equation pooled models (abundance: negbinomial + shape ~ (1|group);
## richness: skew_normal + sigma ~ (1|group) + alpha ~ (1|group)), uncorrelated (||)
## random slopes. The structural paths (time -> amount, time -> heterogeneity) are the
## same as in the main model and are taken from the plot-level fits of 07_pooled_SEM.R.
## Paths are relative to the project root via here().
#############################################################
set.seed(1212)

# ---- DATA --------------------------------------------------------------------

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/exp_data.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

resp_data[["noc_insc"]] <- NULL

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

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

excluded_taxa <- c("trmt", "g_birds")
data_rec <- data_rec[!names(data_rec) %in% excluded_taxa]

cat("=== Taxa included in pooled simplified model ===\n", paste(names(data_rec), collapse=", "), "\n")
cat("N taxa:", length(data_rec), "(expect 11)\n")

data_rec_long <- bind_rows(data_rec)

data_pooled <- data_rec_long %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(
    RegTime_s     = as.numeric(scale(R_RegTime)),
    MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
    DeltaIndex1_s = as.numeric(scale(DeltaIndex1))
  )

cat("=== data_pooled: n_distinct(group) =", dplyr::n_distinct(data_pooled$group),
    "| nrow =", nrow(data_pooled), "(expect 11 groups) ===\n")
stopifnot(dplyr::n_distinct(data_pooled$group) == 11)

#############################################################
## POOLED ABUNDANCE MODEL (MeanIndex1_s only), horseshoe priors
#############################################################

fit_pooled_abund_hs <- brm(
  bf(abundance ~ MeanIndex1_s + (1 + MeanIndex1_s || group),
     shape ~ (1 | group),
     family = negbinomial()),
  data = data_pooled,
  prior = c(
    prior(horseshoe(df = 3), class = "b"),
    prior(exponential(2), class = "sd", dpar = "shape")
  ),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

cat("\n=== Pooled ABUNDANCE model (simplified, horseshoe) ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_abund_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund_hs), na.rm = TRUE), "\n")
n_treedepth_a <- sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_a, "\n")

#############################################################
## POOLED RICHNESS MODEL (MeanIndex1_s dropped), horseshoe priors
## skew_normal, sigma AND alpha both group-varying
#############################################################

fit_pooled_rich_hs <- brm(
  bf(rr_rich_mn ~ RegTime_s + DeltaIndex1_s + log_abund_s +
       (1 + RegTime_s + DeltaIndex1_s + log_abund_s || group),
     sigma ~ (1 | group),
     alpha ~ (1 | group),
     family = skew_normal()),
  data = data_pooled,
  prior = c(
    prior(horseshoe(df = 3), class = "b"),
    prior(exponential(2), class = "sd", dpar = "sigma"),
    prior(exponential(2), class = "sd", dpar = "alpha")
  ),
  save_pars = save_pars(all = TRUE),
  cores = 4, chains = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 12)
)

cat("\n=== Pooled RICHNESS model (simplified, horseshoe) ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_rich_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich_hs), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SAVE --------------------------------------------------------------------

dir.create(here("Output/Rarefied/Models"), showWarnings = FALSE, recursive = TRUE)
saveRDS(fit_pooled_abund_hs, here("Output/Rarefied/Models/fit_pooled_simp_hs_rare_abund.rds"))
saveRDS(fit_pooled_rich_hs,  here("Output/Rarefied/Models/fit_pooled_simp_hs_rare_rich.rds"))
