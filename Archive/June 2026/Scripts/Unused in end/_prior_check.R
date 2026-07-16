suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
})

resp_data <- readRDS(here::here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here::here("Data/Processed/pca_indexes.csv"))

data_all_raw <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1, DeltaIndex2,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0),
      R_RegTime   = dense_rank(RegTime)
    )
}, resp_data, names(resp_data))

data_all <- lapply(data_all_raw, function(df) {
  df %>%
    mutate(
      R_RegTime_s   = scale(R_RegTime)[, 1],
      MeanIndex1_s  = scale(MeanIndex1)[, 1],
      DeltaIndex1_s = scale(DeltaIndex1)[, 1],
      abundance_s   = scale(abundance)[, 1]
    )
})

# ---- Submodels ----
ants_bf_mean      <- bf(MeanIndex1  ~ R_RegTime_s, family = gaussian())
ants_bf_delta     <- bf(DeltaIndex1 ~ R_RegTime_s, family = gaussian())
ants_bf_mean_int  <- bf(MeanIndex1  ~ 1,           family = gaussian())
ants_bf_delta_int <- bf(DeltaIndex1 ~ 1,           family = gaussian())

ants_bf_abun_1 <- bf(abundance  ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_1 <- bf(rr_rich_mn ~ R_RegTime_s + MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

ants_bf_abun_4 <- bf(abundance  ~ MeanIndex1_s + DeltaIndex1_s,               family = poisson())
ants_bf_rich_4 <- bf(rr_rich_mn ~ MeanIndex1_s + DeltaIndex1_s + abundance_s, family = gaussian())

cat("=== get_prior(): Model 1 (partial) ===\n")
print(get_prior(
  ants_bf_mean + ants_bf_delta + ants_bf_abun_1 + ants_bf_rich_1 + set_rescor(FALSE),
  data = data_all$ants
))

cat("\n=== get_prior(): Model 4 (structure_only) ===\n")
print(get_prior(
  ants_bf_mean_int + ants_bf_delta_int + ants_bf_abun_4 + ants_bf_rich_4 + set_rescor(FALSE),
  data = data_all$ants
))

cat("\nnobs(data_all$ants):", nrow(data_all$ants), "\n")
cat("names(data_all):", paste(names(data_all), collapse = ", "), "\n")
