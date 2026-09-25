#############################################################
## Rarefied-richness robustness rerun -- Step 5, Stage 1: Pooled
## SIMPLIFIED model, DEFAULT PRIORS
##
## Same structure/conventions as Step 3's pooled model
## (04_pooled_SEMs_default.R): two separate single-equation pooled
## models, MeanIndex1_s/DeltaIndex1_s/log_abund_s as given predictors
## (not jointly modeled -- same pseudo-replication-avoidance precedent),
## richness family skew_normal with BOTH sigma~(1|group) and
## alpha~(1|group) group-varying (see Step 3 header for the full
## rationale -- direct analog of VVH/main-pipeline's shape~(1|group)
## trick, extended to two dpars since skew_normal separates scale from
## shape), uncorrelated (||) random slopes, adapt_delta=0.99/
## max_treedepth=12 (carried straight over, Step 2/3 already established
## this is needed for this pipeline's hierarchical/horseshoe fits).
##
## Simplified spec (matches Step 4's per-taxon simplified structure and
## the main pipeline's 07B/12B): abundance ~ MeanIndex1_s only
## (RegTime_s, DeltaIndex1_s dropped). richness ~ RegTime_s +
## DeltaIndex1_s + log_abund_s (MeanIndex1_s dropped). 11 taxa (trmt,
## g_birds excluded -- see STATUS_TABLE.md; noc_insc also now excluded,
## see below).
##
## REFIT (11-taxon set, 2026-08-26): noc_insc EXCLUDED from the pooled
## stack only (per-taxon fits untouched) -- same 2026-08-26 user decision
## as Step 3's pooled model (04_pooled_SEMs_default.R), which also has the
## fuller rationale plus the zero-inflation applicability note (doesn't
## apply to this pipeline) and the correlated-vs-uncorrelated random-
## slopes formal test for the FULL model's richness equation. Re-tested
## below for THIS simplified formula's own (smaller) random-effect
## structure, since it was never assumed to transfer automatically. Old
## 12-taxon fits archived as *_12taxa_nocinsc_superseded.rds.
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Step 3) --------------------------------------------

resp_data   <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data    <- read.csv(here("Data/Processed/pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

resp_data$noc_insc <- resp_data$noc_insc %>%
  mutate(across(c(abundance, raw_rich, rr_rich_mn, rr_rich_sd),
                ~ if_else(plot %in% c("CR09", "PR29"), NA_real_, .)))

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

data_rec$noc_insc <- data_rec$noc_insc %>% filter(!is.na(abundance))

excluded_taxa <- c("trmt", "g_birds", "noc_insc")
data_rec <- data_rec[!names(data_rec) %in% excluded_taxa]

cat("=== Taxa included in pooled simplified model ===\n", paste(names(data_rec), collapse=", "), "\n")
cat("N taxa:", length(data_rec), "(expect 11, noc_insc now also excluded)\n")
stopifnot(!"noc_insc" %in% names(data_rec))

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
    "| nrow =", nrow(data_pooled), "(expect 11 groups, noc_insc excluded) ===\n")
stopifnot(dplyr::n_distinct(data_pooled$group) == 11, !"noc_insc" %in% unique(data_pooled$group))

# ---- Checkpointing --------------------------------------------------------

out_dir  <- here("Output/Rarefied/Step5_results")
ckpt_dir <- here("Output/Rarefied/Step5_results/checkpoints")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)
ckpt_path <- function(...) file.path(ckpt_dir, paste0(paste(..., sep = "_"), ".rds"))

checkpoint <- function(path, expr) {
  if (file.exists(path)) {
    message("Checkpoint found, loading: ", path)
    return(readRDS(path))
  }
  result <- expr
  saveRDS(result, path)
  result
}

#############################################################
## NEW CHECK -- correlated vs uncorrelated random slopes, simplified
## structure (item 4). Re-tested here (not assumed to transfer from the
## full-model check in 04_pooled_SEMs_default.R) since the simplified
## richness equation has fewer random-slope terms (MeanIndex1_s dropped).
#############################################################

fit_cor_test <- checkpoint(ckpt_path("S3", "cortest"), {
  gc()
  brm(
    bf(rr_rich_mn ~ RegTime_s + DeltaIndex1_s + log_abund_s +
         (1 + RegTime_s + DeltaIndex1_s + log_abund_s | group),
       sigma ~ (1 | group),
       alpha ~ (1 | group),
       family = skew_normal()),
    data = data_pooled,
    cores = 4, chains = 4, iter = 1000, warmup = 500,
    control = list(adapt_delta = 0.9)
  )
})

cat("\n=== Correlated-slopes sanity check (simplified richness, 11-taxon) ===\n")
cat("Rhat max:", max(brms::rhat(fit_cor_test), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_cor_test)$Value[nuts_params(fit_cor_test)$Parameter == "divergent__"]), "\n")
cor_summary <- summary(fit_cor_test)$random$group
print(cor_summary)
saveRDS(cor_summary, file.path(out_dir, "Stage1_cortest_summary.rds"))
rm(fit_cor_test); gc()

#############################################################
## POOLED ABUNDANCE MODEL (simplified: MeanIndex1_s only), default priors
#############################################################

fit_pooled_abund <- checkpoint(ckpt_path("S3", "abund"), {
  gc()
  brm(
    bf(abundance ~ MeanIndex1_s + (1 + MeanIndex1_s || group),
       shape ~ (1 | group),
       family = negbinomial()),
    data = data_pooled,
    prior = prior(exponential(2), class = "sd", dpar = "shape"),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled ABUNDANCE model (simplified, default priors) ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_abund), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund), na.rm = TRUE), "\n")
n_treedepth <- sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth, "\n")

#############################################################
## POOLED RICHNESS MODEL (simplified: MeanIndex1_s dropped), default
## priors -- skew_normal, sigma AND alpha both group-varying
#############################################################

fit_pooled_rich <- checkpoint(ckpt_path("S3", "rich"), {
  gc()
  brm(
    bf(rr_rich_mn ~ RegTime_s + DeltaIndex1_s + log_abund_s +
         (1 + RegTime_s + DeltaIndex1_s + log_abund_s || group),
       sigma ~ (1 | group),
       alpha ~ (1 | group),
       family = skew_normal()),
    data = data_pooled,
    prior = c(prior(exponential(2), class = "sd", dpar = "sigma"),
              prior(exponential(2), class = "sd", dpar = "alpha")),
    save_pars = save_pars(all = TRUE),
    cores = 4, chains = 4, iter = 4000, warmup = 2000,
    control = list(adapt_delta = 0.99, max_treedepth = 12)
  )
})

cat("\n=== Pooled RICHNESS model (simplified, default priors) ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_rich), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SUMMARY -------------------------------------------------------------

stage1_summary <- tibble(
  model = c("abundance", "richness"),
  rhat_max = c(max(brms::rhat(fit_pooled_abund), na.rm = TRUE), max(brms::rhat(fit_pooled_rich), na.rm = TRUE)),
  divergences = c(sum(nuts_params(fit_pooled_abund)$Value[nuts_params(fit_pooled_abund)$Parameter == "divergent__"]),
                   sum(nuts_params(fit_pooled_rich)$Value[nuts_params(fit_pooled_rich)$Parameter == "divergent__"])),
  min_neff_ratio = c(min(neff_ratio(fit_pooled_abund), na.rm = TRUE), min(neff_ratio(fit_pooled_rich), na.rm = TRUE)),
  n_max_treedepth = c(n_treedepth, n_treedepth_r)
)
cat("\n\n=====================================================\n")
cat("STEP 5 STAGE 1 COMPLETE (pooled simplified, default priors, 11 taxa, noc_insc excluded):\n")
print(as.data.frame(stage1_summary))
cat("=====================================================\n")
saveRDS(stage1_summary, file.path(out_dir, "Stage1_convergence_summary.rds"))
