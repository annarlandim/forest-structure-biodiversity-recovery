#############################################################
## Rarefied-richness robustness rerun -- Step 3, Stage 2: Pooled model,
## HORSESHOE PRIORS
##
## Same structure as Stage 1 (04_pooled_SEMs_default.R) -- 11 taxa (trmt,
## g_birds, and now noc_insc excluded -- see Stage 1's header for the
## 2026-08-26 noc_insc decision), two separate single-equation pooled
## models (abundance: negbinomial + shape~(1|group); richness: skew_normal
## + sigma~(1|group) + alpha~(1|group)), uncorrelated (||) random slopes
## (formally re-tested in Stage 1 at the new 11-taxon count, not repeated
## per prior type), adapt_delta=0.99/max_treedepth=12 as a starting point
## (Stage 1 needed no escalation from these values, checking again here
## with horseshoe).
##
## REFIT (11-taxon set, 2026-08-26): old 12-taxon fits archived as
## *_12taxa_nocinsc_superseded.rds.
##
## horseshoe(df=3) on class="b" for the pooled fixed-effect slopes
## (RegTime_s, MeanIndex1_s, DeltaIndex1_s[, log_abund_s]) -- no resp=
## needed here (unlike Step 2's per-taxon multivariate SEMs) since each
## of these is a single-equation model, matching VVH's pooled-horseshoe
## precedent (06_pooled_SEMs_horseshoe.R).
#############################################################

library(here)
library(dplyr)
library(brms)
library(loo)
library(tibble)

set.seed(1212)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# ---- DATA (identical to Stage 1) -------------------------------------------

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

cat("=== Taxa included in pooled model ===\n", paste(names(data_rec), collapse=", "), "\n")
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

out_dir  <- here("Output/Rarefied/Step3_results")
ckpt_dir <- here("Output/Rarefied/Step3_results/checkpoints")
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
## POOLED ABUNDANCE MODEL, horseshoe priors
#############################################################

fit_pooled_abund_hs <- checkpoint(ckpt_path("S4", "abund"), {
  gc()
  brm(
    bf(abundance ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s +
         (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s || group),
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
})

cat("\n=== Pooled ABUNDANCE model (horseshoe) convergence ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_abund_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_abund_hs), na.rm = TRUE), "\n")
n_treedepth_a <- sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_a, "\n")

#############################################################
## POOLED RICHNESS MODEL, horseshoe priors -- skew_normal, sigma AND
## alpha both group-varying (see Stage 1 header for rationale)
#############################################################

fit_pooled_rich_hs <- checkpoint(ckpt_path("S4", "rich"), {
  gc()
  brm(
    bf(rr_rich_mn ~ RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s +
         (1 + RegTime_s + MeanIndex1_s + DeltaIndex1_s + log_abund_s || group),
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
})

cat("\n=== Pooled RICHNESS model (horseshoe) convergence ===\n")
cat("Rhat max:", max(brms::rhat(fit_pooled_rich_hs), na.rm = TRUE), "\n")
cat("Divergences:", sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "divergent__"]), "\n")
cat("Min neff ratio:", min(neff_ratio(fit_pooled_rich_hs), na.rm = TRUE), "\n")
n_treedepth_r <- sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "treedepth__"] >= 12)
cat("N iterations hitting max_treedepth=12:", n_treedepth_r, "\n")

# ---- SUMMARY -------------------------------------------------------------

stage4_summary <- tibble(
  model = c("abundance", "richness"),
  rhat_max = c(max(brms::rhat(fit_pooled_abund_hs), na.rm = TRUE), max(brms::rhat(fit_pooled_rich_hs), na.rm = TRUE)),
  divergences = c(sum(nuts_params(fit_pooled_abund_hs)$Value[nuts_params(fit_pooled_abund_hs)$Parameter == "divergent__"]),
                   sum(nuts_params(fit_pooled_rich_hs)$Value[nuts_params(fit_pooled_rich_hs)$Parameter == "divergent__"])),
  min_neff_ratio = c(min(neff_ratio(fit_pooled_abund_hs), na.rm = TRUE), min(neff_ratio(fit_pooled_rich_hs), na.rm = TRUE)),
  n_max_treedepth = c(n_treedepth_a, n_treedepth_r)
)
cat("\n\n=====================================================\n")
cat("STAGE 2 (pooled, horseshoe priors) COMPLETE -- convergence summary:\n")
print(as.data.frame(stage4_summary))
cat("=====================================================\n")
saveRDS(stage4_summary, file.path(out_dir, "Stage2_convergence_summary.rds"))
