#############################################################
## LEGACY SENSITIVITY ANALYSIS -- shared setup
## Adds land-use legacy (cacao vs pasture) as a plot-level predictor
## to the hypothesis-specified simplified horseshoe SEMs (data_rec).
## Nothing in Output/Models is overwritten; all new objects live in
## Output/Legacy/ with a *_legacy suffix.
##
## Abundance spec: MATCHES THE SAVED PRIMARY FITS (08B / 12B):
##   scale(log(abundance + 1)) for 9 taxa, scale(abundance) for bees/sbtl,
##   linear + quadratic scale(abundance) for g_birds (ZI), log_abund_s in
##   the pooled model. Formulas are taken straight from the saved fits.
## Legacy coding: Legacy01 (0 = cacao, 1 = pasture) from Treatment2, as in
##   Fig. S1 (14B_Plots.R), entered as scale(Legacy01) like all other
##   predictors (horseshoe is scale-sensitive).
#############################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(brms); library(posterior); library(loo); library(here)
})

out_dir <- here("Output", "Legacy")
fit_dir <- file.path(out_dir, "fits")
dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)

prim_dir  <- here("Output", "Models", "Simp models raw rich - REC")
prim_pool <- file.path(prim_dir, "Pooled", "fit_pooled_sem_hs_rec_simp.rds")

# ---- seeds (recorded in Output/Legacy/seeds.csv) ----------------------------
master_seed <- 1212
taxa <- tibble(
  data_name = c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
                "f_birds","g_birds","g_mmls","sdlngs","trmt"),
  file_name = c("ants","bats","bees","dbtl","sbtl","frogs","llart","moths",
                "fbirds","gbirds","gmmls","sdlngs","trmt")
) %>% mutate(seed = master_seed + row_number())
seed_struct <- master_seed + 100
seed_pooled <- master_seed + 200

# ---- data (identical construction to 08B / 12B) -----------------------------
resp_data   <- readRDS(here("Data", "Processed", "resp_data.RDS"))
exp_data    <- read.csv(here("Data", "Processed", "pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data", "Processed", "pca_indexes_rec.csv"))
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

# ---- standardized coefficients (copied from 10B / 12B, logic unchanged) ----
dist_var_poisson <- function(fit, resp_name) {
  epred <- posterior_epred(fit, resp = resp_name)
  log(1 + 1 / rowMeans(epred))
}
dist_var_negbinomial <- function(fit, resp_name) {
  epred <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws <- as_draws_df(fit)
  shape_col <- paste0("shape_", resp_name)
  if (!shape_col %in% names(draws)) stop("shape parameter not found: ", shape_col)
  log(1 + 1 / mu_by_draw + 1 / draws[[shape_col]])
}
dist_var_negbinomial_pooled <- function(fit, resp_name) {
  epred <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws <- as_draws_df(fit)
  shape_col <- paste0("b_shape_", resp_name, "_Intercept")
  if (!shape_col %in% names(draws)) stop("shape parameter not found: ", shape_col)
  log(1 + 1 / mu_by_draw + 1 / exp(draws[[shape_col]]))
}
dist_var_zi_total <- function(fit, resp_name) {
  yrep <- posterior_predict(fit, resp = resp_name)
  apply(yrep, 1, function(x) stats::var(log(x + 1)))
}
get_family_type <- function(fit, resp_name) fit$formula$forms[[resp_name]]$family$family

standardize_path <- function(fit, resp_name, predictor_name, pooled = FALSE) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]
  fam  <- get_family_type(fit, resp_name)
  if (fam == "gaussian") {
    beta_std <- beta / stats::sd(fit$data[[resp_name]])
  } else if (fam %in% c("zero_inflated_poisson", "zero_inflated_negbinomial")) {
    beta_std <- beta / sqrt(dist_var_zi_total(fit, resp_name))
  } else {
    epred   <- posterior_epred(fit, resp = resp_name)
    var_eta <- apply(log(epred), 1, stats::var)
    var_dist <- switch(fam,
      "poisson"     = dist_var_poisson(fit, resp_name),
      "negbinomial" = if (pooled) dist_var_negbinomial_pooled(fit, resp_name)
                      else dist_var_negbinomial(fit, resp_name),
      stop("family not handled: ", fam))
    beta_std <- beta / sqrt(var_eta + var_dist)
  }
  if (length(unique(round(beta_std, 12))) == 1)
    stop("beta_std collapsed to a constant: ", resp_name, "_", predictor_name)
  # compute from the draw vector BEFORE building the tibble (inside tibble(),
  # `beta_std` would already refer to the scalar median column)
  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025, names = FALSE)
  b_hi  <- stats::quantile(beta_std, 0.975, names = FALSE)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))
  tibble(param = paste0(resp_name, "_", predictor_name),
         beta_std = b_med, lo = b_lo, hi = b_hi, pd = b_pd)
}
extract_all_paths <- function(fit, resp_name, pooled = FALSE) {
  draws  <- as_draws_df(fit)
  b_cols <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  preds  <- setdiff(gsub(paste0("^b_", resp_name, "_"), "", b_cols), "Intercept")
  map_dfr(preds, ~ standardize_path(fit, resp_name, .x, pooled))
}

# map brms coefficient names to a common path label
path_label <- function(param) {
  case_when(
    grepl("^abundance_.*Legacy", param)  ~ "legacy -> abundance",
    grepl("^rawrich_.*Legacy", param)    ~ "legacy -> richness",
    grepl("^MeanIndex1_.*Legacy", param)  ~ "legacy -> amount",
    grepl("^DeltaIndex1_.*Legacy", param) ~ "legacy -> heterogeneity",
    grepl("^abundance_(scaleMeanIndex1|MeanIndex1_s)", param) ~ "amount -> abundance",
    grepl("^rawrich_(scaleR_RegTime|RegTime_s)", param)       ~ "time -> richness",
    grepl("^rawrich_(scaleDeltaIndex1|DeltaIndex1_s)", param) ~ "heterogeneity -> richness",
    grepl("^rawrich_Iscaleabundance", param) ~ "abundance^2 -> richness",
    grepl("^rawrich_(scale(log)?abundance|log_abund_s)", param) ~ "abundance -> richness",
    grepl("^MeanIndex1_(scalelogR_RegTime|logRegTime_s)", param) ~ "time -> amount",
    grepl("^DeltaIndex1_(scaleR_RegTime|RegTime_s)", param)      ~ "time -> heterogeneity",
    TRUE ~ NA_character_)
}

# diagnostics: Rhat, ESS, divergences, treedepth saturation
fit_diagnostics <- function(fit, label, max_td = 12) {
  np <- nuts_params(fit)
  sm <- posterior::summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  tibble(model = label,
         max_rhat = max(sm$rhat, na.rm = TRUE),
         min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE),
         min_ess_tail = min(sm$ess_tail, na.rm = TRUE),
         divergences = sum(np$Value[np$Parameter == "divergent__"]),
         treedepth_hits = sum(np$Value[np$Parameter == "treedepth__"] >= max_td))
}

# ---- reproducibility record -------------------------------------------------
save_repro <- function() {
  write.csv(bind_rows(
    taxa %>% transmute(model = paste0("taxon_", file_name), seed),
    tibble(model = c("struct_legacy", "struct_nolegacy", "pooled_legacy"),
           seed  = c(seed_struct, seed_struct + 1, seed_pooled))),
    file.path(out_dir, "seeds.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
}
