#############################################################
## S3_03_outputs.R
## SI rarefied richness: standardized coefficients and Bayesian R2 (assemblage-specific and pooled)
##
## Input : fits from the S3_01 and S3_02 scripts, plot-level structural fits
## Output: Output/Rarefied/{std_ef_simp_hs, r2_simp_hs, pooled_std_ef_simp_hs, pooled_r2_simp_hs}.csv
##
## Same standardization as 08_outputs_figures_tables.R (Nakagawa, Johnson &
## Schielzeth 2017), pd > 0.95 support, 5-class arrow thickness.
## Paths are relative to the project root via here().
#############################################################
#############################################################
## 1. ASSEMBLAGE-SPECIFIC SEMs
#############################################################

taxa_names <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "fbirds",
                "gmmls", "llart", "moths", "sdlngs")

hs_fits_simp <- map(taxa_names, ~ readRDS(here("Output/Rarefied/Models", paste0("fit_simp_sem_hs_rare_", .x, ".rds")))) %>% set_names(taxa_names)

dist_var_negbinomial <- function(fit, resp_name) {
  epred      <- posterior_epred(fit, resp = resp_name)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  shape_col <- paste0("shape_", resp_name)
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found for ", resp_name)
  theta <- draws[[shape_col]]
  log(1 + 1 / mu_by_draw + 1 / theta)
}

get_family_type <- function(fit, resp_name) fit$formula$forms[[resp_name]]$family$family

resp_data_col <- function(resp_name) {
  switch(resp_name, rrrichmn = "rr_rich_mn", resp_name)
}

standardize_path <- function(fit, resp_name, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", resp_name, "_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]
  fam <- get_family_type(fit, resp_name)

  if (fam %in% c("gaussian", "skew_normal")) {
    beta_std <- beta / stats::sd(fit$data[[resp_data_col(resp_name)]])
  } else if (fam == "negbinomial") {
    epred    <- posterior_epred(fit, resp = resp_name)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- dist_var_negbinomial(fit, resp_name)
    beta_std <- beta / sqrt(var_eta + var_dist)
  } else {
    stop("family not handled: ", fam, " for ", resp_name)
  }

  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", resp_name, "_", predictor_name)
  }

  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = paste0(resp_name, "_", predictor_name),
         beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd,
         family = fam)
}

check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf(
      "SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI) -- this is not a valid posterior result.",
      n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
  if (nrow(df) < min_n_for_fraction_check) {
    message(sprintf(
      "pd sanity check: zero-width CI check passed (0 flagged). Skipping the %%-extreme threshold check -- only %d rows (%.1f%% pd-extreme).",
      nrow(df), 100 * frac_extreme))
    return(invisible(df))
  }
  if (frac_extreme > extreme_threshold) {
    stop(sprintf(
      "SANITY CHECK FAILED: %.1f%% of rows have pd exactly 0 or 1 (%d/%d) -- implausibly high, investigate before trusting this table.",
      100 * frac_extreme, sum(df$pd %in% c(0, 1)), nrow(df)))
  }
  message(sprintf("pd sanity check passed: %.1f%% pd-extreme rows, 0 zero-width CIs.", 100 * frac_extreme))
  invisible(df)
}

extract_all_paths <- function(fit, resp_name) {
  draws      <- as_draws_df(fit)
  b_cols     <- grep(paste0("^b_", resp_name, "_"), names(draws), value = TRUE)
  predictors <- gsub(paste0("^b_", resp_name, "_"), "", b_cols)
  predictors <- setdiff(predictors, "Intercept")
  map_dfr(predictors, ~ standardize_path(fit, resp_name, .x))
}

add_thickness <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9),
    significant = pd > 0.95,
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

build_table <- function(fits, label) {
  map_dfr(names(fits), function(taxon) {
    fit <- fits[[taxon]]
    bind_rows(
      extract_all_paths(fit, "abundance")   %>% mutate(taxon = taxon, equation = "abundance"),
      extract_all_paths(fit, "rrrichmn")    %>% mutate(taxon = taxon, equation = "richness"),
      extract_all_paths(fit, "MeanIndex1")  %>% mutate(taxon = taxon, equation = "PCA_mean"),
      extract_all_paths(fit, "DeltaIndex1") %>% mutate(taxon = taxon, equation = "PCA_delta")
    )
  }) %>% add_thickness() %>% mutate(prior = label)
}

simp_std_effects <- build_table(hs_fits_simp, "horseshoe")
check_pd_sanity(simp_std_effects)
write.csv(simp_std_effects, here("Output/Rarefied/std_ef_simp_hs.csv"), row.names = FALSE)

extract_bayes_r2 <- function(fit, taxon_name) {
  r2_abund <- bayes_R2(fit, resp = "abundance")
  r2_rich  <- bayes_R2(fit, resp = "rrrichmn")
  tibble(taxon = taxon_name, equation = c("abundance", "richness"),
         R2 = c(r2_abund[1, "Estimate"], r2_rich[1, "Estimate"]),
         R2_lower = c(r2_abund[1, "Q2.5"], r2_rich[1, "Q2.5"]),
         R2_upper = c(r2_abund[1, "Q97.5"], r2_rich[1, "Q97.5"]))
}

simp_r2 <- map_dfr(names(hs_fits_simp), ~ extract_bayes_r2(hs_fits_simp[[.x]], .x)) %>% mutate(prior = "horseshoe")
write.csv(simp_r2, here("Output/Rarefied/r2_simp_hs.csv"), row.names = FALSE)
simp_r2

#############################################################
## 2. POOLED MODELS
#############################################################

fit_simp_abund_hs <- readRDS(here("Output/Rarefied/Models/fit_pooled_simp_hs_rare_abund.rds"))
fit_simp_rich_hs  <- readRDS(here("Output/Rarefied/Models/fit_pooled_simp_hs_rare_rich.rds"))
fit_mean_plotlevel_hs <- readRDS(here("Output/Models/Simp models raw rich - REC/Pooled/fit_mean_plotlevel_hs_rec.rds"))
fit_delta_plotlevel_hs <- readRDS(here("Output/Models/Simp models raw rich - REC/Pooled/fit_delta_plotlevel_hs_rec.rds"))

dist_var_negbinomial_pooled <- function(fit) {
  epred      <- posterior_epred(fit)
  mu_by_draw <- rowMeans(epred)
  draws     <- as_draws_df(fit)
  shape_col <- "b_shape_Intercept"
  if (!shape_col %in% names(draws)) stop("shape parameter '", shape_col, "' not found -- check names(draws)")
  theta <- exp(draws[[shape_col]])
  log(1 + 1 / mu_by_draw + 1 / theta)
}

standardize_path_pooled <- function(fit, predictor_name) {
  draws    <- as_draws_df(fit)
  beta_col <- paste0("b_", predictor_name)
  if (!beta_col %in% names(draws)) return(NULL)
  beta <- draws[[beta_col]]

  fam      <- fit$family$family
  resp_col <- as.character(fit$formula$formula[[2]])

  if (fam %in% c("gaussian", "skew_normal")) {
    beta_std <- beta / stats::sd(fit$data[[resp_col]])
  } else if (fam == "negbinomial") {
    epred    <- posterior_epred(fit)
    var_eta  <- apply(log(epred), 1, stats::var)
    var_dist <- dist_var_negbinomial_pooled(fit)
    beta_std <- beta / sqrt(var_eta + var_dist)
  } else {
    stop("family not handled: ", fam)
  }

  if (length(unique(round(beta_std, 12))) == 1) {
    stop("beta_std collapsed to a constant for ", predictor_name)
  }

  b_med <- stats::median(beta_std)
  b_lo  <- stats::quantile(beta_std, 0.025)
  b_hi  <- stats::quantile(beta_std, 0.975)
  b_pd  <- max(mean(beta_std > 0), mean(beta_std < 0))

  tibble(param = predictor_name, beta_std = b_med, beta_std_lo = b_lo, beta_std_hi = b_hi, pd = b_pd)
}

check_pd_sanity <- function(df, extreme_threshold = 0.30, min_n_for_fraction_check = 20) {
  n_zero_width <- sum(df$beta_std_lo == df$beta_std_hi)
  if (n_zero_width > 0) {
    stop(sprintf(
      "SANITY CHECK FAILED: %d/%d rows have beta_std_lo == beta_std_hi exactly (zero-width CI) -- this is not a valid posterior result.",
      n_zero_width, nrow(df)))
  }
  frac_extreme <- mean(df$pd %in% c(0, 1))
  if (nrow(df) < min_n_for_fraction_check) {
    message(sprintf(
      "pd sanity check: zero-width CI check passed (0 flagged). Skipping the %%-extreme threshold check -- only %d rows (%.1f%% pd-extreme).",
      nrow(df), 100 * frac_extreme))
    return(invisible(df))
  }
  if (frac_extreme > extreme_threshold) {
    stop(sprintf(
      "SANITY CHECK FAILED: %.1f%% of rows have pd exactly 0 or 1 (%d/%d) -- implausibly high, investigate before trusting this table.",
      100 * frac_extreme, sum(df$pd %in% c(0, 1)), nrow(df)))
  }
  message(sprintf("pd sanity check passed: %.1f%% pd-extreme rows, 0 zero-width CIs.", 100 * frac_extreme))
  invisible(df)
}

extract_all_paths_pooled <- function(fit) {
  draws      <- as_draws_df(fit)
  all_b      <- grep("^b_", names(draws), value = TRUE)
  predictors <- setdiff(all_b, "b_Intercept")
  predictors <- predictors[!grepl("^b_(shape|sigma|alpha)_", predictors)]
  predictors <- gsub("^b_", "", predictors)
  if (length(predictors) == 0) {
    stop("No structural fixed-effect predictors found for this pooled fit -- check variables(fit) for a naming-convention mismatch.")
  }
  map_dfr(predictors, ~ standardize_path_pooled(fit, .x))
}

add_thickness <- function(df) {
  df %>% mutate(
    thickness_mm = case_when(pd < 0.75 ~ 0.1, pd < 0.90 ~ 0.3, pd < 0.95 ~ 0.5, pd < 0.99 ~ 0.7, TRUE ~ 0.9),
    significant = pd > 0.95,
    crosses_null = beta_std_lo < 0 & beta_std_hi > 0
  )
}

simp_std_effects <- bind_rows(
  extract_all_paths_pooled(fit_simp_abund_hs) %>% mutate(model = "horseshoe", equation = "abundance"),
  extract_all_paths_pooled(fit_simp_rich_hs)  %>% mutate(model = "horseshoe", equation = "richness"),
  standardize_path_pooled(fit_mean_plotlevel_hs, "logRegTime_s") %>% mutate(model = "horseshoe", equation = "PCA_mean"),
  standardize_path_pooled(fit_delta_plotlevel_hs, "RegTime_s") %>% mutate(model = "horseshoe", equation = "PCA_delta")
) %>% add_thickness() %>%
  mutate(source = if_else(equation %in% c("PCA_mean", "PCA_delta"),
                          "plot-level fit (n = 45), not the pooled fit (pseudo-replication)",
                          "pooled fit"))

check_pd_sanity(simp_std_effects)
write.csv(simp_std_effects, here("Output/Rarefied/pooled_std_ef_simp_hs.csv"), row.names = FALSE)
print(as.data.frame(simp_std_effects))

extract_bayes_r2_pooled <- function(fit_abund, fit_rich, model_name) {
  r2_abund <- bayes_R2(fit_abund)
  r2_rich  <- bayes_R2(fit_rich)
  tibble(model = model_name, equation = c("abundance", "richness"),
         R2 = c(r2_abund[1,"Estimate"], r2_rich[1,"Estimate"]),
         R2_lower = c(r2_abund[1,"Q2.5"], r2_rich[1,"Q2.5"]),
         R2_upper = c(r2_abund[1,"Q97.5"], r2_rich[1,"Q97.5"]))
}

simp_r2 <- extract_bayes_r2_pooled(fit_simp_abund_hs, fit_simp_rich_hs, "horseshoe")
write.csv(simp_r2, here("Output/Rarefied/pooled_r2_simp_hs.csv"), row.names = FALSE)
print(as.data.frame(simp_r2))
