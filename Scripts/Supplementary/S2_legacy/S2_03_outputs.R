#############################################################
## S2_03_outputs.R
## SI land-use legacy: comparison with the main models, figure, diagnostics, LOO, R2, Table S4 and the robustness supplementary data file
##
## Input : fits from S2_01, S2_02, 06 and 07; Output/FullModel/full_vs_main_std_coefficients.csv (from S1_03)
## Output: Output/Legacy/*.csv, Output/Legacy/FigureS_legacy_sensitivity.{svg,png},
##         Output/SupplementaryTable_Legacy.docx, Output/SupplementaryData_RobustnessModels.xlsx
## Paths are relative to the project root via here().
#############################################################
#############################################################
## SETUP: paths, taxa and standardization helpers
#############################################################

out_dir <- here("Output", "Legacy")
fit_dir <- file.path(out_dir, "fits")

prim_dir  <- here("Output", "Models", "Simp models raw rich - REC")
prim_pool <- file.path(prim_dir, "Pooled", "fit_pooled_sem_hs_rec_simp.rds")

taxa <- tibble(
  data_name = c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
                "f_birds","g_birds","g_mmls","sdlngs","trmt"),
  file_name = c("ants","bats","bees","dbtl","sbtl","frogs","llart","moths",
                "fbirds","gbirds","gmmls","sdlngs","trmt")
)

# ---- standardized coefficients (same logic as 08_outputs_figures_tables.R) ----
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


#############################################################
## 1. STANDARDIZED COEFFICIENTS, SUPPORT CHANGES, FIGURE, DIAGNOSTICS, LOO
#############################################################

cache <- file.path(out_dir, "std_all_long.csv")
pool_leg_file <- file.path(fit_dir, "fit_pooled_sem_hs_rec_simp_legacy.rds")

# ---------------------------------------------------------------------------
# 1. Standardized coefficients: primary (saved fits) vs legacy-adjusted
# ---------------------------------------------------------------------------
std_fit <- function(fit, community, version, pooled = FALSE) {
  bind_rows(
    extract_all_paths(fit, "abundance",   pooled),
    extract_all_paths(fit, "rawrich",     pooled),
    extract_all_paths(fit, "MeanIndex1",  pooled),
    extract_all_paths(fit, "DeltaIndex1", pooled)) %>%
    mutate(community = community, version = version)
}

res <- list()
for (i in seq_len(nrow(taxa))) {
  fn <- taxa$file_name[i]; message("std: ", fn)
  prim <- readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds")))
  leg  <- readRDS(file.path(fit_dir, paste0("fit_simp_sem_hs_rec_", fn, "_legacy.rds")))
  res[[paste0(fn, "p")]] <- std_fit(prim, fn, "primary")
  res[[paste0(fn, "l")]] <- std_fit(leg,  fn, "legacy")
}
if (file.exists(pool_leg_file)) {
  res$pp <- std_fit(readRDS(prim_pool), "POOLED", "primary", TRUE)
  res$pl <- std_fit(readRDS(pool_leg_file), "POOLED", "legacy", TRUE)
}
s0 <- readRDS(file.path(fit_dir, "fit_struct_nolegacy_hs.rds"))
s1 <- readRDS(file.path(out_dir, "fit_struct_legacy.rds"))
res$s0 <- std_fit(s0, "PLOT-LEVEL (45 plots)", "primary")
res$s1 <- std_fit(s1, "PLOT-LEVEL (45 plots)", "legacy")
std_all <- bind_rows(res) %>%
  mutate(path = path_label(param),
         source = case_when(
           community == "PLOT-LEVEL (45 plots)" ~ "45-plot structural (primary for structure)",
           path %in% c("time -> amount", "time -> heterogeneity", "legacy -> amount",
                       "legacy -> heterogeneity") ~ "structural eq. inside SEM (secondary)",
           TRUE ~ "SEM"))
stopifnot(!anyNA(std_all$path))
write.csv(std_all, cache, row.names = FALSE)
std_all <- read.csv(cache)

# ---------------------------------------------------------------------------
# 2. Side-by-side table + support status (support = pd > 0.95, no ROPE)
# ---------------------------------------------------------------------------
wide <- std_all %>%
  select(community, path, source, version, beta_std, lo, hi, pd) %>%
  pivot_wider(names_from = version, values_from = c(beta_std, lo, hi, pd)) %>%
  mutate(
    support_primary = pd_primary > 0.95,
    support_legacy  = pd_legacy  > 0.95,
    status = case_when(
      is.na(pd_primary)                    ~ "new path (legacy)",
      support_primary &  support_legacy    ~ "supported in both",
      !support_primary & !support_legacy   ~ "unsupported in both",
      support_primary & !support_legacy    ~ "lost",
      !support_primary & support_legacy    ~ "gained"),
    sign_flip = !is.na(beta_std_primary) & sign(beta_std_primary) != sign(beta_std_legacy),
    delta_beta = beta_std_legacy - beta_std_primary)
write.csv(wide, file.path(out_dir, "legacy_vs_primary_std_coefficients.csv"), row.names = FALSE)

shared <- wide %>% filter(!is.na(pd_primary),
                          source != "structural eq. inside SEM (secondary)")
status_by_path <- shared %>% count(path, status) %>%
  pivot_wider(names_from = status, values_from = n, values_fill = 0)
status_total <- shared %>% count(status)
write.csv(status_by_path, file.path(out_dir, "support_change_by_path.csv"), row.names = FALSE)
write.csv(status_total,   file.path(out_dir, "support_change_summary.csv"), row.names = FALSE)
write.csv(shared %>% filter(status %in% c("lost", "gained") | sign_flip) %>%
            select(community, path, beta_std_primary, pd_primary, beta_std_legacy, pd_legacy, status, sign_flip),
          file.path(out_dir, "support_changes_detail.csv"), row.names = FALSE)
print(status_total); print(status_by_path, n = Inf)

# new legacy paths
leg_paths <- wide %>% filter(grepl("^legacy", path)) %>%
  select(community, path, source, beta_std_legacy, lo_legacy, hi_legacy, pd_legacy)
write.csv(leg_paths, file.path(out_dir, "legacy_paths.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Reportable legacy -> amount / heterogeneity (45-plot structural fit)
# ---------------------------------------------------------------------------
s1 <- readRDS(file.path(out_dir, "fit_struct_legacy.rds"))
dr <- as_draws_df(s1)
raw_leg <- map_dfr(c("MeanIndex1", "DeltaIndex1"), function(r) {
  b <- dr[[paste0("b_", r, "_scaleLegacy01")]]
  tibble(path = paste("legacy ->", ifelse(r == "MeanIndex1", "amount", "heterogeneity")),
         coef_per_SD_legacy = median(b), lo = quantile(b, .025), hi = quantile(b, .975),
         pd = max(mean(b > 0), mean(b < 0)),
         coef_pasture_minus_cacao = median(b) / sd(s1$data$Legacy01),
         lo_pc = quantile(b, .025) / sd(s1$data$Legacy01),
         hi_pc = quantile(b, .975) / sd(s1$data$Legacy01))
}) %>% left_join(std_all %>% filter(community == "PLOT-LEVEL (45 plots)", version == "legacy") %>%
                   select(path, beta_std, beta_std_lo = lo, beta_std_hi = hi), by = "path")
write.csv(raw_leg, file.path(out_dir, "legacy_structural_paths_45plots.csv"), row.names = FALSE)
print(raw_leg)

# ---------------------------------------------------------------------------
# 4. Figure: primary vs legacy-adjusted standardized coefficients
# ---------------------------------------------------------------------------
theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(axis.line = element_line(linewidth = 0.4, colour = "black"),
          axis.ticks = element_line(linewidth = 0.4, colour = "black"),
          axis.text = element_text(colour = "black", size = base_size - 1),
          axis.title = element_text(colour = "black", size = base_size),
          panel.grid = element_blank(),
          plot.title = element_text(size = base_size, face = "plain", hjust = 0),
          legend.position = "right", plot.margin = margin(5, 8, 5, 5))
}
fig_dat <- shared %>%
  mutate(status = factor(status, c("supported in both", "unsupported in both", "lost", "gained")),
         pooled = community == "POOLED")
status_cols <- c("supported in both" = "#390099", "unsupported in both" = "grey65",
                 "lost" = "#FF5400", "gained" = "#FFBD00")
p <- ggplot(fig_dat, aes(beta_std_primary, beta_std_legacy)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(aes(colour = status, shape = path), size = 2.4, alpha = 0.85) +
  scale_colour_manual(values = status_cols, name = "Support (pd > 0.95)") +
  scale_shape_manual(values = c(16, 17, 15, 18, 3, 4, 8, 1, 2, 0)[seq_along(unique(fig_dat$path))], name = "Path") +
  coord_equal() +
  labs(x = "Standardized coefficient, primary model",
       y = "Standardized coefficient, legacy-adjusted model") +
  theme_pub()
ggsave(file.path(out_dir, "FigureS_legacy_sensitivity.svg"), p, width = 7.5, height = 5.5, units = "in")
ggsave(file.path(out_dir, "FigureS_legacy_sensitivity.png"), p, width = 7.5, height = 5.5, units = "in", dpi = 300)

# ---------------------------------------------------------------------------
# 5. Diagnostics for every new fit
# ---------------------------------------------------------------------------
new_files <- c(file.path(fit_dir, paste0("fit_simp_sem_hs_rec_", taxa$file_name, "_legacy.rds")),
               file.path(fit_dir, "fit_struct_nolegacy_hs.rds"),
               file.path(out_dir, "fit_struct_legacy.rds"), pool_leg_file)
new_files <- new_files[file.exists(new_files)]
diag_tab <- map_dfr(new_files, function(f) {
  fit <- readRDS(f)
  fit_diagnostics(fit, sub("\\.rds$", "", basename(f)), max_td = 12)
})
write.csv(diag_tab, file.path(out_dir, "diagnostics_new_fits.csv"), row.names = FALSE)
print(diag_tab, n = Inf)

# ---------------------------------------------------------------------------
# 6. LOO: primary vs legacy (joint over all four response equations).
#    abundance equations separately). |elpd_diff| > 2 * se_diff => decisive.
#    Plain PSIS-LOO first; moment matching only if Pareto-k > 0.7 appears.
# ---------------------------------------------------------------------------
safe_loo <- function(fit, ...) {
  l <- loo(fit, ...)
  if (any(l$diagnostics$pareto_k > 0.7)) {
    l2 <- tryCatch(loo(fit, ..., moment_match = TRUE), error = function(e) NULL)
    if (!is.null(l2)) l <- l2 else attr(l, "mm_failed") <- TRUE
  }
  l
}
loo_one <- function(prim, leg, label) {
  lp <- safe_loo(prim)
  ll <- safe_loo(leg)
  cmp <- loo_compare(lp, ll)
  # elpd_diff of legacy relative to primary (positive = legacy better)
  d <- ll$estimates["elpd_loo", "Estimate"] - lp$estimates["elpd_loo", "Estimate"]
  se <- cmp[2, "se_diff"]
  tibble(model = label,
         elpd_primary = lp$estimates["elpd_loo", "Estimate"],
         elpd_legacy  = ll$estimates["elpd_loo", "Estimate"],
         elpd_diff_legacy_minus_primary = d, se_diff = se,
         decisive = abs(d) > 2 * se,
         n_k_gt_0.7_primary = sum(lp$diagnostics$pareto_k > 0.7),
         n_k_gt_0.7_legacy  = sum(ll$diagnostics$pareto_k > 0.7))
}
loo_tab <- map_dfr(seq_len(nrow(taxa)), function(i) {
  fn <- taxa$file_name[i]; message("loo: ", fn)
  loo_one(readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds"))),
          readRDS(file.path(fit_dir, paste0("fit_simp_sem_hs_rec_", fn, "_legacy.rds"))), fn)
})
if (file.exists(pool_leg_file)) {
  loo_tab <- bind_rows(loo_tab, loo_one(readRDS(prim_pool), readRDS(pool_leg_file), "POOLED"))
}
write.csv(loo_tab, file.path(out_dir, "loo_primary_vs_legacy.csv"), row.names = FALSE)
print(loo_tab, n = Inf)


#############################################################
## 2. BAYESIAN R2, main vs legacy-adjusted
#############################################################

r2_row <- function(fit, resp, label, model, equation) {
  r <- bayes_R2(fit, resp = resp)
  tibble(model = model, version = label, equation = equation,
         R2 = r[1, "Estimate"], R2_lower = r[1, "Q2.5"], R2_upper = r[1, "Q97.5"])
}
r2_fit <- function(fit, model, version, struct = FALSE) {
  out <- bind_rows(r2_row(fit, "abundance", version, model, "abundance"),
                   r2_row(fit, "rawrich",   version, model, "richness"))
  if (struct) out <- bind_rows(out,
    r2_row(fit, "MeanIndex1",  version, model, "MeanIndex1 (amount)"),
    r2_row(fit, "DeltaIndex1", version, model, "DeltaIndex1 (heterogeneity)"))
  out
}

res <- list()
for (fn in taxa$file_name) {
  message("R2: ", fn)
  res[[paste0(fn, "p")]] <- r2_fit(readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds"))),
                                   fn, "primary", struct = fn == "ants")
  res[[paste0(fn, "l")]] <- r2_fit(readRDS(file.path(fit_dir, paste0("fit_simp_sem_hs_rec_", fn, "_legacy.rds"))),
                                   fn, "legacy", struct = fn == "ants")
}
res$pp <- r2_fit(readRDS(prim_pool), "POOLED", "primary")
res$pl <- r2_fit(readRDS(file.path(fit_dir, "fit_pooled_sem_hs_rec_simp_legacy.rds")), "POOLED", "legacy")

r2_long <- bind_rows(res)
write.csv(r2_long, file.path(out_dir, "r2_primary_and_legacy_long.csv"), row.names = FALSE)
r2_wide <- r2_long %>%
  pivot_wider(names_from = version, values_from = c(R2, R2_lower, R2_upper)) %>%
  mutate(delta_R2 = R2_legacy - R2_primary)
write.csv(r2_wide, file.path(out_dir, "r2_primary_vs_legacy.csv"), row.names = FALSE)
print(r2_wide, n = Inf)


#############################################################
## 3. TABLE S4 — legacy
#############################################################

# --- Table S4: legacy


wide   <- read.csv(file.path(here("Output", "Legacy"), "legacy_vs_primary_std_coefficients.csv"))
r2_csv <- read.csv(file.path(here("Output", "Legacy"), "r2_primary_vs_legacy.csv"))

s0 <- readRDS(file.path(here("Output", "Legacy"), "fits", "fit_struct_nolegacy_hs.rds"))   # main structure
s1 <- readRDS(file.path(here("Output", "Legacy"), "fit_struct_legacy.rds"))        # + legacy
pool_leg_file <- file.path(here("Output", "Legacy"), "fits", "fit_pooled_sem_hs_rec_simp_legacy.rds")

fmt_ci <- function(e, lo, hi) sprintf("%.2f [%.2f, %.2f]", e, lo, hi)

# ---- 1. Paths shown, in order -------------------------------------------------
path_order <- tribble(
  ~equation,       ~path,                        ~Predictor,
  "Amount",        "time -> amount",             "Time",
  "Amount",        "legacy -> amount",           "Legacy",
  "Heterogeneity", "time -> heterogeneity",      "Time",
  "Heterogeneity", "legacy -> heterogeneity",    "Legacy",
  "Abundance",     "amount -> abundance",        "Amount of structure",
  "Abundance",     "legacy -> abundance",        "Legacy",
  "Richness",      "time -> richness",           "Time",
  "Richness",      "heterogeneity -> richness",  "Structural heterogeneity",
  "Richness",      "abundance -> richness",      "Abundance",
  "Richness",      "legacy -> richness",         "Legacy"
)

# ---- 2. Standardized coefficients (from section 1 above) -------------------------
coefs <- wide %>%
  filter(community == "PLOT-LEVEL (45 plots)" |
           (community == "POOLED" & source == "SEM")) %>%
  select(path, beta_std_primary, lo_primary, hi_primary, pd_primary,
         beta_std_legacy, lo_legacy, hi_legacy, pd_legacy)
stopifnot(!any(duplicated(coefs$path)),
          all(path_order$path %in% coefs$path))

# ---- 3. Community-level summary (13 per-community SEMs) -----------------------
comm <- wide %>%
  filter(community %in% c("ants","bats","bees","dbtl","sbtl","frogs","llart","moths",
                          "fbirds","gbirds","gmmls","sdlngs","trmt"), source == "SEM") %>%
  group_by(path) %>%
  summarise(n             = n(),
            unchanged     = sum(status %in% c("supported in both", "unsupported in both")),
            leg_supported = sum(pd_legacy > 0.95, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(comm_txt = if_else(grepl("^legacy", path),
                            paste0(leg_supported, "/", n, " supported"),
                            paste0(unchanged, "/", n, " unchanged")))

# ---- 4. Bayesian R2 -------------------------------------------------------------
r2_one <- function(fit, resp) {
  r <- bayes_R2(fit, resp = resp)
  fmt_ci(r[1, "Estimate"], r[1, "Q2.5"], r[1, "Q97.5"])
}

s0 <- readRDS(file.path(here("Output", "Legacy"), "fits", "fit_struct_nolegacy_hs.rds"))   
s1 <- readRDS(file.path(here("Output", "Legacy"), "fit_struct_legacy.rds"))        

r2 <- bind_rows(
  tibble(equation = c("Amount", "Heterogeneity"),
         R2_main  = c(r2_one(s0, "MeanIndex1"), r2_one(s0, "DeltaIndex1")),
         R2_leg   = c(r2_one(s1, "MeanIndex1"), r2_one(s1, "DeltaIndex1"))),
  r2_csv %>%
    filter(model == "POOLED") %>%
    transmute(equation = dplyr::recode(equation, abundance = "Abundance", richness = "Richness"),
              R2_main  = fmt_ci(R2_primary, R2_lower_primary, R2_upper_primary),
              R2_leg   = fmt_ci(R2_legacy,  R2_lower_legacy,  R2_upper_legacy))
)

# ---- 5. LOO per response (cached; pooled fits are large) ----------------------
safe_loo <- function(fit, ...) {
  l <- loo(fit, ...)
  if (any(l$diagnostics$pareto_k > 0.7)) {
    l2 <- tryCatch(loo(fit, ..., moment_match = TRUE), error = function(e) NULL)
    if (!is.null(l2)) l <- l2
  }
  l
}
loo_resp <- function(f0, f1, resp, equation) {
  l0  <- safe_loo(f0, resp = resp)
  l1  <- safe_loo(f1, resp = resp)
  cmp <- loo_compare(l0, l1)
  tibble(equation   = equation,
         elpd_diff  = l1$estimates["elpd_loo", "Estimate"] - l0$estimates["elpd_loo", "Estimate"],
         se_diff    = cmp[2, "se_diff"],
         k_bad_main = sum(l0$diagnostics$pareto_k > 0.7),
         k_bad_leg  = sum(l1$diagnostics$pareto_k > 0.7))
}

loo_cache <- file.path(here("Output", "Legacy"), "loo_per_response.csv")
p0 <- readRDS(prim_pool); p1 <- readRDS(pool_leg_file)
loo_tab <- bind_rows(
  loo_resp(s0, s1, "MeanIndex1",  "Amount"),
  loo_resp(s0, s1, "DeltaIndex1", "Heterogeneity"),
  loo_resp(p0, p1, "abundance",   "Abundance"),
  loo_resp(p0, p1, "rawrich",     "Richness"))
write.csv(loo_tab, loo_cache, row.names = FALSE)
rm(p0, p1); gc()
loo_tab <- read.csv(loo_cache)
print(loo_tab)   # check k_bad_* columns: report them in the note if > 0

# ---- 6. Assemble ----------------------------------------------------------------
tab <- path_order %>%
  left_join(coefs, by = "path") %>%
  left_join(comm %>% select(path, comm_txt), by = "path") %>%
  left_join(r2, by = "equation") %>%
  left_join(loo_tab %>% transmute(equation, dloo = sprintf("%.1f (%.1f)", elpd_diff, se_diff)),
            by = "equation") %>%
  mutate(Response = dplyr::recode(equation,
                                  Amount        = "Amount of structure",
                                  Heterogeneity = "Structural heterogeneity"),
         b_main   = if_else(is.na(beta_std_primary), "–",
                            fmt_ci(beta_std_primary, lo_primary, hi_primary)),
         b_leg    = fmt_ci(beta_std_legacy, lo_legacy, hi_legacy),
         comm_txt = coalesce(comm_txt,
                             if_else(Response %in% c("Amount of structure", "Structural heterogeneity"),
                                     "n/a", "–"))) %>%
  select(Response, Predictor, b_main, pd_primary, b_leg, pd_legacy,
         comm_txt, R2_main, R2_leg, dloo)
stopifnot(!anyNA(tab$pd_legacy), !anyNA(tab$R2_main), !anyNA(tab$dloo))
print(tab, n = Inf, width = Inf)

# ---- 7. Word table ----------------------------------------------------------------
group_ends <- head(cumsum(rle(tab$Response)$lengths), -1)

ft <- flextable(tab) |>
  set_header_labels(Response = "Response", Predictor = "Predictor",
                    b_main = "β [95% CrI]", pd_primary = "pd",
                    b_leg  = "β [95% CrI]", pd_legacy  = "pd",
                    comm_txt = "Community models",
                    R2_main = "Main", R2_leg = "Legacy-adjusted",
                    dloo = "Δelpd (SE)") |>
  add_header_row(values = c("", "", "Main model", "Legacy-adjusted model", "",
                            "Bayesian R²", ""),
                 colwidths = c(1, 1, 2, 2, 1, 2, 1)) |>
  colformat_double(j = c("pd_primary", "pd_legacy"), digits = 3, na_str = "–") |>
  merge_v(j = "Response") |>
  bold(i = ~ !is.na(pd_primary) & pd_primary > 0.95, j = c("b_main", "pd_primary")) |>
  bold(i = ~ pd_legacy > 0.95, j = c("b_leg", "pd_legacy")) |>
  bold(part = "header") |>
  align(j = 3:10, align = "center", part = "all") |>
  valign(valign = "top", part = "body") |>
  hline(i = group_ends, border = fp_border(color = "grey60", width = 0.5)) |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 9, part = "all") |>
  fix_border_issues() |>
  autofit()
ft
save_as_docx(ft, path = here("Output/SupplementaryTable_Legacy.docx"))


#############################################################
## 4. SUPPLEMENTARY DATA — every model and path, main vs robustness models
#############################################################

# --- Supplementary Data: every model and path, main vs robustness models

leg_csv  <- here("Output", "Legacy",    "legacy_vs_primary_std_coefficients.csv")
full_csv <- here("Output", "FullModel", "full_vs_main_std_coefficients.csv")

model_lab <- c("PLOT-LEVEL (45 plots)" = "Forest structure (45 plots)",
               POOLED = "Pooled (all assemblages)",
               ants = "Ants", bats = "Bats", bees = "Bees", dbtl = "Dung beetles",
               fbirds = "Frugivorous birds", frogs = "Frogs",
               gbirds = "Ground-dwelling birds", gmmls = "Ground mammals",
               llart = "Leaf-litter arthropods", moths = "Moths",
               sbtl = "Saproxylic beetles", sdlngs = "Seedlings", trmt = "Termites")
var_lab <- c(amount = "Amount of structure", heterogeneity = "Structural heterogeneity",
             abundance = "Abundance", "abundance^2" = "Abundance²",
             richness = "Richness", time = "Time", legacy = "Legacy")
resp_order <- c("amount", "heterogeneity", "abundance", "richness")
pred_order <- c("time", "legacy", "amount", "heterogeneity", "abundance", "abundance^2")

fmt_ci <- function(e, lo, hi) sprintf("%.2f [%.2f, %.2f]", e, lo, hi)
fmt_pd <- function(p) if_else(is.na(p), "–", sprintf("%.3f", p))

make_long <- function(d, alt_label) {
  out <- d %>%
    mutate(pred = sub(" -> .*", "", path),
           resp = sub(".* -> ", "", path)) %>%
    arrange(match(community, names(model_lab)),
            match(resp, resp_order),
            match(pred, pred_order)) %>%
    transmute(Model     = unname(model_lab[community]),
              Response  = unname(var_lab[resp]),
              Predictor = unname(var_lab[pred]),
              b_main    = if_else(is.na(beta_std_main), "–",
                                  fmt_ci(beta_std_main, lo_main, hi_main)),
              pd_main   = fmt_pd(pd_main),
              b_alt     = fmt_ci(beta_std_alt, lo_alt, hi_alt),
              pd_alt    = fmt_pd(pd_alt),
              Status    = sub("^new path.*", "new path", status))
  stopifnot(!anyNA(out$Model), !anyNA(out$Response), !anyNA(out$Predictor))
  out %>%
    rename(`Main model: β [95% CrI]` = b_main,
           `Main model: pd`          = pd_main,
           !!paste0(alt_label, ": β [95% CrI]") := b_alt,
           !!paste0(alt_label, ": pd")          := pd_alt)
}

# legacy: abundance/richness paths from each SEM + structural paths from the 45-plot fit
leg_long <- read.csv(leg_csv) %>%
  filter(source == "SEM" | community == "PLOT-LEVEL (45 plots)") %>%
  rename_with(~ sub("_primary$", "_main", .x)) %>%
  rename_with(~ sub("_legacy$",  "_alt",  .x)) %>%
  make_long("Legacy-adjusted model")

# full model: abundance/richness paths (structural equations identical in both models)
full_long <- read.csv(full_csv) %>%
  rename_with(~ sub("_full$", "_alt", .x)) %>%
  make_long("Full model")

print(count(leg_long, Model))    # check: 15 models
print(count(full_long, Model))   # check: 14 models
print(count(full_long, Status))

readme <- tibble(
  Column = c("Model", "Response", "Predictor", "β [95% CrI]", "pd", "Status"),
  Description = c(
    "Pooled model across the 13 assemblages, one of the 13 assemblage-specific models, or (legacy sheet only) the structural model fitted to the 45 plots.",
    "Response variable of the equation.",
    "Predictor of the path.",
    "Standardized path coefficient (posterior median) with 95% credible interval. '–' means the path is not in the main model.",
    "Probability of direction. Paths with pd > 0.95 are considered supported.",
    "Supported in both / unsupported in both: conclusion unchanged. Lost / gained: supported in only one model. New path: path exists only in the robustness model."))

sheets <- list("README"                = readme,
               "Legacy-adjusted model" = leg_long,
               "Full model"            = full_long)

if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(sheets, here("Output/SupplementaryData_RobustnessModels.xlsx"))
} else {
  for (nm in names(sheets))
    write.csv(sheets[[nm]], paste0(here("Output/SupplementaryData_"), gsub(" ", "_", nm), ".csv"),
              row.names = FALSE, fileEncoding = "UTF-8")
}
