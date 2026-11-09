library(brms)
library(posterior)
library(dplyr)
library(purrr)
library(flextable)
library(officer)

# --- Table S2:

# -------------------------------------------------------------
# 1. Helper: PER-PARAMETER Rhat/ESS from raw MCMC draws
#    (different from sampling-settings extraction used before)
# -------------------------------------------------------------
get_param_diagnostics <- function(fit) {
  draws <- as_draws_array(fit)
  summarise_draws(draws, "rhat", "ess_bulk", "ess_tail") %>%
    rename(raw_param = variable) %>%
    mutate(param = sub("^b_", "", raw_param)) %>%
    select(param, rhat, ess_bulk, ess_tail)
}

# -------------------------------------------------------------
# 2. Pooled model: join your existing beta/CrI/pd table with
#    freshly-extracted Rhat/ESS
# -------------------------------------------------------------
fit_simp_hs <- readRDS("Output/Models/Simp models raw rich - REC/Pooled/fit_pooled_sem_hs_rec_simp.rds")
pooled_diag  <- get_param_diagnostics(fit_simp_hs)

hs_pooled_simp <- read.csv("Output/pooled_std_ef_simp_hs_and_dfaut.csv") %>% filter(model == "simp_hs")
pooled_table <- hs_pooled_simp %>%
  left_join(pooled_diag, by = "param") %>%
  mutate(taxon = "Across communities")

# -------------------------------------------------------------
# 3. Taxon-specific models: same join, looped over 13 taxa
# -------------------------------------------------------------
simp_hs <- read.csv("Output/std_ef_simp_hs.csv")
simp_hs <- simp_hs %>% filter(taxon != "nocinsc")
taxa_names    <- unique(simp_hs$taxon)

taxon_diag <- map_dfr(taxa_names, function(tx) {
  fit <- readRDS(here::here("Output", "Models", "Simp models raw rich - REC",
                            paste0("fit_simp_sem_hs_rec_", tx, ".rds")))
  get_param_diagnostics(fit) %>% mutate(taxon = tx)
})

taxon_table <- simp_hs %>%
  left_join(taxon_diag, by = c("param", "taxon"))

# -------------------------------------------------------------
# 4. Combine — check column names against your actual tables
#    before trusting this step (see note below)
# -------------------------------------------------------------
full_table <- bind_rows(pooled_table, taxon_table)

names(full_table)  # <-- run this first and confirm beta_std / pd / CrI
#     columns actually appear before formatting

taxon_labels <- c(
  ants     = "Ants",     bats     = "Bats",     bees     = "Bees",
  dbtl     = "Dung beetles",   sbtl     = "Saproxylic beetles",
  frogs    = "Frogs",    fbirds   = "Frugivorous birds",
  gbirds   = "Ground-dwelling birds",   gmmls    = "Ground mammals",
  llart    = "Leaf-litter arthropods", moths    = "Moths",
  sdlngs   = "Seedlings", trmt     = "Termites",
  Pooled   = "Pooled"
)

response_labels <- c(
  "abundance" = "Abundance",
  "rawrich"   = "Richness",
  "MeanIndex1"  = "Amount",
  "DeltaIndex1" = "Heterogeneity"
)



path_lookup <- c(
  "abundance_MeanIndex1_s"         = "Amount \u2192 Abundance",
  "abundance_scaleMeanIndex1"      = "Amount \u2192 Abundance",
  "rawrich_RegTime_s"              = "Time \u2192 Richness",
  "rawrich_scaleR_RegTime"         = "Time \u2192 Richness",
  "rawrich_DeltaIndex1_s"          = "Heterogeneity \u2192 Richness",
  "rawrich_scaleDeltaIndex1"       = "Heterogeneity \u2192 Richness",
  "rawrich_log_abund_s"            = "Abundance \u2192 Richness",
  "rawrich_scalelogabundanceP1"    = "Abundance \u2192 Richness",
  "MeanIndex1_scalelogR_RegTime"   = "Time \u2192 Amount",
  "DeltaIndex1_scaleR_RegTime"     = "Time \u2192 Heterogeneity",
  "rawrich_scaleabundance"         = "Abundance \u2192 Richness",
  "rawrich_IscaleabundanceE2"      = "Abundance\u00b2 \u2192 Richness"
)

final_table <- full_table %>%
  mutate(
    Model = ifelse(taxon %in% names(taxon_labels), taxon_labels[taxon], taxon),
    Path  = ifelse(param %in% names(path_lookup),
                   path_lookup[param],
                   paste0("UNMAPPED: ", param))
  ) %>%
  transmute(
    Model, Path,
    Beta       = round(beta_std, 2),
    CrI        = paste0("[", round(beta_std_lo, 2), ", ", round(beta_std_hi, 2), "]"),
    `pd (%)`   = round(pd * 100, 1),
    Rhat       = round(rhat, 2),
    `Bulk-ESS` = round(ess_bulk, 0),
    `Tail-ESS` = round(ess_tail, 0)
  )

final_table %>% filter(grepl("UNMAPPED", Path)) %>% distinct(Path)
unique(final_table$Path)

# sanity check before exporting
sum(is.na(final_table$Rhat))  # should be 0 (or explain any that aren't)

ft2 <- flextable(final_table) %>%
  autofit() %>%
  theme_booktabs() %>%
  align(align = "center", part = "all") %>%
  align(j = c("Model", "Path"), align = "left", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header")
ft2
save_as_docx(ft2, path = "Output/SupplementaryTable.docx")

# --- Table S1:

lab <- c(vvh = "Vertical vegetation heterogeneity",
         cnh = "Canopy height",
         scl = "Sub-canopy light")

mk <- function(pca) {
  l <- unclass(pca$loadings)[, 1]
  tibble(code = sub(".*_", "", names(l)),   # "std_mean_vvh" -> "vvh"
         loading = as.numeric(l))
}

exp_data <- read.csv(file = "Data/Processed/exp_data.csv")
data_rec <- exp_data %>% filter(Treatment2 != "old-growth forest")

pca_data_rec <- data_rec %>%
  mutate(
    t_mean_vvh = exp(data_rec$mean_vvh),
    t_mean_scl = (data_rec$mean_scl)^3,
    std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    std_mean_cnh = scale(mean_cnh),
    
    t_delta_vvh = (data_rec$delta_vvh)^(1/3),
    t_delta_scl = exp(data_rec$delta_scl),
    t_delta_cnh = sqrt(delta_cnh),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    std_delta_cnh = scale(t_delta_cnh)
  )

pca_mean_rec <- principal(pca_data_rec[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")
pca_delta_rec <- principal(pca_data_rec[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

tab <- mk(pca_mean_rec) |>
  full_join(mk(pca_delta_rec), by = "code", suffix = c("_amount", "_het")) |>
  mutate(Variable = lab[code]) |>
  arrange(match(Variable, lab)) |>          # caption order: vvh, cnh, scl
  select(Variable, loading_amount, loading_het)

var_row <- tibble(
  Variable       = "Variance explained (%)",
  loading_amount = 100 * pca_mean_rec$Vaccounted[2, 1],
  loading_het    = 100 * pca_delta_rec$Vaccounted[2, 1]
)

tab_all <- bind_rows(tab, var_row)
print(tab_all)   # check: no NA, variance row = 63.5 and 42.3

# ---- 2. Word table ----
n <- nrow(tab_all)

ft1 <- flextable(tab_all) |>
  set_header_labels(
    Variable       = "",
    loading_amount = "Amount of structure (means)",
    loading_het    = "Structural heterogeneity (dispersion, δ)"
  ) |>
  colformat_double(j = c("loading_amount", "loading_het"), digits = 2) |>
  colformat_double(i = n, j = c("loading_amount", "loading_het"), digits = 1) |>
  align(j = 2:3, align = "center", part = "all") |>
  bold(part = "header") |>
  bold(i = n) |>
  hline_top(part = "header", border = fp_border(width = 1)) |>
  hline_bottom(part = "header", border = fp_border(width = 0.5)) |>
  hline(i = n - 1, border = fp_border(width = 0.5)) |>
  hline_bottom(part = "body", border = fp_border(width = 1)) |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10, part = "all") |>
  autofit()

ft1
save_as_docx(ft1, path = "Output/SupplementaryTable1.docx")


# --- Table S3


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

# ---- 2. Standardized coefficients (from 04_outputs.R) -------------------------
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
if (!file.exists(loo_cache)) {
  p0 <- readRDS(prim_pool); p1 <- readRDS(pool_leg_file)
  loo_tab <- bind_rows(
    loo_resp(s0, s1, "MeanIndex1",  "Amount"),
    loo_resp(s0, s1, "DeltaIndex1", "Heterogeneity"),
    loo_resp(p0, p1, "abundance",   "Abundance"),
    loo_resp(p0, p1, "rawrich",     "Richness"))
  write.csv(loo_tab, loo_cache, row.names = FALSE)
  rm(p0, p1); gc()
}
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
save_as_docx(ft, path = "Output/SupplementaryTable_Legacy.docx")

# --- Table S4: full model (all paths estimated freely) vs hypothesis-specified model
# Same layout as the legacy table. Only the abundance and richness equations are
# shown: the structural equations (time -> amount, time -> heterogeneity) are
# identical in both models. Everything is recomputed from the saved fits and
# cached in Output/FullModel/, so the slow steps run only once.

prim_dir  <- here("Output", "Models", "Simp models raw rich - REC")
prim_pool <- file.path(prim_dir, "Pooled", "fit_pooled_sem_hs_rec_simp.rds")
full_dir  <- here("Output", "Models", "Full models raw rich - REC")
full_pool <- file.path(full_dir, "Pooled", "fit_pooled_sem_hs_rec.rds")
full_out  <- here("Output", "FullModel")
dir.create(full_out, showWarnings = FALSE)

# file names of the 13 assemblages (not called `taxa`, to avoid clashing with line 36)
tx_files <- c("ants","bats","bees","dbtl","sbtl","frogs","llart","moths",
              "fbirds","gbirds","gmmls","sdlngs","trmt")

fmt_ci <- function(e, lo, hi) sprintf("%.2f [%.2f, %.2f]", e, lo, hi)

comm_lab <- c(ants = "ants", bats = "bats", bees = "bees", dbtl = "dung beetles",
              sbtl = "saproxylic beetles", frogs = "frogs", llart = "leaf-litter arthropods",
              moths = "moths", fbirds = "frugivorous birds", gbirds = "ground-dwelling birds",
              gmmls = "ground mammals", sdlngs = "seedlings", trmt = "termites")

# ---- standardized coefficients (copied unchanged from Legacy/00_setup.R) ----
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

# map brms coefficient names to a path label; the first three paths exist only
# in the full model, the rest are shared with the main model
path_label_full <- function(param) {
  case_when(
    grepl("^abundance_(scaleR_RegTime|RegTime_s)$", param)       ~ "time -> abundance",
    grepl("^abundance_(scaleDeltaIndex1|DeltaIndex1_s)$", param) ~ "heterogeneity -> abundance",
    grepl("^rawrich_(scaleMeanIndex1|MeanIndex1_s)$", param)     ~ "amount -> richness",
    grepl("^abundance_(scaleMeanIndex1|MeanIndex1_s)", param)    ~ "amount -> abundance",
    grepl("^rawrich_(scaleR_RegTime|RegTime_s)", param)          ~ "time -> richness",
    grepl("^rawrich_(scaleDeltaIndex1|DeltaIndex1_s)", param)    ~ "heterogeneity -> richness",
    grepl("^rawrich_Iscaleabundance", param)                     ~ "abundance^2 -> richness",
    grepl("^rawrich_(scale(log)?abundance|log_abund_s)", param)  ~ "abundance -> richness",
    grepl("^MeanIndex1_(scalelogR_RegTime|logRegTime_s)", param) ~ "time -> amount",
    grepl("^DeltaIndex1_(scaleR_RegTime|RegTime_s)", param)      ~ "time -> heterogeneity",
    TRUE ~ NA_character_)
}

# ---- 1. Standardized coefficients, main vs full ---------------------------------
std_eqs <- function(fit, community, version, pooled = FALSE) {
  bind_rows(extract_all_paths(fit, "abundance", pooled),
            extract_all_paths(fit, "rawrich",   pooled)) %>%
    mutate(community = community, version = version,
           path = path_label_full(param))
}

cache_std <- file.path(full_out, "std_full_vs_main.csv")
if (!file.exists(cache_std)) {
  res <- list()
  for (fn in tx_files) {
    message("std: ", fn)
    res[[paste0(fn, "_m")]] <- std_eqs(readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds"))), fn, "main")
    res[[paste0(fn, "_f")]] <- std_eqs(readRDS(file.path(full_dir, paste0("fit_sem_hs_rec_", fn, ".rds"))), fn, "full")
    gc()
  }
  p_main <- readRDS(prim_pool)
  p_full <- readRDS(full_pool)
  stopifnot(nrow(p_main$data) == nrow(p_full$data))   # same pooled data in both
  res$pool_m <- std_eqs(p_main, "POOLED", "main", pooled = TRUE)
  res$pool_f <- std_eqs(p_full, "POOLED", "full", pooled = TRUE)
  rm(p_main, p_full); gc()
  std_full <- bind_rows(res)
  stopifnot(!anyNA(std_full$path))   # an NA here means an unmapped parameter name
  write.csv(std_full, cache_std, row.names = FALSE)
}
std_full <- read.csv(cache_std)

wide_full <- std_full %>%
  select(community, path, version, beta_std, lo, hi, pd) %>%
  pivot_wider(names_from = version, values_from = c(beta_std, lo, hi, pd)) %>%
  mutate(status = case_when(
    is.na(pd_main)                    ~ "new path (full)",
    pd_main > 0.95 & pd_full > 0.95   ~ "supported in both",
    pd_main <= 0.95 & pd_full <= 0.95 ~ "unsupported in both",
    pd_main > 0.95                    ~ "lost",
    TRUE                              ~ "gained"))
wide_full
write.csv(wide_full, file.path(full_out, "full_vs_main_std_coefficients.csv"), row.names = FALSE)

# ---- 2. Community-level summary (13 community-specific SEMs) ---------------------
comm_full <- wide_full %>%
  filter(community != "POOLED") %>%
  group_by(path) %>%
  summarise(n       = n(),
            is_new  = all(is.na(pd_main)),
            n_sup   = sum(pd_full > 0.95),
            who_sup = paste(comm_lab[community[pd_full > 0.95]], collapse = ", "),
            n_same  = sum(status %in% c("supported in both", "unsupported in both")),
            who_chg = paste0(comm_lab[community], ", ", status)[
              !status %in% c("supported in both", "unsupported in both")] %>%
              paste(collapse = "; "),
            .groups = "drop") %>%
  mutate(comm_txt = if_else(
    is_new,
    paste0(n_sup, "/", n, " supported", if_else(n_sup > 0, paste0(" (", who_sup, ")"), "")),
    paste0(n_same, "/", n, " unchanged", if_else(n_same < n, paste0(" (", who_chg, ")"), ""))))
print(comm_full, width = Inf)

# ---- 3. Bayesian R2 of the pooled models: estimate [95% CrI] -------------------
cache_r2 <- file.path(full_out, "r2_full_vs_main_ci.csv")
if (!file.exists(cache_r2)) {
  r2_ci <- function(fit, resp) {
    r <- bayes_R2(fit, resp = resp)                          # with community effects
    m <- bayes_R2(fit, resp = resp, re_formula = NA)         # shared effects only (not shown in table)
    tibble(est = r[1, "Estimate"], lo = r[1, "Q2.5"], hi = r[1, "Q97.5"],
           marg = m[1, "Estimate"])
  }
  p_main <- readRDS(prim_pool)
  p_full <- readRDS(full_pool)
  r2_tab <- map_dfr(c(Abundance = "abundance", Richness = "rawrich"), function(r) {
    a <- r2_ci(p_main, r); b <- r2_ci(p_full, r)
    tibble(main_est = a$est, main_lo = a$lo, main_hi = a$hi, main_marg = a$marg,
           full_est = b$est, full_lo = b$lo, full_hi = b$hi, full_marg = b$marg)
  }, .id = "equation")
  rm(p_main, p_full); gc()
  write.csv(r2_tab, cache_r2, row.names = FALSE)
}
r2_raw <- read.csv(cache_r2)
print(r2_raw)   # marginal R2 kept here for checking only
r2_tab <- r2_raw %>%
  transmute(equation,
            R2_main = fmt_ci(main_est, main_lo, main_hi),
            R2_full = fmt_ci(full_est, full_lo, full_hi))

# ---- 4. LOO per response, pooled models (positive = full model better) ---------
cache_loo <- file.path(full_out, "loo_full_vs_main_per_response.csv")
if (!file.exists(cache_loo)) {
  safe_loo <- function(fit, ...) {
    l <- loo(fit, ...)
    if (any(l$diagnostics$pareto_k > 0.7)) {
      l2 <- tryCatch(loo(fit, ..., moment_match = TRUE), error = function(e) NULL)
      if (!is.null(l2)) l <- l2
    }
    l
  }
  p_main <- readRDS(prim_pool)
  p_full <- readRDS(full_pool)
  loo_full <- map_dfr(c(Abundance = "abundance", Richness = "rawrich"), function(r) {
    l0 <- safe_loo(p_main, resp = r)
    l1 <- safe_loo(p_full, resp = r)
    tibble(elpd_diff  = l1$estimates["elpd_loo", "Estimate"] - l0$estimates["elpd_loo", "Estimate"],
           se_diff    = loo_compare(l0, l1)[2, "se_diff"],
           p_loo_main = l0$estimates["p_loo", "Estimate"],
           p_loo_full = l1$estimates["p_loo", "Estimate"],
           k_bad_main = sum(l0$diagnostics$pareto_k > 0.7),
           k_bad_full = sum(l1$diagnostics$pareto_k > 0.7))
  }, .id = "equation")
  rm(p_main, p_full); gc()
  write.csv(loo_full, cache_loo, row.names = FALSE)
}
loo_full <- read.csv(cache_loo)
print(loo_full)   # check k_bad_*: mention in the table note if > 0

# ---- 5. Assemble ---------------------------------------------------------------------
path_order_full <- tribble(
  ~equation,   ~path,                         ~Predictor,
  "Abundance", "amount -> abundance",         "Amount of structure",
  "Abundance", "time -> abundance",           "Time",
  "Abundance", "heterogeneity -> abundance",  "Structural heterogeneity",
  "Richness",  "abundance -> richness",       "Abundance",
  "Richness",  "time -> richness",            "Time",
  "Richness",  "heterogeneity -> richness",   "Structural heterogeneity",
  "Richness",  "amount -> richness",          "Amount of structure"
)

pool_coefs <- wide_full %>% filter(community == "POOLED")
stopifnot(all(path_order_full$path %in% pool_coefs$path))

tab_full <- path_order_full %>%
  left_join(pool_coefs, by = "path") %>%
  left_join(comm_full %>% select(path, comm_txt), by = "path") %>%
  left_join(r2_tab, by = "equation") %>%
  left_join(loo_full %>% transmute(equation, dloo = sprintf("%.1f (%.1f)", elpd_diff, se_diff)),
            by = "equation") %>%
  mutate(Response = equation,
         b_main = if_else(is.na(beta_std_main), "–", fmt_ci(beta_std_main, lo_main, hi_main)),
         b_full = fmt_ci(beta_std_full, lo_full, hi_full)) %>%
  select(Response, Predictor, b_main, pd_main, b_full, pd_full,
         comm_txt, R2_main, R2_full, dloo)
stopifnot(!anyNA(tab_full$pd_full), !anyNA(tab_full$comm_txt))
print(tab_full, n = Inf, width = Inf)

# ---- 6. Word table -----------------------------------------------------------------
group_ends_full <- head(cumsum(rle(tab_full$Response)$lengths), -1)

ft4 <- flextable(tab_full) |>
  set_header_labels(Response = "Response", Predictor = "Predictor",
                    b_main = "β [95% CrI]", pd_main = "pd",
                    b_full = "β [95% CrI]", pd_full = "pd",
                    comm_txt = "Community models",
                    R2_main = "Main", R2_full = "Full",
                    dloo = "Δelpd (SE)") |>
  add_header_row(values = c("", "", "Main model", "Full model", "",
                            "Bayesian R²", ""),
                 colwidths = c(1, 1, 2, 2, 1, 2, 1)) |>
  colformat_double(j = c("pd_main", "pd_full"), digits = 3, na_str = "–") |>
  merge_v(j = c("Response", "R2_main", "R2_full", "dloo")) |>
  bold(i = ~ !is.na(pd_main) & pd_main > 0.95, j = c("b_main", "pd_main")) |>
  bold(i = ~ pd_full > 0.95, j = c("b_full", "pd_full")) |>
  bold(part = "header") |>
  align(j = 3:10, align = "center", part = "all") |>
  valign(valign = "top", part = "body") |>
  hline(i = group_ends_full, border = fp_border(color = "grey60", width = 0.5)) |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 9, part = "all") |>
  fix_border_issues() |>
  autofit()
ft4
save_as_docx(ft4, path = "Output/SupplementaryTable_FullModel.docx")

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
  writexl::write_xlsx(sheets, "Output/SupplementaryData_RobustnessModels.xlsx")
} else {
  for (nm in names(sheets))
    write.csv(sheets[[nm]], paste0("Output/SupplementaryData_", gsub(" ", "_", nm), ".csv"),
              row.names = FALSE, fileEncoding = "UTF-8")
}
