## Legacy sensitivity: comparison tables, support changes, figure, diagnostics, LOO.
source("Scripts/Legacy/00_setup.R")
library(ggplot2)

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

if (!file.exists(cache)) {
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
}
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
