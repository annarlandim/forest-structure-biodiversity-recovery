##########################################################################
## Old-growth pipeline -- Step 2d: leave-flagged-points-out refits for all
## 10 models with pareto-k > 0.7 (Scripts/OldGrowth/04_pareto_k_check.R).
## Same treatment as the earlier targeted f_birds/dbtl check: refit
## excluding the flagged plot(s), compare EVERY coefficient (not just one),
## and pay particular attention to the mediator term where present, since
## that's the headline "robust" finding being tested here.
##########################################################################

suppressPackageStartupMessages({library(dplyr); library(brms); library(purrr); library(tibble)})
set.seed(2601)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

og_data <- readRDS("Output/OldGrowth/Step1_results/og_data.rds")
out_dir <- "Output/OldGrowth/Step2_results/loo_refits"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rich_mediator_log <- c("g_mmls", "moths")
rich_family <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")
fam_fun <- function(name) switch(name, poisson = poisson(), negbinomial = negbinomial())

## Formulas match the corrected 2026-09-15 spec: abundance ~ MeanIndex1 only,
## richness ~ DeltaIndex1 + mediator only (see 01_family_form_calibration.R).
build_fit_once <- function(tx, eq, data) {
  if (eq == "abundance") {
    brm(bf(abundance ~ scale(OG_MeanIndex1), family = negbinomial()),
        data = data, cores = 4, chains = 4, control = list(adapt_delta = 0.95),
        save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  } else {
    fam <- fam_fun(rich_family[[tx]])
    med_term <- if (tx %in% rich_mediator_log) "scale(log(abundance + 1))" else "scale(abundance)"
    form <- as.formula(paste("raw_rich ~ scale(OG_DeltaIndex1) +", med_term))
    brm(bf(form, family = fam), data = data, cores = 4, chains = 4,
        control = list(adapt_delta = 0.95), save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
  }
}

## Wrapped with a retry: this session has repeatedly hit transient Stan
## C++-compile failures (cc1plus.exe out of memory / "invalid connection" in
## sink()) that are resource-pressure artifacts, not statistical problems --
## confirmed by identical settings succeeding on a bare retry for ants/bats
## abundance earlier. Retrying in-process (with a pause to let memory
## pressure ease) rather than requiring a manual rerun every time this
## recurs, which it has, repeatedly.
build_fit <- function(tx, eq, data, max_tries = 3) {
  for (attempt in seq_len(max_tries)) {
    fit <- tryCatch(build_fit_once(tx, eq, data), error = function(e) {
      message("Attempt ", attempt, "/", max_tries, " FAILED for ", tx, " ", eq, ": ", conditionMessage(e))
      NULL
    })
    if (!is.null(fit)) return(fit)
    if (attempt < max_tries) Sys.sleep(15)
  }
  stop("build_fit exhausted ", max_tries, " attempts for ", tx, " ", eq)
}

ckpt_dir <- "Output/OldGrowth/Step1_results/checkpoints"
abund_ckpt <- function(tx) {
  if (tx == "moths") file.path(ckpt_dir, "abund_moths_negbinomial_regprior.rds")
  else file.path(ckpt_dir, paste0("abund_", tx, "_negbinomial.rds"))
}
rich_ckpt <- function(tx) {
  if (tx %in% rich_mediator_log) file.path(ckpt_dir, paste0("rich_", tx, "_logmediator.rds"))
  else file.path(ckpt_dir, paste0("rich_", tx, "_", rich_family[[tx]], ".rds"))
}

# flagged models from 04_pareto_k_check.R (max_k > 0.7), run 2026-09-16 on
# the corrected reduced-predictor models (abundance~MeanIndex1,
# richness~DeltaIndex1+mediator). Smaller, more spread-out set than the
# superseded full-predictor version's OG39/41/47 -- no single plot
# dominates across most models this time.
flagged <- tribble(
  ~taxon,     ~equation,   ~exclude,
  "dbtl",     "abundance", c("OG40"),
  "sbtl",     "richness",  c("OG41"),
  "f_birds",  "richness",  c("OG39","OG44"),
  "moths",    "richness",  c("OG46")
)

extract_coefs <- function(fit) {
  draws <- as_draws_df(fit)
  b_cols <- setdiff(grep("^b_", names(draws), value = TRUE), "b_Intercept")
  map_dfr(b_cols, function(cc) {
    v <- draws[[cc]]
    tibble(param = cc, median = median(v), lo = quantile(v, 0.025), hi = quantile(v, 0.975),
           pd = max(mean(v > 0), mean(v < 0)))
  })
}

results <- pmap_dfr(flagged, function(taxon, equation, exclude) {
  cat("\n\n=== ", taxon, equation, " -- excluding:", paste(exclude, collapse=","), "===\n")
  df_full <- og_data[[taxon]]
  df_sub  <- df_full %>% filter(!Plot_ID %in% exclude)
  cat("n full:", nrow(df_full), " n excl:", nrow(df_sub), "\n")

  orig_fit <- readRDS(if (equation == "abundance") abund_ckpt(taxon) else rich_ckpt(taxon))
  coefs_full <- extract_coefs(orig_fit) %>% mutate(scope = "full")

  refit <- build_fit(taxon, equation, df_sub)
  saveRDS(refit, file.path(out_dir, paste0(taxon, "_", equation, "_excl_", paste(exclude, collapse="-"), ".rds")))
  np <- nuts_params(refit)
  rhat_max <- max(rhat(refit), na.rm = TRUE)
  divs <- sum(np$Value[np$Parameter == "divergent__"])
  cat("refit rhat_max:", rhat_max, " divergences:", divs, "\n")

  coefs_excl <- extract_coefs(refit) %>% mutate(scope = "excl")

  comp <- bind_rows(coefs_full, coefs_excl) %>%
    mutate(taxon = taxon, equation = equation, excluded = paste(exclude, collapse=","),
           rhat_max = rhat_max, divergences = divs)
  print(as.data.frame(comp %>% select(param, scope, median, lo, hi, pd)))
  comp
})

write.csv(results, "Output/OldGrowth/Step2_results/loo_refit_comparison.csv", row.names = FALSE)
saveRDS(results, "Output/OldGrowth/Step2_results/loo_refit_comparison.rds")
cat("\n\nDONE.\n")
