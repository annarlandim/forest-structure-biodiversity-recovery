##########################################################################
## Old-growth pipeline -- Step 4b: horseshoe-prior leave-flagged-points-out
## refits, same 4 models flagged by the default-prior pareto-k check
## (Scripts/OldGrowth/04_pareto_k_check.R): dbtl abundance (excl OG40),
## sbtl richness (excl OG41), f_birds richness (excl OG39/OG44), moths
## richness (excl OG46). Horseshoe's "full" comparator is the Step 4
## horseshoe fit itself (Scripts/OldGrowth/08_horseshoe_fits.R), not a
## re-fit -- only the excl-leverage side is new here.
##########################################################################

suppressPackageStartupMessages({library(dplyr); library(brms); library(purrr); library(tibble)})
set.seed(2601)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = 4)

og_data <- readRDS("Output/OldGrowth/Step1_results/og_data.rds")
out_dir <- "Output/OldGrowth/Step2_results/loo_refits"
ckpt_dir <- "Output/OldGrowth/Step1_results/checkpoints"

rich_mediator_log <- c("g_mmls", "moths")
hs_prior <- prior(horseshoe(df = 3), class = "b")
hs_prior_moths_abund <- c(hs_prior, prior(normal(0, 20), class = "shape", lb = 0))

with_retry <- function(expr_fn, max_tries = 3) {
  for (attempt in seq_len(max_tries)) {
    result <- tryCatch(expr_fn(), error = function(e) {
      message("Attempt ", attempt, "/", max_tries, " FAILED: ", conditionMessage(e))
      NULL
    })
    if (!is.null(result)) return(result)
    if (attempt < max_tries) Sys.sleep(15)
  }
  stop("Exhausted ", max_tries, " attempts")
}

build_fit_hs <- function(tx, eq, data, adapt_delta_val = 0.99) {
  if (eq == "abundance") {
    prior_use <- if (tx == "moths") hs_prior_moths_abund else hs_prior
    with_retry(function() brm(bf(abundance ~ scale(OG_MeanIndex1), family = negbinomial()),
        data = data, prior = prior_use, cores = 4, chains = 4,
        control = list(adapt_delta = adapt_delta_val, max_treedepth = 12),
        save_pars = save_pars(all = TRUE), refresh = 0, silent = 2))
  } else {
    fam <- poisson()  # all 8 taxa use poisson for richness
    med_term <- if (tx %in% rich_mediator_log) "scale(log(abundance + 1))" else "scale(abundance)"
    form <- as.formula(paste("raw_rich ~ scale(OG_DeltaIndex1) +", med_term))
    with_retry(function() brm(bf(form, family = fam), data = data, prior = hs_prior,
        cores = 4, chains = 4, control = list(adapt_delta = adapt_delta_val, max_treedepth = 12),
        save_pars = save_pars(all = TRUE), refresh = 0, silent = 2))
  }
}

abund_ckpt_hs <- function(tx) file.path(ckpt_dir, paste0("abund_", tx, "_hs.rds"))
rich_ckpt_hs  <- function(tx) file.path(ckpt_dir, paste0("rich_", tx, "_hs.rds"))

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
  cat("\n\n=== HORSESHOE", taxon, equation, " -- excluding:", paste(exclude, collapse=","), "===\n")
  df_full <- og_data[[taxon]]
  df_sub  <- df_full %>% filter(!Plot_ID %in% exclude)
  cat("n full:", nrow(df_full), " n excl:", nrow(df_sub), "\n")

  orig_fit <- readRDS(if (equation == "abundance") abund_ckpt_hs(taxon) else rich_ckpt_hs(taxon))
  coefs_full <- extract_coefs(orig_fit) %>% mutate(scope = "full")

  refit <- build_fit_hs(taxon, equation, df_sub)
  saveRDS(refit, file.path(out_dir, paste0(taxon, "_", equation, "_excl_", paste(exclude, collapse="-"), "_hs.rds")))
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

write.csv(results, "Output/OldGrowth/Step2_results/loo_refit_comparison_hs.csv", row.names = FALSE)
saveRDS(results, "Output/OldGrowth/Step2_results/loo_refit_comparison_hs.rds")
cat("\n\nDONE.\n")
