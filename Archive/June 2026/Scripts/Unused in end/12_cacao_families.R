###############################################################
## Cacao abundance distribution diagnostics                 ##
## For each taxon: n, zero fraction, V/M, percentiles,     ##
##   and proposed abundance family.                         ##
## STOPS before fitting — waits for family approval.       ##
###############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(here)
})

# ================================================================== #
# DATA CONSTRUCTION                                                    #
# ================================================================== #
resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all <- Map(function(taxon_df, taxon_name) {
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

# Cacao subset: filter TO cacao treatments; borrow R_RegTime from data_all
data_cacao <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, CMeanIndex1, CDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(Treatment2 %in% c("active cacao",
                              "cacao regeneration early",
                              "cacao regeneration late"))
}, resp_data, names(resp_data))

cat("Available cacao taxa:", paste(sort(names(data_cacao)), collapse = ", "), "\n")
cat("Treatment levels (first taxon):\n")
print(table(data_cacao[[1]]$Treatment2))
cat("n per taxon (sorted):\n")
print(sort(sapply(data_cacao, nrow)))

# ================================================================== #
# DISTRIBUTION DIAGNOSTICS                                             #
# ================================================================== #
cat("\n")
cat(strrep("=", 65), "\n")
cat("CACAO ABUNDANCE DIAGNOSTICS\n")
cat(strrep("=", 65), "\n")

taxa <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "ll_art",
          "moths", "bact", "f_birds", "g_birds", "g_mmls", "sdlngs",
          "noc_insc")

diag_tbl <- do.call(rbind, lapply(taxa, function(tx) {
  x     <- data_cacao[[tx]]$abundance
  x_nz  <- x[x > 0]
  n     <- length(x)
  n_z   <- sum(x == 0)
  zfrac <- n_z / n
  mn    <- mean(x)
  vr    <- var(x)
  vm    <- vr / mn
  vm_nz <- if (length(x_nz) > 1) var(x_nz) / mean(x_nz) else NA_real_
  phi   <- if (!is.na(vm) && vm > 1.001) mn / (vm - 1) else NA_real_
  mn_nz <- if (length(x_nz) > 0) mean(x_nz) else NA_real_
  pct   <- quantile(x, probs = c(0.05, 0.25, 0.50, 0.75, 0.95), na.rm = TRUE)
  n_unique <- length(unique(x))
  is_integer_like <- all(x == floor(x), na.rm = TRUE)

  data.frame(
    taxon      = tx,
    n          = n,
    n_zero     = n_z,
    zero_frac  = round(zfrac, 3),
    mean_all   = round(mn, 3),
    mean_nz    = round(mn_nz, 3),
    vm_all     = round(vm, 3),
    vm_nz      = round(vm_nz, 3),
    phi_hat    = round(phi, 3),
    n_unique   = n_unique,
    int_like   = is_integer_like,
    p05 = pct[1], p25 = pct[2], p50 = pct[3], p75 = pct[4], p95 = pct[5],
    stringsAsFactors = FALSE
  )
}))

for (i in seq_len(nrow(diag_tbl))) {
  d  <- diag_tbl[i, ]
  cat(sprintf("\n%-10s  n=%d  zeros=%d (%.0f%%)  mean=%.3f  V/M=%.2f",
              d$taxon, d$n, d$n_zero, d$zero_frac * 100, d$mean_all, d$vm_all))
  if (!is.na(d$vm_nz) && d$n_zero > 0)
    cat(sprintf("  V/M_nz=%.2f", d$vm_nz))
  if (!is.na(d$phi_hat))
    cat(sprintf("  phi_hat=%.2f", d$phi_hat))
  cat(sprintf("  n_unique=%d  int=%s", d$n_unique, d$int_like))
  if (d$n < 25) cat("  *** FEW PLOTS ***")
  if (d$zero_frac > 0.50) cat("  *** >50% ZEROS ***")
  cat(sprintf("\n    pct: 5%%=%.1f  25%%=%.1f  50%%=%.1f  75%%=%.1f  95%%=%.1f\n",
              d$p05, d$p25, d$p50, d$p75, d$p95))
}

# ================================================================== #
# FAMILY PROPOSALS (data-driven; heuristic only — user must review)   #
# ================================================================== #
cat("\n")
cat(strrep("=", 65), "\n")
cat("PROPOSED ABUNDANCE FAMILIES — cacao\n")
cat(strrep("=", 65), "\n")
cat("(DATA-DRIVEN proposals. STOP HERE — confirm before fitting.)\n\n")

propose_family <- function(d) {
  if (!d$int_like) {
    if (d$zero_frac > 0.05)
      return(list(family = "hurdle_lognormal",
                  reason = sprintf("non-integer, %.0f%% zeros -> hurdle_lognormal", d$zero_frac * 100)))
    return(list(family = "lognormal", reason = "non-integer -> lognormal"))
  }
  zf <- d$zero_frac;  vm <- d$vm_all
  if (zf >= 0.40) {
    if (!is.na(d$vm_nz) && d$vm_nz > 2)
      return(list(family = "zero_inflated_negbinomial",
                  reason = sprintf("%.0f%% zeros + V/M_nz=%.2f -> ZINB", zf * 100, d$vm_nz)))
    return(list(family = "zero_inflated_negbinomial",
                reason = sprintf("%.0f%% zeros -> ZINB", zf * 100)))
  }
  if (zf >= 0.10) {
    if (!is.na(d$vm_nz) && d$vm_nz > 2)
      return(list(family = "zero_inflated_negbinomial",
                  reason = sprintf("%.0f%% zeros + V/M_nz=%.2f -> ZINB", zf * 100, d$vm_nz)))
    return(list(family = "negbinomial",
                reason = sprintf("%.0f%% zeros (moderate) -> negbinomial", zf * 100)))
  }
  if (is.na(vm) || vm <= 1.1)
    return(list(family = "poisson", reason = sprintf("V/M=%.2f (equidispersed) -> poisson", vm)))
  if (vm <= 3)
    return(list(family = "negbinomial", reason = sprintf("V/M=%.2f (mild overdispersion) -> negbinomial", vm)))
  return(list(family = "negbinomial", reason = sprintf("V/M=%.2f (overdispersed) -> negbinomial", vm)))
}

proposals <- lapply(taxa, function(tx) {
  d <- diag_tbl[diag_tbl$taxon == tx, ]
  p <- propose_family(d)
  c(list(taxon = tx), p)
})

cat(sprintf("  %-12s  %-30s  %s\n", "taxon", "proposed_family", "reason"))
cat(strrep("-", 65), "\n")
for (p in proposals) {
  d    <- diag_tbl[diag_tbl$taxon == p$taxon, ]
  flag <- if (d$n < 25) "  *** FEW PLOTS ***" else
          if (d$zero_frac > 0.50) "  *** >50% ZEROS ***" else ""
  cat(sprintf("  %-12s  %-30s  %s%s\n", p$taxon, p$family, p$reason, flag))
}

# ================================================================== #
# COMPARISON WITH DATA_ALL AND PASTURE                                 #
# ================================================================== #
cat("\n")
cat(strrep("=", 65), "\n")
cat("COMPARISON: data_all vs pasture vs cacao_proposed\n")
cat(strrep("=", 65), "\n")
data_all_families <- c(
  ants="poisson", bats="negbinomial", bees="negbinomial",
  dbtl="negbinomial", sbtl="negbinomial", frogs="negbinomial",
  ll_art="negbinomial", moths="negbinomial", bact="lognormal",
  f_birds="zero_inflated_negbinomial", g_birds="zero_inflated_negbinomial",
  g_mmls="zero_inflated_negbinomial", sdlngs="zero_inflated_negbinomial",
  noc_insc="hurdle_lognormal"
)
pasture_families <- c(
  ants="negbinomial", bats="negbinomial", bees="negbinomial",
  dbtl="negbinomial", sbtl="negbinomial", frogs="negbinomial",
  ll_art="negbinomial", moths="negbinomial", bact="lognormal",
  f_birds="zero_inflated_negbinomial", g_birds="zero_inflated_negbinomial",
  g_mmls="zero_inflated_negbinomial", sdlngs="zero_inflated_negbinomial",
  noc_insc="hurdle_lognormal"
)
cat(sprintf("  %-12s  %-28s  %-28s  %-28s\n",
            "taxon", "data_all", "pasture", "cacao_proposed"))
cat(strrep("-", 100), "\n")
for (i in seq_along(taxa)) {
  tx  <- taxa[i]
  cp  <- proposals[[i]]$family
  da  <- data_all_families[tx]
  pa  <- pasture_families[tx]
  dif <- if (cp != da || cp != pa) "  *DIFFERS*" else ""
  cat(sprintf("  %-12s  %-28s  %-28s  %-28s%s\n", tx, da, pa, cp, dif))
}

cat("\n")
cat(strrep("=", 65), "\n")
cat("ACTION REQUIRED: review proposals, confirm or modify.\n")
cat("DO NOT proceed to fitting until families are approved.\n")
cat(strrep("=", 65), "\n")
cat("\n=== 12_cacao_families.R DONE (NO fitting performed) ===\n")
