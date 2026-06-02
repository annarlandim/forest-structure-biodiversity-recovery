###############################################################
## Pasture abundance distribution diagnostics               ##
## For each taxon: n, zero fraction, V/M, percentiles,     ##
##   and proposed abundance family.                         ##
## STOPS before fitting — waits for family approval.       ##
## Template: Scripts/04_Test_SEMs_new_model_selection.R    ##
###############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(here)
})

# ================================================================== #
# DATA CONSTRUCTION (verbatim from reference script)                  #
# ================================================================== #
resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))

# data_all is required to borrow R_RegTime for pasture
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

# Pasture subset: filter OUT cacao treatments; borrow R_RegTime from data_all
data_pasture <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(
      group       = taxon_name,
      RegTime     = if_else(RegTime == 55, 120, RegTime),
      IsOldGrowth = if_else(RegTime == 120, 1, 0)
    ) %>%
    left_join(data_all[[taxon_name]] %>% select(Plot_ID, R_RegTime), by = "Plot_ID") %>%
    filter(!Treatment2 %in% c("active cacao",
                               "cacao regeneration early",
                               "cacao regeneration late"))
}, resp_data, names(resp_data))

# Scaling pass
data_pasture <- lapply(data_pasture, function(df) {
  df %>% mutate(
    R_RegTime_s    = scale(R_RegTime)[, 1],
    PMeanIndex1_s  = scale(PMeanIndex1)[, 1],
    PDeltaIndex1_s = scale(PDeltaIndex1)[, 1],
    abundance_s    = scale(abundance)[, 1]
  )
})

cat("Available pasture taxa:", paste(sort(names(data_pasture)), collapse = ", "), "\n")
cat("Treatment levels (first taxon):\n")
print(table(data_pasture[[1]]$Treatment2))

# ================================================================== #
# DISTRIBUTION DIAGNOSTICS                                            #
# ================================================================== #
cat("\n")
cat(strrep("=", 65), "\n")
cat("PASTURE ABUNDANCE DIAGNOSTICS\n")
cat(strrep("=", 65), "\n")

taxa <- c("ants", "bats", "bees", "dbtl", "sbtl", "frogs", "ll_art",
          "moths", "bact", "f_birds", "g_birds", "g_mmls", "sdlngs",
          "noc_insc")

diag_tbl <- do.call(rbind, lapply(taxa, function(tx) {
  x     <- data_pasture[[tx]]$abundance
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

  # Detect if values look continuous (non-integer or many unique values relative to n)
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

# Pretty print per taxon
for (i in seq_len(nrow(diag_tbl))) {
  d  <- diag_tbl[i, ]
  tx <- d$taxon
  cat(sprintf("\n%-10s  n=%d  zeros=%d (%.0f%%)  mean=%.2f  V/M=%.2f",
              tx, d$n, d$n_zero, d$zero_frac * 100, d$mean_all, d$vm_all))
  if (!is.na(d$vm_nz) && d$n_zero > 0)
    cat(sprintf("  V/M_nz=%.2f", d$vm_nz))
  if (!is.na(d$phi_hat))
    cat(sprintf("  phi_hat=%.2f", d$phi_hat))
  cat(sprintf("  n_unique=%d  int=%s", d$n_unique, d$int_like))
  cat(sprintf("\n    pct: 5%%=%.1f  25%%=%.1f  50%%=%.1f  75%%=%.1f  95%%=%.1f\n",
              d$p05, d$p25, d$p50, d$p75, d$p95))
}

# ================================================================== #
# FAMILY PROPOSALS                                                     #
# ================================================================== #
cat("\n")
cat(strrep("=", 65), "\n")
cat("PROPOSED ABUNDANCE FAMILIES — pasture\n")
cat(strrep("=", 65), "\n")
cat("(These are DATA-DRIVEN proposals based on distribution shape.\n")
cat(" STOP HERE and confirm before any fitting is run.)\n\n")

# Propose a family and explain reasoning
propose_family <- function(d) {
  # Rule 1: continuous (non-integer, lognormal-looking)
  if (!d$int_like) {
    if (d$zero_frac > 0.05)
      return(list(family = "hurdle_lognormal",
                  reason = sprintf("non-integer values (continuous), %.0f%% zeros -> hurdle_lognormal",
                                   d$zero_frac * 100)))
    return(list(family = "lognormal",
                reason = "non-integer values (continuous) -> lognormal"))
  }

  # Integer-valued counts from here down
  zf <- d$zero_frac
  vm <- d$vm_all

  # Rule 2: many zeros
  if (zf >= 0.40) {
    if (!is.na(d$vm_nz) && d$vm_nz > 2)
      return(list(family = "zero_inflated_negbinomial",
                  reason = sprintf("%.0f%% zeros + overdispersed NB component (V/M_nz=%.2f) -> ZINB",
                                   zf * 100, d$vm_nz)))
    return(list(family = "zero_inflated_negbinomial",
                reason = sprintf("%.0f%% zeros -> ZINB (zero_inflated_negbinomial)",
                                 zf * 100)))
  }

  # Rule 3: moderate zeros (10-40%)
  if (zf >= 0.10) {
    if (!is.na(d$vm_nz) && d$vm_nz > 2)
      return(list(family = "zero_inflated_negbinomial",
                  reason = sprintf("%.0f%% zeros + NB component overdispersed (V/M_nz=%.2f) -> ZINB",
                                   zf * 100, d$vm_nz)))
    return(list(family = "negbinomial",
                reason = sprintf("%.0f%% zeros (low-moderate) + count data -> negbinomial can handle",
                                 zf * 100)))
  }

  # Rule 4: sparse zeros (<10%) — focus on overdispersion
  if (is.na(vm) || vm <= 1.1) {
    return(list(family = "poisson",
                reason = sprintf("V/M=%.2f (near 1, equidispersed) -> poisson", vm)))
  }
  if (vm <= 3) {
    return(list(family = "negbinomial",
                reason = sprintf("V/M=%.2f (mild overdispersion) -> negbinomial", vm)))
  }
  return(list(family = "negbinomial",
              reason = sprintf("V/M=%.2f (overdispersed) -> negbinomial", vm)))
}

proposals <- lapply(taxa, function(tx) {
  d <- diag_tbl[diag_tbl$taxon == tx, ]
  p <- propose_family(d)
  c(list(taxon = tx), p)
})

cat(sprintf("  %-12s  %-30s  %s\n", "taxon", "proposed_family", "reason"))
cat(strrep("-", 65), "\n")
for (p in proposals) {
  # Flag sparse taxa
  d <- diag_tbl[diag_tbl$taxon == p$taxon, ]
  flag <- if (d$n < 25) "  *** FEW PLOTS ***" else if (d$n_zero > d$n * 0.5) "  *** >50% ZEROS ***" else ""
  cat(sprintf("  %-12s  %-30s  %s%s\n",
              p$taxon, p$family, p$reason, flag))
}

# ================================================================== #
# DATA_ALL FAMILY REFERENCE (for comparison)                          #
# ================================================================== #
cat("\n")
cat(strrep("=", 65), "\n")
cat("DATA_ALL FAMILY ASSIGNMENTS (for reference)\n")
cat(strrep("=", 65), "\n")
data_all_families <- c(
  ants    = "poisson",
  bats    = "negbinomial",
  bees    = "negbinomial",
  dbtl    = "negbinomial",
  sbtl    = "negbinomial",
  frogs   = "negbinomial",
  ll_art  = "negbinomial",
  moths   = "negbinomial",
  bact    = "lognormal",
  f_birds = "zero_inflated_negbinomial",
  g_birds = "zero_inflated_negbinomial",
  g_mmls  = "zero_inflated_negbinomial",
  sdlngs  = "zero_inflated_negbinomial",
  noc_insc = "hurdle_lognormal"
)
for (tx in taxa) {
  da_fam <- data_all_families[tx]
  pp_fam <- proposals[[which(taxa == tx)]]$family
  match  <- if (da_fam == pp_fam) "same" else "DIFFERENT"
  cat(sprintf("  %-12s  data_all=%-30s  pasture_proposed=%-30s  %s\n",
              tx, da_fam, pp_fam, match))
}

cat("\n")
cat(strrep("=", 65), "\n")
cat("ACTION REQUIRED: review the proposals above and confirm\n")
cat("or modify the per-taxon family list before fitting.\n")
cat("DO NOT proceed to fitting until families are approved.\n")
cat(strrep("=", 65), "\n")

cat("\n=== 09_pasture_families.R DONE (NO fitting performed) ===\n")
