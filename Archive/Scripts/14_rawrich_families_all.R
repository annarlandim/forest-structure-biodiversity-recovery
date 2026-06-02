###############################################################
## raw_rich distribution diagnostics — data_all             ##
## No fitting. Proposes per-taxon richness family for the   ##
## raw-richness pipeline. STOP before fitting.             ##
###############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(here)
})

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

taxa <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art",
          "moths","bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")

cat(strrep("=", 70), "\n")
cat("RAW_RICH DIAGNOSTICS — data_all\n")
cat(strrep("=", 70), "\n\n")

diag_tbl <- do.call(rbind, lapply(taxa, function(tx) {
  x      <- data_all[[tx]]$raw_rich
  x_nz   <- x[x > 0]
  n      <- length(x)
  n_z    <- sum(x == 0)
  zfrac  <- n_z / n
  mn     <- mean(x,     na.rm = TRUE)
  vr     <- var(x,      na.rm = TRUE)
  vm     <- vr / mn
  mn_nz  <- if (length(x_nz) > 0) mean(x_nz) else NA_real_
  vr_nz  <- if (length(x_nz) > 1) var(x_nz)  else NA_real_
  vm_nz  <- if (!is.na(vr_nz) && mn_nz > 0) vr_nz / mn_nz else NA_real_
  phi    <- if (!is.na(vm) && vm > 1.001) mn / (vm - 1) else NA_real_
  pct    <- quantile(x, probs = c(0.05, 0.25, 0.50, 0.75, 0.95), na.rm = TRUE)
  int_ok <- all(x == floor(x), na.rm = TRUE)
  data.frame(
    taxon = tx, n = n, n_zero = n_z,
    zero_frac = round(zfrac, 3),
    mean_all  = round(mn, 3),
    mean_nz   = round(mn_nz, 3),
    vm_all    = round(vm, 3),
    vm_nz     = round(vm_nz, 3),
    phi_hat   = round(phi, 3),
    int_like  = int_ok,
    p05 = pct[1], p25 = pct[2], p50 = pct[3], p75 = pct[4], p95 = pct[5],
    stringsAsFactors = FALSE
  )
}))

for (i in seq_len(nrow(diag_tbl))) {
  d <- diag_tbl[i, ]
  cat(sprintf("%-10s  n=%d  zeros=%d (%.0f%%)  mean=%.2f  V/M=%.2f",
              d$taxon, d$n, d$n_zero, d$zero_frac * 100, d$mean_all, d$vm_all))
  if (d$n_zero > 0 && !is.na(d$vm_nz))
    cat(sprintf("  V/M_nz=%.2f", d$vm_nz))
  if (!is.na(d$phi_hat))
    cat(sprintf("  phi_hat=%.2f", d$phi_hat))
  cat(sprintf("  int=%s", d$int_like))
  if (d$n_zero == 0)           cat("  *** NO ZEROS ***")
  if (d$n_zero == 1)           cat("  *** ONLY 1 ZERO ***")
  if (d$zero_frac > 0.40)      cat("  *** >40% ZEROS ***")
  cat(sprintf("\n  pct: 5%%=%.1f  25%%=%.1f  50%%=%.1f  75%%=%.1f  95%%=%.1f\n",
              d$p05, d$p25, d$p50, d$p75, d$p95))
}

# ---- family proposals ----
propose <- function(d) {
  zf <- d$zero_frac; vm <- d$vm_all; vm_nz <- d$vm_nz
  if (!d$int_like) return(list(family="gaussian", reason="non-integer -> gaussian"))
  if (zf == 0) {
    # No zeros: ZIP/ZINB unidentifiable
    if (is.na(vm) || vm <= 1.1)
      return(list(family="poisson",     reason=sprintf("no zeros, V/M=%.2f -> poisson", vm)))
    if (vm <= 3)
      return(list(family="negbinomial", reason=sprintf("no zeros, V/M=%.2f (mild OD) -> negbinomial", vm)))
    return(list(family="negbinomial",   reason=sprintf("no zeros, V/M=%.2f (OD) -> negbinomial", vm)))
  }
  if (zf <= 0.03) {
    # 1-3% zeros: too few for reliable ZI estimation
    if (is.na(vm) || vm <= 1.1)
      return(list(family="poisson",     reason=sprintf("%.0f%% zeros (very few), V/M=%.2f -> poisson (ZI unidentifiable)", zf*100, vm)))
    return(list(family="negbinomial",   reason=sprintf("%.0f%% zeros (very few), V/M=%.2f -> negbinomial (ZI unidentifiable)", zf*100, vm)))
  }
  if (zf >= 0.40) {
    nb_base <- (!is.na(vm_nz) && vm_nz > 2)
    if (nb_base)
      return(list(family="zero_inflated_negbinomial",
                  reason=sprintf("%.0f%% zeros + V/M_nz=%.2f -> ZINB", zf*100, vm_nz)))
    return(list(family="zero_inflated_poisson",
                reason=sprintf("%.0f%% zeros, V/M_nz=%.2f -> ZIP", zf*100,
                               ifelse(is.na(vm_nz), 0, vm_nz))))
  }
  # 3-40% zeros
  if (is.na(vm) || vm <= 1.1)
    return(list(family="poisson",     reason=sprintf("%.0f%% zeros, V/M=%.2f -> poisson", zf*100, vm)))
  if (vm <= 3)
    return(list(family="negbinomial", reason=sprintf("%.0f%% zeros (moderate), V/M=%.2f -> negbinomial", zf*100, vm)))
  return(list(family="negbinomial",   reason=sprintf("%.0f%% zeros, V/M=%.2f (OD) -> negbinomial", zf*100, vm)))
}

cat("\n")
cat(strrep("=", 70), "\n")
cat("PROPOSED RICHNESS FAMILIES — data_all (raw_rich)\n")
cat(strrep("=", 70), "\n")
cat("(DATA-DRIVEN proposals. STOP — confirm before fitting.)\n\n")
cat(sprintf("  %-12s  %-35s  %s\n", "taxon", "proposed_family", "reason"))
cat(strrep("-", 80), "\n")

proposals <- lapply(taxa, function(tx) {
  d <- diag_tbl[diag_tbl$taxon == tx, ]
  p <- propose(d)
  c(list(taxon = tx), p)
})

for (p in proposals) {
  d    <- diag_tbl[diag_tbl$taxon == p$taxon, ]
  flag <- if (d$n_zero == 0) "  *** NO ZEROS — ZI unidentifiable ***" else
          if (d$n_zero == 1) "  *** ONLY 1 ZERO ***" else
          if (d$zero_frac > 0.40) "  *** >40% ZEROS ***" else ""
  cat(sprintf("  %-12s  %-35s  %s%s\n", p$taxon, p$family, p$reason, flag))
}

cat("\n")
cat(strrep("=", 70), "\n")
cat("ACTION REQUIRED: review proposals, confirm or modify.\n")
cat("DO NOT proceed to fitting until families are approved.\n")
cat(strrep("=", 70), "\n")
cat("\n=== 14_rawrich_families_all.R DONE ===\n")
