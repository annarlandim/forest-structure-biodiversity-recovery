setwd("C:/Users/arebe/Senckenberg Dropbox/Anna Rebello Landim/GitHub/HH_synthesis")
source("renv/activate.R")
library(here); library(dplyr)

resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))

# R_RegTime from full data_all (same logic as step 05)
data_all_rt <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))

make_ds <- function(treatments) {
  Map(function(df, nm) {
    df %>%
      rename(Plot_ID = plot) %>%
      left_join(exp_data06, by = "Plot_ID") %>%
      filter(!Plot_ID %in% c("PR35", "CR15")) %>%
      mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
      left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
      filter(Treatment2 %in% treatments)
  }, resp_data, names(resp_data))
}

ds_rec  <- make_ds(c("pasture regeneration early","pasture regeneration late",
                     "cacao regeneration early",  "cacao regeneration late"))
ds_recP <- make_ds(c("pasture regeneration early","pasture regeneration late"))
ds_recC <- make_ds(c("cacao regeneration early",  "cacao regeneration late"))
ds_og   <- make_ds(c("old-growth forest"))

# Sanity check sizes
cat("n per dataset (ants as representative):\n")
cat("  rec_combined:", nrow(ds_rec[["ants"]]),  "\n")
cat("  rec_pasture: ", nrow(ds_recP[["ants"]]), "\n")
cat("  rec_cacao:   ", nrow(ds_recC[["ants"]]), "\n")
cat("  og_only:     ", nrow(ds_og[["ants"]]),   "\n\n")

diag_taxon <- function(ds_list, ds_name, varname) {
  taxa <- names(ds_list)
  rows <- lapply(taxa, function(tx) {
    x <- ds_list[[tx]][[varname]]
    x <- x[!is.na(x)]
    n <- length(x)
    nz <- sum(x == 0)
    pct_z <- round(100 * nz / n, 1)
    mn <- mean(x); v <- var(x)
    vm <- if (mn > 0) round(v / mn, 2) else NA
    xnz <- x[x > 0]
    vm_nz <- if (length(xnz) > 1 && mean(xnz) > 0) round(var(xnz)/mean(xnz), 2) else NA
    phi    <- if (!is.na(vm)    && vm    > 1) round(mn       / (vm    - 1), 1) else NA
    phi_nz <- if (!is.na(vm_nz) && vm_nz > 1) round(mean(xnz)/ (vm_nz - 1), 1) else NA
    data.frame(dataset=ds_name, taxon=tx, var=varname,
               n=n, n_zeros=nz, pct_zeros=pct_z,
               vm_all=vm, phi_all=phi, vm_nz=vm_nz, phi_nz=phi_nz,
               stringsAsFactors=FALSE)
  })
  bind_rows(rows)
}

diag <- bind_rows(
  diag_taxon(ds_rec,  "rec_combined", "abundance"),
  diag_taxon(ds_rec,  "rec_combined", "raw_rich"),
  diag_taxon(ds_recP, "rec_pasture",  "abundance"),
  diag_taxon(ds_recP, "rec_pasture",  "raw_rich"),
  diag_taxon(ds_recC, "rec_cacao",    "abundance"),
  diag_taxon(ds_recC, "rec_cacao",    "raw_rich"),
  diag_taxon(ds_og,   "og_only",      "abundance"),
  diag_taxon(ds_og,   "og_only",      "raw_rich")
)

for (ds in c("rec_combined","rec_pasture","rec_cacao","og_only")) {
  for (v in c("abundance","raw_rich")) {
    sub <- diag[diag$dataset == ds & diag$var == v, ]
    cat(sprintf("\n=== %s | %s (n=%d) ===\n", ds, v, sub$n[1]))
    cat(sprintf("%-12s %3s %5s %6s  %6s %7s  %6s %7s\n",
                "taxon","n","n_zer","pct_z","vm_all","phi_all","vm_nz","phi_nz"))
    for (i in seq_len(nrow(sub))) {
      r <- sub[i, ]
      cat(sprintf("%-12s %3d %5d %6.1f  %6s %7s  %6s %7s\n",
                  r$taxon, r$n, r$n_zeros, r$pct_zeros,
                  if (is.na(r$vm_all))  "    NA" else sprintf("%6.2f", r$vm_all),
                  if (is.na(r$phi_all)) "     NA" else sprintf("%7.1f", r$phi_all),
                  if (is.na(r$vm_nz))   "    NA" else sprintf("%6.2f", r$vm_nz),
                  if (is.na(r$phi_nz))  "     NA" else sprintf("%7.1f", r$phi_nz)))
    }
  }
}
