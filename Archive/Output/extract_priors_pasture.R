suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(here))

# Extract actual abundance shape priors from saved _p_ (rr_rich_mn) models
# All pasture rr_rich_mn winners = M2 (confirmed from CSVs)
cat("=== Pasture _p_ (rr_rich_mn) abundance shape priors ===\n")
nb_zinb <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
             "f_birds","g_birds","g_mmls","sdlngs")
for (tx in nb_zinb) {
  path <- here::here(paste0("Output/Models/", tx, "_p_2.rds"))
  if (!file.exists(path)) { cat(tx, ": MISSING\n"); next }
  fit <- readRDS(path)
  pt  <- fit$prior
  shape_row <- pt[pt$class == "shape" & pt$resp == "abundance", , drop=FALSE]
  if (nrow(shape_row) == 0) {
    # Try without resp filter (single-response model)
    shape_all <- pt[pt$class == "shape", , drop=FALSE]
    if (nrow(shape_all) > 0) {
      cat(sprintf("  %-12s = \"%s\"  [resp='%s']\n", tx, shape_all$prior[1], shape_all$resp[1]))
    } else {
      cat(sprintf("  %-12s = NULL  (no shape row)\n", tx))
    }
  } else {
    cat(sprintf("  %-12s = \"%s\"\n", tx, shape_row$prior[1]))
  }
}
