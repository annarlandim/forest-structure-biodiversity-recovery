suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(here))

# Extract abundance shape priors from saved _c_ (rr_rich_mn) winner models
# Winners from CSVs: bees=M1, dbtl=M3, ll_art=M4; all others=M2
cat("=== Cacao _c_ (rr_rich_mn) abundance shape priors ===\n")
nb_zinb <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths","sdlngs",
             "f_birds","g_birds","g_mmls")
winner_ids <- c(ants="2", bats="2", bees="1", dbtl="3", sbtl="2", frogs="2",
                ll_art="4", moths="2", sdlngs="2", f_birds="2", g_birds="2", g_mmls="2")
for (tx in nb_zinb) {
  w <- winner_ids[tx]
  path <- here::here(paste0("Output/Models/", tx, "_c_", w, ".rds"))
  if (!file.exists(path)) { cat(tx, ": MISSING (winner=M", w, ")\n"); next }
  fit <- readRDS(path)
  pt  <- fit$prior
  shape_row <- pt[pt$class == "shape" & pt$resp == "abundance", , drop=FALSE]
  if (nrow(shape_row) == 0) {
    # try without resp filter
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
