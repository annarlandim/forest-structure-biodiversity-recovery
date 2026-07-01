suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(here))

taxa <- c("bees","dbtl","sbtl","frogs","ll_art","moths","f_birds","g_birds","g_mmls","sdlngs")
# also check bees_a_1 since winner is M1 for bees
for (tx in taxa) {
  w <- if (tx == "bees") "1" else "2"
  path <- here::here(paste0("Output/Models/", tx, "_a_", w, ".rds"))
  if (!file.exists(path)) { cat(tx, ": MISSING\n"); next }
  fit <- readRDS(path)
  pt  <- fit$prior
  shape_row <- pt[pt$class == "shape" & pt$resp == "abundance", , drop=FALSE]
  if (nrow(shape_row) == 0) {
    cat(sprintf("  %-12s = NULL  # no shape row (class=shape, resp=abundance)\n", tx))
    # show all shape rows regardless of resp
    all_shape <- pt[pt$class == "shape", , drop=FALSE]
    if (nrow(all_shape) > 0) {
      cat("    [all shape rows:]"); print(all_shape[, c("prior","class","resp")])
    }
  } else {
    cat(sprintf("  %-12s = \"%s\"\n", tx, shape_row$prior[1]))
  }
}
