## Per-taxon hs_simp SEMs + legacy in all four equations. Resumable.
source("Scripts/Legacy/00_setup.R")
save_repro()

for (i in seq_len(nrow(taxa))) {
  dn <- taxa$data_name[i]; fn <- taxa$file_name[i]
  out <- file.path(fit_dir, paste0("fit_simp_sem_hs_rec_", fn, "_legacy.rds"))
  if (file.exists(out)) { message("skip ", fn); next }
  message(format(Sys.time()), " fitting ", fn)

  prim <- readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds")))
  d <- data_rec[[dn]]
  # data must match the primary fit's data exactly
  stopifnot(nrow(d) == nrow(prim$data),
            isTRUE(all.equal(sort(d$abundance), sort(prim$data$abundance))),
            isTRUE(all.equal(sort(d$raw_rich),  sort(prim$data$raw_rich))))

  add_leg <- function(resp) {
    fm <- prim$formula$forms[[resp]]
    bf(update(fm$formula, . ~ . + scale(Legacy01)), family = fm$family)
  }
  frm <- add_leg("MeanIndex1") + add_leg("DeltaIndex1") +
    add_leg("abundance") + add_leg("rawrich") + set_rescor(FALSE)

  pri <- hs_prior_biv
  if (fn == "moths") pri <- c(pri, prior(normal(2.5, 2), class = "shape", resp = "rawrich", lb = 0))
  ad <- if (fn == "gbirds") 0.999 else 0.99     # as in primary

  fit <- brm(frm, data = d, prior = pri, cores = 4, chains = 4,
             control = list(adapt_delta = ad, max_treedepth = 12),
             save_pars = save_pars(all = TRUE), seed = taxa$seed[i])
  saveRDS(fit, out)
  rm(fit, prim); gc()
}
message("ALL TAXA DONE ", format(Sys.time()))
