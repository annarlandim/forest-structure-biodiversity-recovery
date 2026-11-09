## Bayes R2, primary vs legacy-adjusted (same bayes_R2 call as 10B / 12B).
## Abundance + richness for all 13 taxa and the pooled model; structural
## equations (MeanIndex1, DeltaIndex1) from the ants fits only (45 plots).
source("Scripts/Legacy/00_setup.R")

r2_row <- function(fit, resp, label, model, equation) {
  r <- bayes_R2(fit, resp = resp)
  tibble(model = model, version = label, equation = equation,
         R2 = r[1, "Estimate"], R2_lower = r[1, "Q2.5"], R2_upper = r[1, "Q97.5"])
}
r2_fit <- function(fit, model, version, struct = FALSE) {
  out <- bind_rows(r2_row(fit, "abundance", version, model, "abundance"),
                   r2_row(fit, "rawrich",   version, model, "richness"))
  if (struct) out <- bind_rows(out,
    r2_row(fit, "MeanIndex1",  version, model, "MeanIndex1 (amount)"),
    r2_row(fit, "DeltaIndex1", version, model, "DeltaIndex1 (heterogeneity)"))
  out
}

res <- list()
for (fn in taxa$file_name) {
  message("R2: ", fn)
  res[[paste0(fn, "p")]] <- r2_fit(readRDS(file.path(prim_dir, paste0("fit_simp_sem_hs_rec_", fn, ".rds"))),
                                   fn, "primary", struct = fn == "ants")
  res[[paste0(fn, "l")]] <- r2_fit(readRDS(file.path(fit_dir, paste0("fit_simp_sem_hs_rec_", fn, "_legacy.rds"))),
                                   fn, "legacy", struct = fn == "ants")
}
res$pp <- r2_fit(readRDS(prim_pool), "POOLED", "primary")
res$pl <- r2_fit(readRDS(file.path(fit_dir, "fit_pooled_sem_hs_rec_simp_legacy.rds")), "POOLED", "legacy")

r2_long <- bind_rows(res)
write.csv(r2_long, file.path(out_dir, "r2_primary_and_legacy_long.csv"), row.names = FALSE)
r2_wide <- r2_long %>%
  pivot_wider(names_from = version, values_from = c(R2, R2_lower, R2_upper)) %>%
  mutate(delta_R2 = R2_legacy - R2_primary)
write.csv(r2_wide, file.path(out_dir, "r2_primary_vs_legacy.csv"), row.names = FALSE)
print(r2_wide, n = Inf)
