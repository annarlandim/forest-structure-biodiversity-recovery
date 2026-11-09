## 45-plot structural equations: time (+ legacy). Horseshoe, same time forms as primary.
source("Scripts/Legacy/00_setup.R")
save_repro()

sd45 <- plot_data %>% rename(MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1)
stopifnot(nrow(sd45) == 45)
hs_struct <- c(prior(horseshoe(df = 3), class = "b", resp = "MeanIndex1"),
               prior(horseshoe(df = 3), class = "b", resp = "DeltaIndex1"))

# baseline (no legacy), identical code otherwise
f0 <- file.path(fit_dir, "fit_struct_nolegacy_hs.rds")
if (!file.exists(f0)) {
  fit0 <- brm(bf(MeanIndex1 ~ scale(log(R_RegTime)), family = gaussian()) +
                bf(DeltaIndex1 ~ scale(R_RegTime), family = gaussian()) + set_rescor(FALSE),
              data = sd45, prior = hs_struct, cores = 4, chains = 4,
              control = list(adapt_delta = 0.99, max_treedepth = 12),
              save_pars = save_pars(all = TRUE), seed = seed_struct + 1)
  saveRDS(fit0, f0)
}
f1 <- file.path(out_dir, "fit_struct_legacy.rds")
if (!file.exists(f1)) {
  fit1 <- brm(bf(MeanIndex1 ~ scale(log(R_RegTime)) + scale(Legacy01), family = gaussian()) +
                bf(DeltaIndex1 ~ scale(R_RegTime) + scale(Legacy01), family = gaussian()) +
                set_rescor(FALSE),
              data = sd45, prior = hs_struct, cores = 4, chains = 4,
              control = list(adapt_delta = 0.99, max_treedepth = 12),
              save_pars = save_pars(all = TRUE), seed = seed_struct)
  saveRDS(fit1, f1)
}
fit0 <- readRDS(f0); fit1 <- readRDS(f1)
print(fixef(fit1)); print(fit_diagnostics(fit1, "struct_legacy"))
