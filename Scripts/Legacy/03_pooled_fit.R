## Pooled hs_simp SEM (12B construction) + legacy in all four equations.
source("Scripts/Legacy/00_setup.R")
save_repro()

data_pooled <- bind_rows(data_rec) %>%
  group_by(group) %>%
  mutate(log_abund_s = as.numeric(scale(log(abundance + 1)))) %>%
  ungroup() %>%
  mutate(RegTime_s     = as.numeric(scale(R_RegTime)),
         MeanIndex1_s  = as.numeric(scale(MeanIndex1)),
         DeltaIndex1_s = as.numeric(scale(DeltaIndex1)),
         logRegTime_s  = as.numeric(scale(log(R_RegTime))),
         Legacy_s      = as.numeric(scale(Legacy01)))   # global, like other plot-level predictors

prim <- readRDS(prim_pool)
stopifnot(nrow(prim$data) == nrow(data_pooled))

bf_abund <- bf(abundance ~ MeanIndex1_s + Legacy_s + (1 + MeanIndex1_s + Legacy_s || group),
               shape ~ (1 | group), family = negbinomial())
bf_rich  <- bf(raw_rich ~ RegTime_s + DeltaIndex1_s + log_abund_s + Legacy_s +
                 (1 + RegTime_s + DeltaIndex1_s + log_abund_s + Legacy_s || group),
               shape ~ (1 | group), family = negbinomial())
bf_mean  <- bf(MeanIndex1  ~ logRegTime_s + Legacy_s, family = gaussian())
bf_delta <- bf(DeltaIndex1 ~ RegTime_s + Legacy_s,    family = gaussian())

shape_sd_prior <- c(
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "abundance"),
  prior(exponential(2), class = "sd", group = "group", dpar = "shape", resp = "rawrich"))
pri <- c(hs_prior_biv, shape_sd_prior)

out <- file.path(fit_dir, "fit_pooled_sem_hs_rec_simp_legacy.rds")
if (!file.exists(out)) {
  fit <- brm(bf_mean + bf_delta + bf_abund + bf_rich + set_rescor(FALSE),
             data = data_pooled, prior = pri, save_pars = save_pars(all = TRUE),
             cores = 4, chains = 4, iter = 4000, warmup = 2000,
             control = list(adapt_delta = 0.99, max_treedepth = 12), seed = seed_pooled)
  saveRDS(fit, out)
}
message("POOLED DONE ", format(Sys.time()))
