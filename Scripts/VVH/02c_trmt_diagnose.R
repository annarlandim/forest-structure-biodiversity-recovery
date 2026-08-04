library(here)
library(dplyr)
library(brms)
library(loo)

set.seed(1)
resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/exp_data.csv"))
global_rank <- exp_data %>%
  mutate(RegTime_r = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime_r) %>%
  mutate(R_RegTime = dense_rank(RegTime_r))
exp_data <- exp_data %>% left_join(global_rank %>% select(Plot_ID, R_RegTime), by = "Plot_ID")
exp_data <- exp_data %>% mutate(delta_vvh = if_else(Plot_ID %in% c("PA54", "PA58"), 0, delta_vvh))

trmt <- resp_data$trmt %>%
  rename(Plot_ID = plot) %>%
  left_join(exp_data %>% select(Plot_ID, Treatment2, RegTime, mean_vvh, delta_vvh, R_RegTime), by = "Plot_ID") %>%
  filter(!is.na(mean_vvh)) %>%
  filter(Treatment2 != "old-growth forest")

out_dir <- here("Output/VVH/Step2c_results/trmt_diagnostics")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

diag_row <- function(fit, name) {
  if (is.null(fit)) return(tibble::tibble(model = name, rhat_max = NA, divergences = NA, min_neff_ratio = NA))
  tibble::tibble(model = name, rhat_max = max(rhat(fit), na.rm = TRUE),
                 divergences = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]),
                 min_neff_ratio = min(neff_ratio(fit), na.rm = TRUE))
}

# ---- Abundance: linear vs quadratic R_RegTime ----
fit_abund_lin <- brm(bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh), family = zero_inflated_negbinomial()),
                      data = trmt, cores = 4, chains = 4, control = list(adapt_delta = 0.95),
                      save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
saveRDS(fit_abund_lin, file.path(out_dir, "abund_lin.rds"))

fit_abund_quad <- brm(bf(abundance ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + I(scale(R_RegTime)^2), family = zero_inflated_negbinomial()),
                       data = trmt, cores = 4, chains = 4, control = list(adapt_delta = 0.95),
                       save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
saveRDS(fit_abund_quad, file.path(out_dir, "abund_quad.rds"))

# ---- Richness: linear vs quadratic R_RegTime (mediator = settled log) ----
fit_rich_lin <- brm(bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1)), family = zero_inflated_poisson()),
                     data = trmt, cores = 4, chains = 4, control = list(adapt_delta = 0.95),
                     save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
saveRDS(fit_rich_lin, file.path(out_dir, "rich_lin.rds"))

fit_rich_quad <- brm(bf(raw_rich ~ scale(R_RegTime) + scale(mean_vvh) + scale(delta_vvh) + scale(log(abundance + 1)) + I(scale(R_RegTime)^2), family = zero_inflated_poisson()),
                      data = trmt, cores = 4, chains = 4, control = list(adapt_delta = 0.95),
                      save_pars = save_pars(all = TRUE), refresh = 0, silent = 2)
saveRDS(fit_rich_quad, file.path(out_dir, "rich_quad.rds"))

summary_tbl <- dplyr::bind_rows(
  diag_row(fit_abund_lin, "abund_lin"),
  diag_row(fit_abund_quad, "abund_quad"),
  diag_row(fit_rich_lin, "rich_lin"),
  diag_row(fit_rich_quad, "rich_quad")
)
cat("\n=== trmt: linear vs quadratic R_RegTime, individual convergence ===\n")
print(as.data.frame(summary_tbl))
saveRDS(summary_tbl, file.path(out_dir, "summary.rds"))

# try plain loo (no moment_match) to see if that alone is usable
cat("\n=== Attempting plain loo() (no moment_match) on each ===\n")
for (nm in c("fit_abund_lin", "fit_abund_quad", "fit_rich_lin", "fit_rich_quad")) {
  fit <- get(nm)
  res <- tryCatch(loo(fit), error = function(e) paste("FAILED:", conditionMessage(e)))
  cat(nm, ":\n")
  if (is.character(res)) {
    cat(" ", res, "\n")
  } else {
    print(res)
  }
}
