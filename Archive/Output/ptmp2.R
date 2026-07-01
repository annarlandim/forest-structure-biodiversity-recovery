suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(here))
fit <- readRDS(here("Output/Models/ants_p_2.rds"))
pt <- fit$prior
cat("=== ants_p_2 prior table ===\n")
print(pt[, c("prior","class","resp"), drop=FALSE])
cat("\n=== ants_p_rr_2 prior table ===\n")
fit2 <- readRDS(here("Output/Models/ants_p_rr_2.rds"))
pt2 <- fit2$prior
print(pt2[, c("prior","class","resp"), drop=FALSE])
