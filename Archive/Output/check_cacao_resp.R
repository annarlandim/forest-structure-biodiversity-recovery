suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(here))
fit <- readRDS(here("Output/Models/ants_c_2.rds"))
pt <- fit$prior
cat("=== ants_c_2 prior table (class + resp) ===\n")
print(pt[, c("prior","class","resp"), drop=FALSE])
