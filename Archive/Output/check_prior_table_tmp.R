suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(here))
fit <- readRDS(here("Output/Models/ants_p_2.rds"))
cat("Prior table (selected cols):\n")
pt <- fit$prior[, c("prior","class","resp","coef"), drop=FALSE]
print(pt)
