suppressPackageStartupMessages({ library(brms); library(here) })

cat("=== noc_insc/c/A saturated model ===\n")
f <- readRDS(here("Output/Models/noc_insc_c_1.rds"))
cat("Families:\n"); print(family(f))
cat("\nprior_summary:\n"); print(prior_summary(f))
