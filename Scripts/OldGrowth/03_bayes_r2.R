##########################################################################
## Old-growth pipeline -- Step 2b: Bayesian R^2 per taxon/equation
## Same bayes_R2() convention as the main pipeline's 09B_full_outputs_rec.R,
## adapted for univariate (not multivariate) fits: no resp= needed.
##########################################################################

library(here)
library(dplyr)
library(purrr)
library(tibble)
library(brms)

ckpt_dir <- here("Output/OldGrowth/Step1_results/checkpoints")
out_dir  <- here("Output/OldGrowth/Step2_results")

taxa_in <- c("ants", "bats", "bees", "dbtl", "sbtl", "f_birds", "g_mmls", "moths")
# noc_insc excluded 2026-09-07 -- see Scripts/OldGrowth/01_family_form_calibration.R
rich_mediator_log <- c("g_mmls", "moths")
rich_family <- c(ants = "poisson", bats = "poisson", bees = "poisson",
                   dbtl = "poisson", sbtl = "poisson", f_birds = "poisson",
                   g_mmls = "poisson", moths = "poisson")

abund_ckpt <- setNames(paste0("abund_", taxa_in, "_negbinomial.rds"), taxa_in)
abund_ckpt["moths"] <- "abund_moths_negbinomial_regprior.rds"  # see 01_family_form_calibration.R
rich_ckpt <- setNames(
  ifelse(taxa_in %in% rich_mediator_log,
         paste0("rich_", taxa_in, "_logmediator.rds"),
         paste0("rich_", taxa_in, "_", rich_family[taxa_in], ".rds")),
  taxa_in
)

abund_fits <- setNames(lapply(abund_ckpt, function(f) readRDS(file.path(ckpt_dir, f))), taxa_in)
rich_fits  <- setNames(lapply(rich_ckpt,  function(f) readRDS(file.path(ckpt_dir, f))), taxa_in)

extract_r2 <- function(fit, taxon_name, equation_name) {
  r2 <- bayes_R2(fit)
  tibble(taxon = taxon_name, equation = equation_name,
         R2 = r2[1, "Estimate"], R2_lo = r2[1, "Q2.5"], R2_hi = r2[1, "Q97.5"])
}

r2_abund <- map_dfr(taxa_in, ~ extract_r2(abund_fits[[.x]], .x, "abundance"))
r2_rich  <- map_dfr(taxa_in, ~ extract_r2(rich_fits[[.x]],  .x, "richness"))

all_r2 <- bind_rows(r2_abund, r2_rich) %>% arrange(match(taxon, taxa_in), equation)

cat("=== Old-growth Bayesian R^2, all", length(taxa_in), "taxa, both equations ===\n")
print(as.data.frame(all_r2), digits = 3)

write.csv(all_r2, file.path(out_dir, "bayes_r2.csv"), row.names = FALSE)
saveRDS(all_r2, file.path(out_dir, "bayes_r2.rds"))

cat("\n\n#####################################################\n")
cat("OLD-GROWTH STEP 2b (Bayesian R^2) COMPLETE.\n")
cat("#####################################################\n")
