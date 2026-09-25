library(brms)
library(posterior)
library(dplyr)
library(purrr)
library(flextable)
library(officer)

# -------------------------------------------------------------
# 1. Helper: PER-PARAMETER Rhat/ESS from raw MCMC draws
#    (different from sampling-settings extraction used before)
# -------------------------------------------------------------
get_param_diagnostics <- function(fit) {
  draws <- as_draws_array(fit)
  summarise_draws(draws, "rhat", "ess_bulk", "ess_tail") %>%
    rename(raw_param = variable) %>%
    mutate(param = sub("^b_", "", raw_param)) %>%
    select(param, rhat, ess_bulk, ess_tail)
}

# -------------------------------------------------------------
# 2. Pooled model: join your existing beta/CrI/pd table with
#    freshly-extracted Rhat/ESS
# -------------------------------------------------------------
pooled_diag  <- get_param_diagnostics(fit_simp_hs)

pooled_table <- hs_pooled_simp %>%
  left_join(pooled_diag, by = "param") %>%
  mutate(taxon = "Across communities")

# -------------------------------------------------------------
# 3. Taxon-specific models: same join, looped over 13 taxa
# -------------------------------------------------------------
simp_hs <- simp_hs %>% filter(taxon != "nocinsc")
taxa    <- unique(simp_hs$taxon)

taxon_diag <- map_dfr(taxa, function(tx) {
  fit <- readRDS(here::here("Output", "Models", "Simp models raw rich - REC",
                            paste0("fit_simp_sem_hs_rec_", tx, ".rds")))
  get_param_diagnostics(fit) %>% mutate(taxon = tx)
})

taxon_table <- simp_hs %>%
  left_join(taxon_diag, by = c("param", "taxon"))

# -------------------------------------------------------------
# 4. Combine — check column names against your actual tables
#    before trusting this step (see note below)
# -------------------------------------------------------------
full_table <- bind_rows(pooled_table, taxon_table)

names(full_table)  # <-- run this first and confirm beta_std / pd / CrI
#     columns actually appear before formatting

taxon_labels <- c(
  ants     = "Ants",     bats     = "Bats",     bees     = "Bees",
  dbtl     = "Dung beetles",   sbtl     = "Saproxylic beetles",
  frogs    = "Frogs",    fbirds   = "Frugivorous birds",
  gbirds   = "Ground-dwelling birds",   gmmls    = "Ground mammals",
  llart    = "Leaf-litter arthropods", moths    = "Moths",
  sdlngs   = "Seedlings", trmt     = "Termites",
  Pooled   = "Pooled"
)

response_labels <- c(
  "abundance" = "Abundance",
  "rawrich"   = "Richness",
  "MeanIndex1"  = "Amount",
  "DeltaIndex1" = "Heterogeneity"
)



path_lookup <- c(
  "abundance_MeanIndex1_s"         = "Amount \u2192 Abundance",
  "abundance_scaleMeanIndex1"      = "Amount \u2192 Abundance",
  "rawrich_RegTime_s"              = "Time \u2192 Richness",
  "rawrich_scaleR_RegTime"         = "Time \u2192 Richness",
  "rawrich_DeltaIndex1_s"          = "Heterogeneity \u2192 Richness",
  "rawrich_scaleDeltaIndex1"       = "Heterogeneity \u2192 Richness",
  "rawrich_log_abund_s"            = "Abundance \u2192 Richness",
  "rawrich_scalelogabundanceP1"    = "Abundance \u2192 Richness",
  "MeanIndex1_scalelogR_RegTime"   = "Time \u2192 Amount",
  "DeltaIndex1_scaleR_RegTime"     = "Time \u2192 Heterogeneity",
  "rawrich_scaleabundance"         = "Abundance \u2192 Richness",
  "rawrich_IscaleabundanceE2"      = "Abundance\u00b2 \u2192 Richness"
)

final_table <- full_table %>%
  mutate(
    Model = ifelse(taxon %in% names(taxon_labels), taxon_labels[taxon], taxon),
    Path  = ifelse(param %in% names(path_lookup),
                   path_lookup[param],
                   paste0("UNMAPPED: ", param))
  ) %>%
  transmute(
    Model, Path,
    Beta       = round(beta_std, 2),
    CrI        = paste0("[", round(beta_std_lo, 2), ", ", round(beta_std_hi, 2), "]"),
    `pd (%)`   = round(pd * 100, 1),
    Rhat       = round(rhat, 2),
    `Bulk-ESS` = round(ess_bulk, 0),
    `Tail-ESS` = round(ess_tail, 0)
  )

final_table %>% filter(grepl("UNMAPPED", Path)) %>% distinct(Path)
unique(final_table$Path)

# sanity check before exporting
sum(is.na(final_table$Rhat))  # should be 0 (or explain any that aren't)

ft <- flextable(final_table) %>%
  autofit() %>%
  theme_booktabs() %>%
  align(align = "center", part = "all") %>%
  align(j = c("Model", "Path"), align = "left", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header")
ft
save_as_docx(ft, path = "Output/SupplementaryTable.docx")
