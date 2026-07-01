library(here)
r2 <- read.csv(here("Output/model_selection_07/step07_bayes_r2_allcells.csv"))
fixef <- read.csv(here("Output/model_selection_07/step07_fullmodel_fixef_allcells.csv"))
decomp <- read.csv(here("Output/model_selection_07/step07_decomposition_allcells.csv"))

View(fixef[fixef$step == 06 & fixef$subset == "og", ])
View(r2[r2$step == 06 & r2$subset == "og", ])


###############################################################################
## extract_restricted_dataall.R
## Extract fixef summaries and Bayes R² from restricted models for data_all
## subset only (step05, subset "a"), both sections A and B.
##
## File naming conventions (from step07_loop.R):
##   Section A (rr_rich_mn): <taxon>_a_R.rds      — skip ants, g_birds
##   Section B (raw_rich):   <taxon>_a_rr_R.rds   — all taxa
##
## Output:
##   Output/model_selection_07/restricted_dataall_fixef.csv
##   Output/model_selection_07/restricted_dataall_r2.csv
###############################################################################

suppressPackageStartupMessages({
  library(brms)
  library(here)
})

## ── Settings ─────────────────────────────────────────────────────────────────
model_dir <- here("Output/Models/restricted")
out_dir   <- here("Output/model_selection_07")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

taxa_all <- c("ants", "bact", "bats", "bees", "dbtl", "f_birds",
              "frogs", "g_birds", "g_mmls", "ll_art", "moths",
              "noc_insc", "sbtl", "sdlngs")

## Section A skips ants and g_birds (no rarefied richness model)
taxa_secA <- setdiff(taxa_all, c("ants", "g_birds"))

## ── Helpers ──────────────────────────────────────────────────────────────────
p_direction <- function(x) {
  pp <- mean(x > 0, na.rm = TRUE)
  max(pp, 1 - pp)
}

extract_fixef <- function(fit, taxon, section) {
  post  <- as.data.frame(fit)
  pars  <- names(post)
  # Keep only b_ parameters (fixed effects), drop lp__ and distributional
  b_pars <- pars[grepl("^b_", pars)]
  rows <- lapply(b_pars, function(p) {
    x <- post[[p]]
    data.frame(
      taxon       = taxon,
      subset      = "a",
      section     = section,
      param       = p,
      median      = median(x),
      q2.5        = quantile(x, 0.025),
      q97.5       = quantile(x, 0.975),
      P_direction = p_direction(x),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

extract_r2 <- function(fit, taxon, section) {
  r2 <- tryCatch(
    bayes_R2(fit, summary = TRUE),
    error = function(e) NULL
  )
  if (is.null(r2)) {
    cat("  WARNING: bayes_R2 failed for", taxon, "section", section, "\n")
    return(NULL)
  }
  # r2 is a matrix with one row per response
  r2df <- as.data.frame(r2)
  r2df$response <- rownames(r2df)
  r2df$taxon    <- taxon
  r2df$subset   <- "a"
  r2df$section  <- section
  r2df
}

## ── Main loop ────────────────────────────────────────────────────────────────
all_fixef <- list()
all_r2    <- list()

## Section A
cat("=== Section A (rr_rich_mn) ===\n")
for (tx in taxa_secA) {
  fname <- file.path(model_dir, paste0(tx, "_a_R.rds"))
  if (!file.exists(fname)) {
    cat("  MISSING:", fname, "\n")
    next
  }
  cat("  Loading", tx, "secA ...\n")
  fit <- readRDS(fname)
  gc()
  all_fixef[[paste0(tx, "_A")]] <- extract_fixef(fit, tx, "A")
  all_r2[[paste0(tx, "_A")]]    <- extract_r2(fit, tx, "A")
  rm(fit); gc()
}

## Section B
cat("\n=== Section B (raw_rich) ===\n")
for (tx in taxa_all) {
  fname <- file.path(model_dir, paste0(tx, "_a_rr_R.rds"))
  if (!file.exists(fname)) {
    cat("  MISSING:", fname, "\n")
    next
  }
  cat("  Loading", tx, "secB ...\n")
  fit <- readRDS(fname)
  gc()
  all_fixef[[paste0(tx, "_B")]] <- extract_fixef(fit, tx, "B")
  all_r2[[paste0(tx, "_B")]]    <- extract_r2(fit, tx, "B")
  rm(fit); gc()
}

## ── Write outputs ─────────────────────────────────────────────────────────────
fixef_out <- do.call(rbind, all_fixef)
r2_out    <- do.call(rbind, Filter(Negate(is.null), all_r2))

write.csv(fixef_out, file.path(out_dir, "restricted_dataall_fixef.csv"),
          row.names = FALSE)
write.csv(r2_out,    file.path(out_dir, "restricted_dataall_r2.csv"),
          row.names = FALSE)

cat("\n=== DONE ===\n")
cat("fixef rows:", nrow(fixef_out), "\n")
cat("r2 rows:   ", nrow(r2_out), "\n")
cat("Written to:", out_dir, "\n")

# All data:

# raw:

ants_full_raw_all <- readRDS("Output/Models/ants_a_rr_1.rds")
ants_full_raw_all <- add_criterion(ants_full_raw_all, "loo", moment_match = TRUE)
summary(ants_full_raw_all)

ants_raw_all <- readRDS("Output/Models/restricted/ants_a_rr_R.rds")
ants_raw_all <- add_criterion(ants_raw_all, "loo", moment_match = TRUE)
summary(ants_raw_all)
bayes_R2(ants_raw_all)

loo_compare(ants_raw_all, ants_full_raw_all)

bats_full_raw_all <- readRDS("Output/Models/bats_a_rr_1.rds")
bats_full_raw_all <- add_criterion(bats_full_raw_all, "loo", moment_match = TRUE)
summary(bats_full_raw_all)

bats_raw_all <- readRDS("Output/Models/restricted/bats_a_rr_R.rds")
bats_raw_all <- add_criterion(bats_raw_all, "loo", moment_match = TRUE)
summary(bats_raw_all)
bayes_R2(bats_raw_all)

loo_compare(bats_raw_all, bats_full_raw_all)

bact_full_raw_all <- readRDS("Output/Models/bact_a_rr_1.rds")
bact_full_raw_all <- add_criterion(bact_full_raw_all, "loo", moment_match = TRUE)
summary(bact_full_raw_all)

bact_raw_all <- readRDS("Output/Models/restricted/bact_a_rr_R.rds")
bact_raw_all <- add_criterion(bact_raw_all, "loo", moment_match = TRUE)
summary(bact_raw_all)
bayes_R2(bact_raw_all)

loo_compare(bact_raw_all, bact_full_raw_all)

bees_full_raw_all <- readRDS("Output/Models/bees_a_rr_1.rds")
bees_full_raw_all <- add_criterion(bees_full_raw_all, "loo", moment_match = TRUE)
summary(bees_full_raw_all)

bees_raw_all <- readRDS("Output/Models/restricted/bees_a_rr_R.rds")
bees_raw_all <- add_criterion(bees_raw_all, "loo", moment_match = TRUE)
summary(bees_raw_all)
bayes_R2(bees_raw_all)

loo_rawrich_restricted <- loo(bees_raw_all, resp = "rawrich")
loo_rawrich_saturated  <- loo(bees_full_raw_all, resp = "rawrich")

loo_compare(loo_rawrich_restricted, loo_rawrich_saturated)

loo_compare(bees_raw_all, bees_full_raw_all)

dbtl_full_raw_all <- readRDS("Output/Models/dbtl_a_rr_1.rds")
dbtl_full_raw_all <- add_criterion(dbtl_full_raw_all, "loo", moment_match = TRUE)
summary(dbtl_full_raw_all)

dbtl_raw_all <- readRDS("Output/Models/restricted/dbtl_a_rr_R.rds")
dbtl_raw_all <- add_criterion(dbtl_raw_all, "loo", moment_match = TRUE)
summary(dbtl_raw_all)
bayes_R2(dbtl_raw_all)

loo_compare(dbtl_raw_all, dbtl_full_raw_all)

sbtl_full_raw_all <- readRDS("Output/Models/sbtl_a_rr_1.rds")
sbtl_full_raw_all <- add_criterion(sbtl_full_raw_all, "loo", moment_match = TRUE)
summary(sbtl_full_raw_all)

sbtl_raw_all <- readRDS("Output/Models/restricted/sbtl_a_rr_R.rds")
sbtl_raw_all <- add_criterion(sbtl_raw_all, "loo", moment_match = TRUE)
summary(sbtl_raw_all)
bayes_R2(sbtl_raw_all)

loo_compare(sbtl_raw_all, sbtl_full_raw_all)

frogs_full_raw_all <- readRDS("Output/Models/frogs_a_rr_1.rds")
frogs_full_raw_all <- add_criterion(frogs_full_raw_all, "loo", moment_match = TRUE)
summary(frogs_full_raw_all)

frogs_raw_all <- readRDS("Output/Models/restricted/frogs_a_rr_R.rds")
frogs_raw_all <- add_criterion(frogs_raw_all, "loo", moment_match = TRUE)
summary(frogs_raw_all)
bayes_R2(frogs_raw_all)

loo_compare(frogs_raw_all, frogs_full_raw_all)

fbirds_full_raw_all <- readRDS("Output/Models/f_birds_a_rr_1.rds")
fbirds_full_raw_all <- add_criterion(fbirds_full_raw_all, "loo", moment_match = TRUE)
summary(fbirds_full_raw_all)

fbirds_raw_all <- readRDS("Output/Models/restricted/f_birds_a_rr_R.rds")
fbirds_raw_all <- add_criterion(fbirds_raw_all, "loo", moment_match = TRUE)
summary(fbirds_raw_all)
bayes_R2(fbirds_raw_all)

loo_compare(fbirds_raw_all, fbirds_full_raw_all)

gbirds_full_raw_all <- readRDS("Output/Models/g_birds_a_rr_1.rds")
gbirds_full_raw_all <- add_criterion(gbirds_full_raw_all, "loo", moment_match = TRUE)
summary(gbirds_full_raw_all)

gbirds_raw_all <- readRDS("Output/Models/restricted/g_birds_a_rr_R.rds")
gbirds_raw_all <- add_criterion(gbirds_raw_all, "loo", moment_match = TRUE)
summary(gbirds_raw_all)
bayes_R2(gbirds_raw_all)

loo_compare(gbirds_raw_all, gbirds_full_raw_all)

gmmls_full_raw_all <- readRDS("Output/Models/g_mmls_a_rr_1.rds")
gmmls_full_raw_all <- add_criterion(gmmls_full_raw_all, "loo", moment_match = TRUE)
summary(gmmls_full_raw_all)

gmmls_raw_all <- readRDS("Output/Models/restricted/g_mmls_a_rr_R.rds")
gmmls_raw_all <- add_criterion(gmmls_raw_all, "loo", moment_match = TRUE)
summary(gmmls_raw_all)
bayes_R2(gmmls_raw_all)

loo_compare(gmmls_raw_all, gmmls_full_raw_all)

moths_full_raw_all <- readRDS("Output/Models/moths_a_rr_1.rds")
moths_full_raw_all <- add_criterion(moths_full_raw_all, "loo", moment_match = TRUE)
summary(moths_full_raw_all)

moths_raw_all <- readRDS("Output/Models/restricted/moths_a_rr_R.rds")
moths_raw_all <- add_criterion(moths_raw_all, "loo", moment_match = TRUE)
summary(moths_raw_all)
bayes_R2(moths_raw_all)

loo_compare(moths_raw_all, moths_full_raw_all)

llart_full_raw_all <- readRDS("Output/Models/ll_art_a_rr_1.rds")
llart_full_raw_all <- add_criterion(llart_full_raw_all, "loo", moment_match = TRUE)
summary(llart_full_raw_all)

llart_raw_all <- readRDS("Output/Models/restricted/ll_art_a_rr_R.rds")
llart_raw_all <- add_criterion(llart_raw_all, "loo", moment_match = TRUE)
summary(llart_raw_all)
bayes_R2(llart_raw_all)

loo_compare(llart_raw_all, llart_full_raw_all)

nocin_full_raw_all <- readRDS("Output/Models/noc_insc_a_rr_1.rds")
nocin_full_raw_all <- add_criterion(nocin_full_raw_all, "loo", moment_match = TRUE)
summary(nocin_full_raw_all)

nocin_raw_all <- readRDS("Output/Models/restricted/noc_insc_a_rr_R.rds")
nocin_raw_all <- add_criterion(nocin_raw_all, "loo", moment_match = TRUE)
summary(nocin_raw_all)
bayes_R2(nocin_raw_all)

loo_compare(nocin_raw_all, nocin_full_raw_all)

sdlngs_full_raw_all <- readRDS("Output/Models/sdlngs_a_rr_1.rds")
sdlngs_full_raw_all <- add_criterion(sdlngs_full_raw_all, "loo", moment_match = TRUE)
summary(sdlngs_full_raw_all)

sdlngs_raw_all <- brm(
  bf(MeanIndex1  ~ R_RegTime_s) +
    bf(DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance   ~ MeanIndex1_s) +
    bf(raw_rich    ~ R_RegTime_s + DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_all$sdlngs,
  family = list(gaussian(), gaussian(), zero_inflated_negbinomial(), negbinomial()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = MeanIndex1),
    prior(exponential(1),  class = sigma, resp = MeanIndex1),
    prior(normal(0, 1),    class = b,     resp = DeltaIndex1),
    prior(exponential(1),  class = sigma, resp = DeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 1.01),  class = shape, resp = abundance),
    prior(beta(1, 1),      class = zi,    resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rawrich),
    prior(gamma(2, 0.40),  class = shape, resp = rawrich)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
sdlngs_raw_all <- add_criterion(sdlngs_raw_all, "loo", moment_match = TRUE)
summary(sdlngs_raw_all)
bayes_R2(sdlngs_raw_all)

loo_compare(sdlngs_raw_all, sdlngs_full_raw_all)

# rarified:

ants_full_rar_all <- readRDS("Output/Models/ants_a_1.rds")
ants_full_rar_all <- add_criterion(ants_full_rar_all, "loo", moment_match = TRUE)
summary(ants_full_rar_all)

ants_rar_all <- brm(
  bf(MeanIndex1  ~ R_RegTime_s) +
    bf(DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance   ~ MeanIndex1_s) +
    bf(rr_rich_mn  ~ R_RegTime_s + DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_all$ants,
  family = list(gaussian(), gaussian(), poisson(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = MeanIndex1),
    prior(exponential(1),  class = sigma, resp = MeanIndex1),
    prior(normal(0, 1),    class = b,     resp = DeltaIndex1),
    prior(exponential(1),  class = sigma, resp = DeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(3),  class = sigma, resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
ants_rar_all <- add_criterion(ants_rar_all, "loo", moment_match = TRUE)
summary(ants_rar_all)
bayes_R2(ants_rar_all)

loo_compare(ants_rar_all, ants_full_rar_all)

bats_full_rar_all <- readRDS("Output/Models/bats_a_1.rds")
bats_full_rar_all <- add_criterion(bats_full_rar_all, "loo", moment_match = TRUE)
summary(bats_full_rar_all)

bats_rar_all <- readRDS("Output/Models/restricted/bats_a_R.rds")
bats_rar_all <- add_criterion(bats_rar_all, "loo", moment_match = TRUE)
summary(bats_rar_all)
bayes_R2(bats_rar_all)

loo_compare(bats_rar_all, bats_full_rar_all)

bact_full_rar_all <- readRDS("Output/Models/bact_a_1.rds")
bact_full_rar_all <- add_criterion(bact_full_rar_all, "loo", moment_match = TRUE)
summary(bact_full_rar_all)

bact_rar_all <- readRDS("Output/Models/restricted/bact_a_R.rds")
bact_rar_all <- add_criterion(bact_rar_all, "loo", moment_match = TRUE)
summary(bact_rar_all)
bayes_R2(bact_rar_all)

loo_compare(bact_rar_all, bact_full_rar_all)

bees_full_rar_all <- readRDS("Output/Models/bees_a_1.rds")
bees_full_rar_all <- add_criterion(bees_full_rar_all, "loo", moment_match = TRUE)
summary(bees_full_rar_all)

bees_rar_all <- readRDS("Output/Models/restricted/bees_a_R.rds")
bees_rar_all <- add_criterion(bees_rar_all, "loo", moment_match = TRUE)
summary(bees_rar_all)
bayes_R2(bees_rar_all)

loo_compare(bees_rar_all, bees_full_rar_all)

dbtl_full_rar_all <- readRDS("Output/Models/dbtl_a_1.rds")
dbtl_full_rar_all <- add_criterion(dbtl_full_rar_all, "loo", moment_match = TRUE)
summary(dbtl_full_rar_all)

dbtl_rar_all <- readRDS("Output/Models/restricted/dbtl_a_R.rds")
dbtl_rar_all <- add_criterion(dbtl_rar_all, "loo", moment_match = TRUE)
summary(dbtl_rar_all)
bayes_R2(dbtl_rar_all)

loo_compare(dbtl_rar_all, dbtl_full_rar_all)

sbtl_full_rar_all <- readRDS("Output/Models/sbtl_a_1.rds")
sbtl_full_rar_all <- add_criterion(sbtl_full_rar_all, "loo", moment_match = TRUE)
summary(sbtl_full_rar_all)

sbtl_rar_all <- readRDS("Output/Models/restricted/sbtl_a_R.rds")
sbtl_rar_all <- add_criterion(sbtl_rar_all, "loo", moment_match = TRUE)
summary(sbtl_rar_all)
bayes_R2(sbtl_rar_all)

loo_compare(sbtl_rar_all, sbtl_full_rar_all)

frogs_full_rar_all <- readRDS("Output/Models/frogs_a_1.rds")
frogs_full_rar_all <- add_criterion(frogs_full_rar_all, "loo", moment_match = TRUE)
summary(frogs_full_rar_all)

frogs_rar_all <- readRDS("Output/Models/restricted/frogs_a_R.rds")
frogs_rar_all <- add_criterion(frogs_rar_all, "loo", moment_match = TRUE)
summary(frogs_rar_all)
bayes_R2(frogs_rar_all)

loo_compare(frogs_rar_all, frogs_full_rar_all)

fbirds_full_rar_all <- readRDS("Output/Models/f_birds_a_1.rds")
fbirds_full_rar_all <- add_criterion(fbirds_full_rar_all, "loo", moment_match = TRUE)
summary(fbirds_full_rar_all)

fbirds_rar_all <- readRDS("Output/Models/restricted/f_birds_a_R.rds")
fbirds_rar_all <- add_criterion(fbirds_rar_all, "loo", moment_match = TRUE)
summary(fbirds_rar_all)
bayes_R2(fbirds_rar_all)

loo_compare(fbirds_rar_all, fbirds_full_rar_all)

gbirds_full_rar_all <- readRDS("Output/Models/g_birds_a_1.rds")
gbirds_full_rar_all <- add_criterion(gbirds_full_rar_all, "loo", moment_match = TRUE)
summary(gbirds_full_rar_all)

gbirds_rar_all <- brm(
  bf(MeanIndex1  ~ R_RegTime_s) +
    bf(DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance   ~ MeanIndex1_s) +
    bf(rr_rich_mn  ~ R_RegTime_s + DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_all$g_birds,
  family = list(gaussian(), gaussian(), zero_inflated_negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = MeanIndex1),
    prior(exponential(1),  class = sigma, resp = MeanIndex1),
    prior(normal(0, 1),    class = b,     resp = DeltaIndex1),
    prior(exponential(1),  class = sigma, resp = DeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 2.02),  class = shape, resp = abundance),
    prior(beta(1, 1),      class = zi,    resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(3),  class = sigma, resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
gbirds_rar_all <- add_criterion(gbirds_rar_all, "loo", moment_match = TRUE)
summary(gbirds_rar_all)
bayes_R2(gbirds_rar_all)

loo_compare(gbirds_rar_all, gbirds_full_rar_all)

gmmls_full_rar_all <- readRDS("Output/Models/g_mmls_a_1.rds")
gmmls_full_rar_all <- add_criterion(gmmls_full_rar_all, "loo", moment_match = TRUE)
summary(gmmls_full_rar_all)

gmmls_rar_all <- readRDS("Output/Models/restricted/g_mmls_a_R.rds")
gmmls_rar_all <- add_criterion(gmmls_rar_all, "loo", moment_match = TRUE)
summary(gmmls_rar_all)
bayes_R2(gmmls_rar_all)

loo_compare(gmmls_rar_all, gmmls_full_rar_all)

moths_full_rar_all <- readRDS("Output/Models/moths_a_1.rds")
moths_full_rar_all <- add_criterion(moths_full_rar_all, "loo", moment_match = TRUE)
summary(moths_full_rar_all)

moths_rar_all <- readRDS("Output/Models/restricted/moths_a_R.rds")
moths_rar_all <- add_criterion(moths_rar_all, "loo", moment_match = TRUE)
summary(moths_rar_all)
bayes_R2(moths_rar_all)

loo_compare(moths_rar_all, moths_full_rar_all)

llart_full_rar_all <- readRDS("Output/Models/ll_art_a_1.rds")
llart_full_rar_all <- add_criterion(llart_full_rar_all, "loo", moment_match = TRUE)
summary(llart_full_rar_all)

llart_rar_all <- readRDS("Output/Models/restricted/ll_art_a_R.rds")
llart_rar_all <- add_criterion(llart_rar_all, "loo", moment_match = TRUE)
summary(llart_rar_all)
bayes_R2(llart_rar_all)

loo_compare(llart_rar_all, llart_full_rar_all)

nocin_full_rar_all <- readRDS("Output/Models/noc_insc_a_1.rds")
nocin_full_rar_all <- add_criterion(nocin_full_rar_all, "loo", moment_match = TRUE)
summary(nocin_full_rar_all)

nocin_rar_all <- readRDS("Output/Models/restricted/noc_insc_a_R.rds")
nocin_rar_all <- add_criterion(nocin_rar_all, "loo", moment_match = TRUE)
summary(nocin_rar_all)
bayes_R2(nocin_rar_all)

loo_compare(nocin_rar_all, nocin_full_rar_all)

sdlngs_full_rar_all <- readRDS("Output/Models/sdlngs_a_1.rds")
sdlngs_full_rar_all <- add_criterion(sdlngs_full_rar_all, "loo", moment_match = TRUE)
summary(sdlngs_full_rar_all)

sdlngs_rar_all <- brm(
  bf(MeanIndex1  ~ R_RegTime_s) +
    bf(DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance   ~ MeanIndex1_s) +
    bf(rr_rich_mn  ~ R_RegTime_s + DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_all$sdlngs,  # check this matches your sdlngs data object name
  family = list(gaussian(), gaussian(), zero_inflated_negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = MeanIndex1),
    prior(exponential(1),  class = sigma, resp = MeanIndex1),
    prior(normal(0, 1),    class = b,     resp = DeltaIndex1),
    prior(exponential(1),  class = sigma, resp = DeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 1.02),  class = shape, resp = abundance),
    prior(beta(1, 1),      class = zi,    resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(3),  class = sigma, resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
sdlngs_rar_all <- add_criterion(sdlngs_rar_all, "loo", moment_match = TRUE)
summary(sdlngs_rar_all)
bayes_R2(sdlngs_rar_all)

loo_compare(sdlngs_rar_all, sdlngs_full_rar_all)

# Rec data:

# raw:

ants_full_raw_rec <- readRDS("Output/Models_06/ants_rec_rr_1.rds")
ants_full_raw_rec <- add_criterion(ants_full_raw_rec, "loo", moment_match = TRUE)
summary(ants_full_raw_rec)

ants_raw_rec <- readRDS("Output/Models/restricted/ants_rec_rr_R.rds")
ants_raw_rec <- add_criterion(ants_raw_rec, "loo", moment_match = TRUE)
summary(ants_raw_rec)
bayes_R2(ants_raw_rec)

loo_compare(ants_raw_rec, ants_full_raw_rec)

bats_full_raw_rec <- readRDS("Output/Models_06/bats_rec_rr_1.rds")
bats_full_raw_rec <- add_criterion(bats_full_raw_rec, "loo", moment_match = TRUE)
summary(bats_full_raw_rec)

bats_raw_rec <- readRDS("Output/Models/restricted/bats_rec_rr_R.rds")
bats_raw_rec <- add_criterion(bats_raw_rec, "loo", moment_match = TRUE)
summary(bats_raw_rec)
bayes_R2(bats_raw_rec)

loo_compare(bats_raw_rec, bats_full_raw_rec)

bact_full_raw_rec <- readRDS("Output/Models_06/bact_rec_rr_1.rds")
bact_full_raw_rec <- add_criterion(bact_full_raw_rec, "loo", moment_match = TRUE)
summary(bact_full_raw_rec)

bact_raw_rec <- readRDS("Output/Models/restricted/bact_rec_rr_R.rds")
bact_raw_rec <- add_criterion(bact_raw_rec, "loo", moment_match = TRUE)
summary(bact_raw_rec)
bayes_R2(bact_raw_rec)

loo_compare(bact_raw_rec, bact_full_raw_rec)

bees_full_raw_rec <- readRDS("Output/Models_06/bees_rec_rr_1.rds")
bees_full_raw_rec <- add_criterion(bees_full_raw_rec, "loo", moment_match = TRUE)
summary(bees_full_raw_rec)

bees_raw_rec <- readRDS("Output/Models/restricted/bees_rec_rr_R.rds")
bees_raw_rec <- add_criterion(bees_raw_rec, "loo", moment_match = TRUE)
summary(bees_raw_rec)
bayes_R2(bees_raw_rec)

loo_compare(bees_raw_rec, bees_full_raw_rec)

dbtl_full_raw_rec <- readRDS("Output/Models_06/dbtl_rec_rr_1.rds")
dbtl_full_raw_rec <- add_criterion(dbtl_full_raw_rec, "loo", moment_match = TRUE)
summary(dbtl_full_raw_rec)

dbtl_raw_rec <- readRDS("Output/Models/restricted/dbtl_rec_rr_R.rds")
dbtl_raw_rec <- add_criterion(dbtl_raw_rec, "loo", moment_match = TRUE)
summary(dbtl_raw_rec)
bayes_R2(dbtl_raw_rec)

loo_compare(dbtl_raw_rec, dbtl_full_raw_rec)

sbtl_full_raw_rec <- readRDS("Output/Models_06/sbtl_rec_rr_1.rds")
sbtl_full_raw_rec <- add_criterion(sbtl_full_raw_rec, "loo", moment_match = TRUE)
summary(sbtl_full_raw_rec)

sbtl_raw_rec <- readRDS("Output/Models/restricted/sbtl_rec_rr_R.rds")
sbtl_raw_rec <- add_criterion(sbtl_raw_rec, "loo", moment_match = TRUE)
summary(sbtl_raw_rec)
bayes_R2(sbtl_raw_rec)

loo_compare(sbtl_raw_rec, sbtl_full_raw_rec)

frogs_full_raw_rec <- readRDS("Output/Models_06/frogs_rec_rr_1.rds")
frogs_full_raw_rec <- add_criterion(frogs_full_raw_rec, "loo", moment_match = TRUE)
summary(frogs_full_raw_rec)

frogs_raw_rec <- readRDS("Output/Models/restricted/frogs_rec_rr_R.rds")
frogs_raw_rec <- add_criterion(frogs_raw_rec, "loo", moment_match = TRUE)
summary(frogs_raw_rec)
bayes_R2(frogs_raw_rec)

loo_compare(frogs_raw_rec, frogs_full_raw_rec)

fbirds_full_raw_rec <- readRDS("Output/Models_06/f_birds_rec_rr_1.rds")
fbirds_full_raw_rec <- add_criterion(fbirds_full_raw_rec, "loo", moment_match = TRUE)
summary(fbirds_full_raw_rec)

fbirds_raw_rec <- readRDS("Output/Models/restricted/f_birds_rec_rr_R.rds")
fbirds_raw_rec <- add_criterion(fbirds_raw_rec, "loo", moment_match = TRUE)
summary(fbirds_raw_rec)
bayes_R2(fbirds_raw_rec)

loo_compare(fbirds_raw_rec, fbirds_full_raw_rec)

gbirds_full_raw_rec <- readRDS("Output/Models_06/g_birds_rec_rr_1.rds")
gbirds_full_raw_rec <- add_criterion(gbirds_full_raw_rec, "loo", moment_match = TRUE)
summary(gbirds_full_raw_rec)

gbirds_raw_rec <- readRDS("Output/Models/restricted/g_birds_rec_rr_R.rds")
gbirds_raw_rec <- add_criterion(gbirds_raw_rec, "loo", moment_match = TRUE)
summary(gbirds_raw_rec)
bayes_R2(gbirds_raw_rec)

loo_compare(gbirds_raw_rec, gbirds_full_raw_rec)

gmmls_full_raw_rec <- readRDS("Output/Models_06/g_mmls_rec_rr_1.rds")
gmmls_full_raw_rec <- add_criterion(gmmls_full_raw_rec, "loo", moment_match = TRUE)
summary(gmmls_full_raw_rec)

gmmls_raw_rec <- readRDS("Output/Models/restricted/g_mmls_rec_rr_R.rds")
gmmls_raw_rec <- add_criterion(gmmls_raw_rec, "loo", moment_match = TRUE)
summary(gmmls_raw_rec)
bayes_R2(gmmls_raw_rec)

loo_compare(gmmls_raw_rec, gmmls_full_raw_rec)

moths_full_raw_rec <- readRDS("Output/Models_06/moths_rec_rr_1.rds")
moths_full_raw_rec <- add_criterion(moths_full_raw_rec, "loo", moment_match = TRUE)
summary(moths_full_raw_rec)

moths_raw_rec <- readRDS("Output/Models/restricted/moths_rec_rr_R.rds")
moths_raw_rec <- add_criterion(moths_raw_rec, "loo", moment_match = TRUE)
summary(moths_raw_rec)
bayes_R2(moths_raw_rec)

loo_compare(moths_raw_rec, moths_full_raw_rec)

llart_full_raw_rec <- readRDS("Output/Models_06/ll_art_rec_rr_1.rds")
llart_full_raw_rec <- add_criterion(llart_full_raw_rec, "loo", moment_match = TRUE)
summary(llart_full_raw_rec)

llart_raw_rec <- readRDS("Output/Models/restricted/ll_art_rec_rr_R.rds")
llart_raw_rec <- add_criterion(llart_raw_rec, "loo", moment_match = TRUE)
summary(llart_raw_rec)
bayes_R2(llart_raw_rec)

loo_compare(llart_raw_rec, llart_full_raw_rec)

nocin_full_raw_rec <- readRDS("Output/Models_06/noc_insc_rec_rr_1.rds")
nocin_full_raw_rec <- add_criterion(nocin_full_raw_rec, "loo", moment_match = TRUE)
summary(nocin_full_raw_rec)

nocin_raw_rec <- readRDS("Output/Models/restricted/noc_insc_rec_rr_R.rds")
nocin_raw_rec <- add_criterion(nocin_raw_rec, "loo", moment_match = TRUE)
summary(nocin_raw_rec)
bayes_R2(nocin_raw_rec)

loo_compare(nocin_raw_rec, nocin_full_raw_rec)

sdlngs_full_raw_rec <- readRDS("Output/Models_06/sdlngs_rec_rr_1.rds")
sdlngs_full_raw_rec <- add_criterion(sdlngs_full_raw_rec, "loo", moment_match = TRUE)
summary(sdlngs_full_raw_rec)

sdlngs_raw_rec <- brm(
  bf(Rec_MeanIndex1  ~ R_RegTime_s) +
    bf(Rec_DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance       ~ Rec_MeanIndex1_s) +
    bf(raw_rich        ~ R_RegTime_s + Rec_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_rec$sdlngs,
  family = list(gaussian(), gaussian(), negbinomial(), negbinomial()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = RecMeanIndex1),
    prior(exponential(1),  class = sigma, resp = RecMeanIndex1),
    prior(normal(0, 1),    class = b,     resp = RecDeltaIndex1),
    prior(exponential(1),  class = sigma, resp = RecDeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 1.12),  class = shape, resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rawrich),
    prior(gamma(2, 0.25),  class = shape, resp = rawrich)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
sdlngs_raw_rec <- add_criterion(sdlngs_raw_rec, "loo", moment_match = TRUE)
summary(sdlngs_raw_rec)
bayes_R2(sdlngs_raw_rec)

loo_compare(sdlngs_raw_all, sdlngs_full_raw_all)

# rarified:

ants_full_rar_rec <- readRDS("Output/Models_06/ants_rec_1.rds")
ants_full_rar_rec <- add_criterion(ants_full_rar_rec, "loo", moment_match = TRUE)
summary(ants_full_rar_rec)

ants_rar_rec <- brm(
  bf(Rec_MeanIndex1  ~ R_RegTime_s) +
    bf(Rec_DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance       ~ Rec_MeanIndex1_s) +
    bf(rr_rich_mn      ~ R_RegTime_s + Rec_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_rec$ants,
  family = list(gaussian(), gaussian(), negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = RecMeanIndex1),
    prior(exponential(1),  class = sigma, resp = RecMeanIndex1),
    prior(normal(0, 1),    class = b,     resp = RecDeltaIndex1),
    prior(exponential(1),  class = sigma, resp = RecDeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 0.07),  class = shape, resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(3),  class = sigma, resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
ants_rar_rec <- add_criterion(ants_rar_rec, "loo", moment_match = TRUE)
summary(ants_rar_rec)
bayes_R2(ants_rar_rec)

loo_compare(ants_rar_rec, ants_full_rar_rec)

bats_full_rar_rec <- readRDS("Output/Models_06/bats_rec_1.rds")
bats_full_rar_rec <- add_criterion(bats_full_rar_rec, "loo", moment_match = TRUE)
summary(bats_full_rar_rec)

bats_rar_rec <- readRDS("Output/Models/restricted/bats_rec_R.rds")
bats_rar_rec <- add_criterion(bats_rar_rec, "loo", moment_match = TRUE)
summary(bats_rar_rec)
bayes_R2(bats_rar_rec)

loo_compare(bats_rar_rec, bats_full_rar_rec)

bact_full_rar_rec <- readRDS("Output/Models_06/bact_rec_1.rds")
bact_full_rar_rec <- add_criterion(bact_full_rar_rec, "loo", moment_match = TRUE)
summary(bact_full_rar_rec)

bact_rar_rec <- readRDS("Output/Models/restricted/bact_rec_R.rds")
bact_rar_rec <- add_criterion(bact_rar_rec, "loo", moment_match = TRUE)
summary(bact_rar_rec)
bayes_R2(bact_rar_rec)

loo_compare(bact_rar_rec, bact_full_rar_rec)

bees_full_rar_rec <- readRDS("Output/Models_06/bees_rec_1.rds")
bees_full_rar_rec <- add_criterion(bees_full_rar_rec, "loo", moment_match = TRUE)
summary(bees_full_rar_rec)

bees_rar_rec <- readRDS("Output/Models/restricted/bees_rec_R.rds")
bees_rar_rec <- add_criterion(bees_rar_rec, "loo", moment_match = TRUE)
summary(bees_rar_rec)
bayes_R2(bees_rar_rec)

loo_compare(bees_rar_rec, bees_full_rar_rec)

dbtl_full_rar_rec <- readRDS("Output/Models_06/dbtl_rec_1.rds")
dbtl_full_rar_rec <- add_criterion(dbtl_full_rar_rec, "loo", moment_match = TRUE)
summary(dbtl_full_rar_rec)

dbtl_rar_rec <- readRDS("Output/Models/restricted/dbtl_rec_R.rds")
dbtl_rar_rec <- add_criterion(dbtl_rar_rec, "loo", moment_match = TRUE)
summary(dbtl_rar_rec)
bayes_R2(dbtl_rar_rec)

loo_compare(dbtl_rar_rec, dbtl_full_rar_rec)

sbtl_full_rar_rec <- readRDS("Output/Models_06/sbtl_rec_1.rds")
sbtl_full_rar_rec <- add_criterion(sbtl_full_rar_rec, "loo", moment_match = TRUE)
summary(sbtl_full_rar_rec)

sbtl_rar_rec <- readRDS("Output/Models/restricted/sbtl_rec_R.rds")
sbtl_rar_rec <- add_criterion(sbtl_rar_rec, "loo", moment_match = TRUE)
summary(sbtl_rar_rec)
bayes_R2(sbtl_rar_rec)

loo_compare(sbtl_rar_rec, sbtl_full_rar_rec)

frogs_full_rar_rec <- readRDS("Output/Models_06/frogs_rec_1.rds")
frogs_full_rar_rec <- add_criterion(frogs_full_rar_rec, "loo", moment_match = TRUE)
summary(frogs_full_rar_rec)

frogs_rar_rec <- readRDS("Output/Models/restricted/frogs_rec_R.rds")
frogs_rar_rec <- add_criterion(frogs_rar_rec, "loo", moment_match = TRUE)
summary(frogs_rar_rec)
bayes_R2(frogs_rar_rec)

loo_compare(frogs_rar_rec, frogs_full_rar_rec)

fbirds_full_rar_rec <- readRDS("Output/Models_06/f_birds_rec_1.rds")
fbirds_full_rar_rec <- add_criterion(fbirds_full_rar_rec, "loo", moment_match = TRUE)
summary(fbirds_full_rar_rec)

fbirds_rar_rec <- readRDS("Output/Models/restricted/f_birds_rec_R.rds")
fbirds_rar_rec <- add_criterion(fbirds_rar_rec, "loo", moment_match = TRUE)
summary(fbirds_rar_rec)
bayes_R2(fbirds_rar_rec)

loo_compare(fbirds_rar_rec, fbirds_full_rar_rec)

gbirds_full_rar_rec <- readRDS("Output/Models_06/g_birds_rec_1.rds")
gbirds_full_rar_rec <- add_criterion(gbirds_full_rar_rec, "loo", moment_match = TRUE)
summary(gbirds_full_rar_rec)

gbirds_rar_rec <- brm(
  bf(Rec_MeanIndex1  ~ R_RegTime_s) +
    bf(Rec_DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance       ~ Rec_MeanIndex1_s) +
    bf(rr_rich_mn      ~ R_RegTime_s + Rec_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_rec$g_birds,
  family = list(gaussian(), gaussian(), zero_inflated_negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = RecMeanIndex1),
    prior(exponential(1),  class = sigma, resp = RecMeanIndex1),
    prior(normal(0, 1),    class = b,     resp = RecDeltaIndex1),
    prior(exponential(1),  class = sigma, resp = RecDeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 3.13),  class = shape, resp = abundance),
    prior(beta(1, 1),      class = zi,    resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(3),  class = sigma, resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
gbirds_rar_rec <- add_criterion(gbirds_rar_rec, "loo", moment_match = TRUE)
summary(gbirds_rar_rec)
bayes_R2(gbirds_rar_rec)

loo_compare(gbirds_rar_rec, gbirds_full_rar_rec)

gmmls_full_rar_rec <- readRDS("Output/Models_06/g_mmls_rec_1.rds")
gmmls_full_rar_rec <- add_criterion(gmmls_full_rar_rec, "loo", moment_match = TRUE)
summary(gmmls_full_rar_rec)

gmmls_rar_rec <- readRDS("Output/Models/restricted/g_mmls_rec_R.rds")
gmmls_rar_rec <- add_criterion(gmmls_rar_rec, "loo", moment_match = TRUE)
summary(gmmls_rar_rec)
bayes_R2(gmmls_rar_rec)

loo_compare(gmmls_rar_rec, gmmls_full_rar_rec)

moths_full_rar_rec <- readRDS("Output/Models_06/moths_rec_1.rds")
moths_full_rar_rec <- add_criterion(moths_full_rar_rec, "loo", moment_match = TRUE)
summary(moths_full_rar_rec)

moths_rar_rec <- readRDS("Output/Models/restricted/moths_rec_R.rds")
moths_rar_rec <- add_criterion(moths_rar_rec, "loo", moment_match = TRUE)
summary(moths_rar_rec)
bayes_R2(moths_rar_rec)

loo_compare(moths_rar_rec, moths_full_rar_rec)

llart_full_rar_rec <- readRDS("Output/Models_06/ll_art_rec_1.rds")
llart_full_rar_rec <- add_criterion(llart_full_rar_rec, "loo", moment_match = TRUE)
summary(llart_full_rar_rec)

llart_rar_rec <- readRDS("Output/Models/restricted/ll_art_rec_R.rds")
llart_rar_rec <- add_criterion(llart_rar_rec, "loo", moment_match = TRUE)
summary(llart_rar_rec)
bayes_R2(llart_rar_rec)

loo_compare(llart_rar_rec, llart_full_rar_rec)

nocin_full_rar_rec <- readRDS("Output/Models_06/noc_insc_rec_1.rds")
nocin_full_rar_rec <- add_criterion(nocin_full_rar_rec, "loo", moment_match = TRUE)
summary(nocin_full_rar_rec)

nocin_rar_rec <- readRDS("Output/Models/restricted/noc_insc_rec_R.rds")
nocin_rar_rec <- add_criterion(nocin_rar_rec, "loo", moment_match = TRUE)
summary(nocin_rar_rec)
bayes_R2(nocin_rar_rec)

loo_compare(nocin_rar_rec, nocin_full_rar_rec)

sdlngs_full_rar_rec <- readRDS("Output/Models_06/sdlngs_rec_1.rds")
sdlngs_full_rar_rec <- add_criterion(sdlngs_full_rar_rec, "loo", moment_match = TRUE)
summary(sdlngs_full_rar_rec)

sdlngs_rar_rec <- brm(
  bf(Rec_MeanIndex1  ~ R_RegTime_s) +
    bf(Rec_DeltaIndex1 ~ R_RegTime_s) +
    bf(abundance       ~ Rec_MeanIndex1_s) +
    bf(rr_rich_mn      ~ R_RegTime_s + Rec_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_rec$sdlngs,
  family = list(gaussian(), gaussian(), negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = b,     resp = RecMeanIndex1),
    prior(exponential(1),  class = sigma, resp = RecMeanIndex1),
    prior(normal(0, 1),    class = b,     resp = RecDeltaIndex1),
    prior(exponential(1),  class = sigma, resp = RecDeltaIndex1),
    prior(normal(0, 1),    class = b,     resp = abundance),
    prior(gamma(2, 1.13),  class = shape, resp = abundance),
    prior(normal(0, 1),    class = b,     resp = rrrichmn),
    prior(exponential(3),  class = sigma, resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
sdlngs_rar_rec <- add_criterion(sdlngs_rar_rec, "loo", moment_match = TRUE)
summary(sdlngs_rar_rec)
bayes_R2(sdlngs_rar_rec)

loo_compare(sdlngs_rar_rec, sdlngs_full_rar_rec)

# OG data:

# raw:

ants_full_raw_og <- readRDS("Output/Models_06/ants_og_rr_4.rds")
ants_full_raw_og <- add_criterion(ants_full_raw_og, "loo", moment_match = TRUE)
summary(ants_full_raw_og)

ants_raw_og <- readRDS("Output/Models/restricted/ants_og_rr_R.rds")
ants_raw_og <- add_criterion(ants_raw_og, "loo", moment_match = TRUE)
summary(ants_raw_og)
bayes_R2(ants_raw_og)

loo_compare(ants_raw_rec, ants_full_raw_rec)

bats_full_raw_og <- readRDS("Output/Models_06/bats_og_rr_4.rds")
bats_full_raw_og <- add_criterion(bats_full_raw_og, "loo", moment_match = TRUE)
summary(bats_full_raw_og)

bats_raw_og <- readRDS("Output/Models/restricted/bats_og_rr_R.rds")
bats_raw_og <- add_criterion(bats_raw_og, "loo", moment_match = TRUE)
summary(bats_raw_og)
bayes_R2(bats_raw_og)

loo_compare(bats_raw_og, bats_full_raw_og)

bact_full_raw_og <- readRDS("Output/Models_06/bact_og_rr_4.rds")
bact_full_raw_og <- add_criterion(bact_full_raw_og, "loo", moment_match = TRUE)
summary(bact_full_raw_og)

bact_raw_og <- readRDS("Output/Models/restricted/bact_og_rr_R.rds")
bact_raw_og <- add_criterion(bact_raw_og, "loo", moment_match = TRUE)
summary(bact_raw_og)
bayes_R2(bact_raw_og)

loo_compare(bact_raw_og, bact_full_raw_og)

bees_full_raw_og <- readRDS("Output/Models_06/bees_og_rr_4.rds")
bees_full_raw_og <- add_criterion(bees_full_raw_og, "loo", moment_match = TRUE)
summary(bees_full_raw_og)

bees_raw_og <- readRDS("Output/Models/restricted/bees_og_rr_R.rds")
bees_raw_og <- add_criterion(bees_raw_og, "loo", moment_match = TRUE)
summary(bees_raw_og)
bayes_R2(bees_raw_og)

loo_compare(bees_raw_og, bees_full_raw_og)

dbtl_full_raw_og <- readRDS("Output/Models_06/dbtl_og_rr_4.rds")
dbtl_full_raw_og <- add_criterion(dbtl_full_raw_og, "loo", moment_match = TRUE)
summary(dbtl_full_raw_og)

dbtl_raw_og <- readRDS("Output/Models/restricted/dbtl_og_rr_R.rds")
dbtl_raw_og <- add_criterion(dbtl_raw_og, "loo", moment_match = TRUE)
summary(dbtl_raw_og)
bayes_R2(dbtl_raw_og)

loo_compare(dbtl_raw_og, dbtl_full_raw_og)

sbtl_full_raw_og <- readRDS("Output/Models_06/sbtl_og_rr_4.rds")
sbtl_full_raw_og <- add_criterion(sbtl_full_raw_og, "loo", moment_match = TRUE)
summary(sbtl_full_raw_og)

sbtl_raw_og <- readRDS("Output/Models/restricted/sbtl_og_rr_R.rds")
sbtl_raw_og <- add_criterion(sbtl_raw_og, "loo", moment_match = TRUE)
summary(sbtl_raw_og)
bayes_R2(sbtl_raw_og)

loo_compare(sbtl_raw_og, sbtl_full_raw_og)

frogs_full_raw_og <- readRDS("Output/Models_06/frogs_og_rr_4.rds")
frogs_full_raw_og <- add_criterion(frogs_full_raw_og, "loo", moment_match = TRUE)
summary(frogs_full_raw_og)

frogs_raw_og <- readRDS("Output/Models/restricted/frogs_og_rr_R.rds")
frogs_raw_og <- add_criterion(frogs_raw_og, "loo", moment_match = TRUE)
summary(frogs_raw_og)
bayes_R2(frogs_raw_og)

loo_compare(frogs_raw_og, frogs_full_raw_og)

fbirds_full_raw_og <- readRDS("Output/Models_06/f_birds_og_rr_4.rds")
fbirds_full_raw_og <- add_criterion(fbirds_full_raw_og, "loo", moment_match = TRUE)
summary(fbirds_full_raw_og)

fbirds_raw_og <- readRDS("Output/Models/restricted/f_birds_og_rr_R.rds")
fbirds_raw_og <- add_criterion(fbirds_raw_og, "loo", moment_match = TRUE)
summary(fbirds_raw_og)
bayes_R2(fbirds_raw_og)

loo_compare(fbirds_raw_og, fbirds_full_raw_og)

gbirds_full_raw_og <- readRDS("Output/Models_06/g_birds_og_rr_4.rds")
gbirds_full_raw_og <- add_criterion(gbirds_full_raw_og, "loo", moment_match = TRUE)
summary(gbirds_full_raw_og)

gbirds_raw_og <- readRDS("Output/Models/restricted/g_birds_og_rr_R.rds")
gbirds_raw_og <- add_criterion(gbirds_raw_og, "loo", moment_match = TRUE)
summary(gbirds_raw_og)
bayes_R2(gbirds_raw_og)

loo_compare(gbirds_raw_og, gbirds_full_raw_og)

gmmls_full_raw_og <- readRDS("Output/Models_06/g_mmls_og_rr_4.rds")
gmmls_full_raw_og <- add_criterion(gmmls_full_raw_og, "loo", moment_match = TRUE)
summary(gmmls_full_raw_og)

gmmls_raw_og <- readRDS("Output/Models/restricted/g_mmls_og_rr_R.rds")
gmmls_raw_og <- add_criterion(gmmls_raw_og, "loo", moment_match = TRUE)
summary(gmmls_raw_og)
bayes_R2(gmmls_raw_og)

loo_compare(gmmls_raw_og, gmmls_full_raw_og)

moths_full_raw_og <- readRDS("Output/Models_06/moths_og_rr_4.rds")
moths_full_raw_og <- add_criterion(moths_full_raw_og, "loo", moment_match = TRUE)
summary(moths_full_raw_og)

moths_raw_og <- readRDS("Output/Models/restricted/moths_og_rr_R.rds")
moths_raw_og <- add_criterion(moths_raw_og, "loo", moment_match = TRUE)
summary(moths_raw_og)
bayes_R2(moths_raw_og)

loo_compare(moths_raw_og, moths_full_raw_og)

llart_full_raw_og <- readRDS("Output/Models_06/ll_art_og_rr_4.rds")
llart_full_raw_og <- add_criterion(llart_full_raw_og, "loo", moment_match = TRUE)
summary(llart_full_raw_og)

llart_raw_og <- readRDS("Output/Models/restricted/ll_art_og_rr_R.rds")
llart_raw_og <- add_criterion(llart_raw_og, "loo", moment_match = TRUE)
summary(llart_raw_og)
bayes_R2(llart_raw_og)

loo_compare(llart_raw_og, llart_full_raw_og)

nocin_full_raw_og <- readRDS("Output/Models_06/noc_insc_og_rr_4.rds")
nocin_full_raw_og <- add_criterion(nocin_full_raw_og, "loo", moment_match = TRUE)
summary(nocin_full_raw_og)

nocin_raw_og <- readRDS("Output/Models/restricted/noc_insc_og_rr_R.rds")
nocin_raw_og <- add_criterion(nocin_raw_og, "loo", moment_match = TRUE)
summary(nocin_raw_og)
bayes_R2(nocin_raw_og)

loo_compare(nocin_raw_og, nocin_full_raw_og)

sdlngs_full_raw_og <- readRDS("Output/Models_06/sdlngs_og_rr_4.rds")
sdlngs_full_raw_og <- add_criterion(sdlngs_full_raw_og, "loo", moment_match = TRUE)
summary(sdlngs_full_raw_og)

sdlngs_raw_og <- brm(
  bf(OG_MeanIndex1  ~ 1) +
    bf(OG_DeltaIndex1 ~ 1) +
    bf(abundance      ~ OG_MeanIndex1_s) +
    bf(raw_rich       ~ OG_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_og$sdlngs,
  family = list(gaussian(), gaussian(), negbinomial(), poisson()),
  prior  = c(
    prior(normal(0, 1),    class = Intercept, resp = OGMeanIndex1),
    prior(exponential(1),  class = sigma,     resp = OGMeanIndex1),
    prior(normal(0, 1),    class = Intercept, resp = OGDeltaIndex1),
    prior(exponential(1),  class = sigma,     resp = OGDeltaIndex1),
    prior(normal(0, 1),    class = b,         resp = abundance),
    prior(gamma(2, 0.65),  class = shape,     resp = abundance)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
sdlngs_raw_og <- add_criterion(sdlngs_raw_og, "loo", moment_match = TRUE)
summary(sdlngs_raw_og)
bayes_R2(sdlngs_raw_og)

loo_compare(sdlngs_raw_og, sdlngs_full_raw_og)

# rarified:

ants_full_rar_og <- readRDS("Output/Models_06/ants_og_4.rds")
ants_full_rar_og <- add_criterion(ants_full_rar_og, "loo", moment_match = TRUE)
summary(ants_full_rar_og)

ants_rar_og <- readRDS("Output/Models/restricted/")
ants_rar_og <- add_criterion(ants_rar_og, "loo", moment_match = TRUE)
summary(ants_rar_og)
bayes_R2(ants_rar_og)

loo_compare(ants_rar_og, ants_full_rar_og)

bats_full_rar_og <- readRDS("Output/Models_06/bats_og_4.rds")
bats_full_rar_og <- add_criterion(bats_full_rar_og, "loo", moment_match = TRUE)
summary(bats_full_rar_og)

bats_rar_og <- readRDS("Output/Models/restricted/bats_og_R.rds")
bats_rar_og <- add_criterion(bats_rar_og, "loo", moment_match = TRUE)
summary(bats_rar_og)
bayes_R2(bats_rar_og)

loo_compare(bats_rar_og, bats_full_rar_og)

bact_full_rar_og <- readRDS("Output/Models_06/bact_og_4.rds")
bact_full_rar_og <- add_criterion(bact_full_rar_og, "loo", moment_match = TRUE)
summary(bact_full_rar_og)

bact_rar_og <- readRDS("Output/Models/restricted/bact_og_R.rds")
bact_rar_og <- add_criterion(bact_rar_og, "loo", moment_match = TRUE)
summary(bact_rar_og)
bayes_R2(bact_rar_og)

loo_compare(bact_rar_og, bact_full_rar_og)

bees_full_rar_og <- readRDS("Output/Models_06/bees_og_4.rds")
bees_full_rar_og <- add_criterion(bees_full_rar_og, "loo", moment_match = TRUE)
summary(bees_full_rar_og)

bees_rar_og <- readRDS("Output/Models/restricted/bees_og_R.rds")
bees_rar_og <- add_criterion(bees_rar_og, "loo", moment_match = TRUE)
summary(bees_rar_og)
bayes_R2(bees_rar_og)

loo_compare(bees_rar_og, bees_full_rar_og)

dbtl_full_rar_og <- readRDS("Output/Models_06/dbtl_og_4.rds")
dbtl_full_rar_og <- add_criterion(dbtl_full_rar_og, "loo", moment_match = TRUE)
summary(dbtl_full_rar_og)

dbtl_rar_og <- readRDS("Output/Models/restricted/dbtl_og_R.rds")
dbtl_rar_og <- add_criterion(dbtl_rar_og, "loo", moment_match = TRUE)
summary(dbtl_rar_og)
bayes_R2(dbtl_rar_og)

loo_compare(dbtl_rar_og, dbtl_full_rar_og)

sbtl_full_rar_og <- readRDS("Output/Models_06/sbtl_og_4.rds")
sbtl_full_rar_og <- add_criterion(sbtl_full_rar_og, "loo", moment_match = TRUE)
summary(sbtl_full_rar_og)

sbtl_rar_og <- readRDS("Output/Models/restricted/sbtl_og_R.rds")
sbtl_rar_og <- add_criterion(sbtl_rar_og, "loo", moment_match = TRUE)
summary(sbtl_rar_og)
bayes_R2(sbtl_rar_og)

loo_compare(sbtl_rar_og, sbtl_full_rar_og)

frogs_full_rar_og <- readRDS("Output/Models_06/frogs_og_4.rds")
frogs_full_rar_og <- add_criterion(frogs_full_rar_og, "loo", moment_match = TRUE)
summary(frogs_full_rar_og)

frogs_rar_og <- readRDS("Output/Models/restricted/frogs_og_R.rds")
frogs_rar_og <- add_criterion(frogs_rar_og, "loo", moment_match = TRUE)
summary(frogs_rar_og)
bayes_R2(frogs_rar_og)

loo_compare(frogs_rar_og, frogs_full_rar_og)

fbirds_full_rar_og <- readRDS("Output/Models_06/f_birds_og_4.rds")
fbirds_full_rar_og <- add_criterion(fbirds_full_rar_og, "loo", moment_match = TRUE)
summary(fbirds_full_rar_og)

fbirds_rar_og <- readRDS("Output/Models/restricted/f_birds_og_R.rds")
fbirds_rar_og <- add_criterion(fbirds_rar_og, "loo", moment_match = TRUE)
summary(fbirds_rar_og)
bayes_R2(fbirds_rar_og)

loo_compare(fbirds_rar_og, fbirds_full_rar_og)

gbirds_full_rar_og <- readRDS("Output/Models_06/g_birds_og_4.rds")
gbirds_full_rar_og <- add_criterion(gbirds_full_rar_og, "loo", moment_match = TRUE)
summary(gbirds_full_rar_og)

gbirds_rar_og <- brm(
  bf(OG_MeanIndex1  ~ 1) +
    bf(OG_DeltaIndex1 ~ 1) +
    bf(abundance      ~ OG_MeanIndex1_s) +
    bf(rr_rich_mn     ~ OG_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_og$g_birds,
  family = list(gaussian(), gaussian(), zero_inflated_negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = Intercept, resp = OGMeanIndex1),
    prior(exponential(1),  class = sigma,     resp = OGMeanIndex1),
    prior(normal(0, 1),    class = Intercept, resp = OGDeltaIndex1),
    prior(exponential(1),  class = sigma,     resp = OGDeltaIndex1),
    prior(normal(0, 1),    class = b,         resp = abundance),
    prior(gamma(2, 0.09),  class = shape,     resp = abundance),
    prior(beta(1, 1),      class = zi,        resp = abundance),
    prior(normal(0, 1),    class = b,         resp = rrrichmn),
    prior(exponential(3),  class = sigma,     resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
gbirds_rar_og <- add_criterion(gbirds_rar_og, "loo", moment_match = TRUE)
summary(gbirds_rar_og)
bayes_R2(gbirds_rar_og)

loo_compare(gbirds_rar_og, gbirds_full_rar_og)

gmmls_full_rar_og <- readRDS("Output/Models_06/g_mmls_og_4.rds")
gmmls_full_rar_og <- add_criterion(gmmls_full_rar_og, "loo", moment_match = TRUE)
summary(gmmls_full_rar_og)

gmmls_rar_og <- readRDS("Output/Models/restricted/g_mmls_og_R.rds")
gmmls_rar_og <- add_criterion(gmmls_rar_og, "loo", moment_match = TRUE)
summary(gmmls_rar_og)
bayes_R2(gmmls_rar_og)

loo_compare(gmmls_rar_og, gmmls_full_rar_og)

moths_full_rar_og <- readRDS("Output/Models_06/moths_og_4.rds")
moths_full_rar_og <- add_criterion(moths_full_rar_og, "loo", moment_match = TRUE)
summary(moths_full_rar_og)

moths_rar_og <- readRDS("Output/Models/restricted/moths_og_R.rds")
moths_rar_og <- add_criterion(moths_rar_og, "loo", moment_match = TRUE)
summary(moths_rar_og)
bayes_R2(moths_rar_og)

loo_compare(moths_rar_og, moths_full_rar_og)

llart_full_rar_og <- readRDS("Output/Models_06/ll_art_og_4.rds")
llart_full_rar_og <- add_criterion(llart_full_rar_og, "loo", moment_match = TRUE)
summary(llart_full_rar_og)

llart_rar_og <- readRDS("Output/Models/restricted/ll_art_og_R.rds")
llart_rar_og <- add_criterion(llart_rar_og, "loo", moment_match = TRUE)
summary(llart_rar_og)
bayes_R2(llart_rar_og)

loo_compare(llart_rar_og, llart_full_rar_og)

nocin_full_rar_og <- readRDS("Output/Models_06/noc_insc_og_4.rds")
nocin_full_rar_og <- add_criterion(nocin_full_rar_og, "loo", moment_match = TRUE)
summary(nocin_full_rar_og)

nocin_rar_og <- readRDS("Output/Models/restricted/noc_insc_og_R.rds")
nocin_rar_og <- add_criterion(nocin_rar_og, "loo", moment_match = TRUE)
summary(nocin_rar_og)
bayes_R2(nocin_rar_og)

loo_compare(nocin_rar_og, nocin_full_rar_og)

sdlngs_full_rar_og <- readRDS("Output/Models_06/sdlngs_og_4.rds")
sdlngs_full_rar_og <- add_criterion(sdlngs_full_rar_og, "loo", moment_match = TRUE)
summary(sdlngs_full_rar_og)

sdlngs_rar_og <- brm(
  bf(OG_MeanIndex1  ~ 1) +
    bf(OG_DeltaIndex1 ~ 1) +
    bf(abundance      ~ OG_MeanIndex1_s) +
    bf(rr_rich_mn     ~ OG_DeltaIndex1_s + abundance_s) +
    set_rescor(FALSE),
  data   = data_og$sdlngs,
  family = list(gaussian(), gaussian(), negbinomial(), gaussian()),
  prior  = c(
    prior(normal(0, 1),    class = Intercept, resp = OGMeanIndex1),
    prior(exponential(1),  class = sigma,     resp = OGMeanIndex1),
    prior(normal(0, 1),    class = Intercept, resp = OGDeltaIndex1),
    prior(exponential(1),  class = sigma,     resp = OGDeltaIndex1),
    prior(normal(0, 1),    class = b,         resp = abundance),
    prior(gamma(2, 0.65),  class = shape,     resp = abundance),
    prior(normal(0, 1),    class = b,         resp = rrrichmn),
    prior(exponential(3),  class = sigma,     resp = rrrichmn)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  seed   = 42,
  cores  = 4
)
sdlngs_rar_og <- add_criterion(sdlngs_rar_og, "loo", moment_match = TRUE)
summary(sdlngs_rar_og)
bayes_R2(sdlngs_rar_og)

loo_compare(sdlngs_rar_og, sdlngs_full_rar_og)