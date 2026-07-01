###############################################################################
## step07R_loop.R
## Restricted (confirmatory) SEM full loop
## All taxa × 7 subsets (a/p/c/rec/recP/recC/og) × 2 sections (A/B)
##
## Restricted path structure (a priori hypothesized only):
##   richness  ~ R_RegTime_s + delta_s + abundance_s   (H3, H2, H1-downstream)
##   abundance ~ mean_s                                 (H1-upstream only)
##   mean_var  ~ R_RegTime_s                            (H4-mean)
##   delta_var ~ R_RegTime_s                            (H4-delta)
## For og (no time gradient): mean/delta ~ 1; abundance ~ mean_s;
##   richness ~ delta_s + abundance_s
##
## Explicitly excluded vs saturated M1 (non-og):
##   1. mean -> richness direct  (mean_s absent from rich submodel RHS)
##   2. delta -> abundance       (delta_s absent from abun submodel RHS)
##   3. abundance ~ R_RegTime_s  (R_RegTime_s absent from abun submodel RHS)
##
## NOTE ON saturated_better FLAG:
##   All fixef and decomposition outputs use RESTRICTED model coefficients
##   throughout for consistency across cells. The saturated_better flag in
##   step07R_loo_vs_saturated.csv marks cells where the saturated M1 outperforms
##   the restricted model by elpd_diff > 2*se_diff (i.e., the dropped paths
##   carried real predictive signal). AT THE ANALYSIS STAGE, flag-TRUE cells
##   should default to the saturated-model interpretation from step07 outputs,
##   not the restricted-model estimates here.
##
## Section A skip: ants and g_birds (same as step07_loop.R)
## noc_insc/cacao/Section A: skipped (no saturated M1 on disk — AppControl issue)
###############################################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

## ── Output directories ───────────────────────────────────────────────────────
out_dir  <- here("Output/model_selection_07")
rest_dir <- here("Output/Models/restricted")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(rest_dir, showWarnings = FALSE, recursive = TRUE)

## ── Console tee ─────────────────────────────────────────────────────────────
log_con <- file(file.path(out_dir, "step07R_loop_console.txt"), open = "wt")
msg <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = log_con)
}

## ── Exclusions on the record ─────────────────────────────────────────────────
msg("=== RESTRICTED MODEL — EXCLUDED PATHS (vs saturated M1, non-og) ===")
msg("  1. mean -> richness direct  : mean_s ABSENT from rich submodel RHS")
msg("  2. delta -> abundance       : delta_s ABSENT from abun submodel RHS")
msg("  3. abundance ~ R_RegTime_s  : R_RegTime_s ABSENT from abun submodel RHS")
msg("For og: mean/delta ~ 1; no time terms in any path (no gradient by design).")
msg("")

## ── Helpers ──────────────────────────────────────────────────────────────────
strip_resp   <- function(x) gsub("[^[:alnum:]]", "", x)
p_direction  <- function(x) { pp <- mean(x > 0, na.rm = TRUE); max(pp, 1 - pp) }
is_absent_v  <- function(x) all(is.na(x))
mk_b         <- function(resp_rtag, coef_verbatim) paste0("b_", resp_rtag, "_", coef_verbatim)

ps <- function(dist, cls, resp = NULL) {
  args <- list(prior = dist, class = cls)
  if (!is.null(resp)) args[["resp"]] <- resp
  do.call(brms::prior_string, args)
}

summ_vec <- function(x, name) {
  if (is_absent_v(x))
    return(data.frame(quantity=name, median=NA_real_, q2.5=NA_real_,
                      q97.5=NA_real_, P_direction=NA_real_, stringsAsFactors=FALSE))
  data.frame(quantity=name, median=median(x), q2.5=quantile(x,0.025),
             q97.5=quantile(x,0.975), P_direction=p_direction(x),
             stringsAsFactors=FALSE)
}

support_label <- function(med, lo, hi) {
  if (is.na(med)) return("ABSENT")
  if ((lo > 0) | (hi < 0)) return("supported")
  if (abs(med) < 0.05) return("null")
  return("ambiguous")
}

## ── Variable names by dataset_code ───────────────────────────────────────────
## Source: 06_sem_pipeline.R switch(); 05_sem_pipeline.R switch(); 06_sem_pipeline_og.R
vars_by_code <- list(
  "a"    = list(mean_var="MeanIndex1",       delta_var="DeltaIndex1",
                mean_s  ="MeanIndex1_s",     delta_s  ="DeltaIndex1_s"),
  "p"    = list(mean_var="PMeanIndex1",      delta_var="PDeltaIndex1",
                mean_s  ="PMeanIndex1_s",    delta_s  ="PDeltaIndex1_s"),
  "c"    = list(mean_var="CMeanIndex1",      delta_var="CDeltaIndex1",
                mean_s  ="CMeanIndex1_s",    delta_s  ="CDeltaIndex1_s"),
  "rec"  = list(mean_var="Rec_MeanIndex1",   delta_var="Rec_DeltaIndex1",
                mean_s  ="Rec_MeanIndex1_s", delta_s  ="Rec_DeltaIndex1_s"),
  "recP" = list(mean_var="Rec_PMeanIndex1",  delta_var="Rec_PDeltaIndex1",
                mean_s  ="Rec_PMeanIndex1_s",delta_s  ="Rec_PDeltaIndex1_s"),
  "recC" = list(mean_var="Rec_CMeanIndex1",  delta_var="Rec_CDeltaIndex1",
                mean_s  ="Rec_CMeanIndex1_s",delta_s  ="Rec_CDeltaIndex1_s"),
  "og"   = list(mean_var="OG_MeanIndex1",    delta_var="OG_DeltaIndex1",
                mean_s  ="OG_MeanIndex1_s",  delta_s  ="OG_DeltaIndex1_s")
)

## ── Section A skip (rarefied richness — same as step07_loop.R) ───────────────
sec_a_skip <- c("ants", "g_birds")

## ============================================================================
## DATA LOADING — 7 subsets
## Each block is verbatim from the corresponding *_final.R script.
## ============================================================================

resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))

## ── Step 05 "a" (all plots) — 05_SEMs_data_all_final.R ──────────────────────
data_all <- Map(function(df, nm) {
  df %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, MeanIndex1, DeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime   = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime))
}, resp_data, names(resp_data))
data_all <- lapply(data_all, function(df) df %>% mutate(
  R_RegTime_s   = scale(R_RegTime)[,1],
  MeanIndex1_s  = scale(MeanIndex1)[,1],
  DeltaIndex1_s = scale(DeltaIndex1)[,1],
  abundance_s   = scale(abundance)[,1]
))
msg("data_all loaded; n per taxon: ", paste(sort(sapply(data_all, nrow)), collapse=" "))

## ── Step 05 "p" (pasture) — 05_SEMs_pasture_final.R ─────────────────────────
data_all_rt_p <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data05, by="Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime), R_RegTime=dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))
data_pasture <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data05, by="Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, PMeanIndex1, PDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime)) %>%
    left_join(data_all_rt_p[[nm]], by="Plot_ID") %>%
    filter(!Treatment2 %in% c("active cacao","cacao regeneration early","cacao regeneration late"))
}, resp_data, names(resp_data))
data_pasture <- lapply(data_pasture, function(df) df %>% mutate(
  R_RegTime_s    = scale(R_RegTime)[,1],
  PMeanIndex1_s  = scale(PMeanIndex1)[,1],
  PDeltaIndex1_s = scale(PDeltaIndex1)[,1],
  abundance_s    = scale(abundance)[,1]
))
msg("data_pasture loaded; n per taxon: ", paste(sort(sapply(data_pasture, nrow)), collapse=" "))

## ── Step 05 "c" (cacao) — 05_SEMs_cacao_final.R ─────────────────────────────
data_cacao <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data05, by="Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime, CMeanIndex1, CDeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime)) %>%
    left_join(data_all_rt_p[[nm]], by="Plot_ID") %>%
    filter(Treatment2 %in% c("active cacao","cacao regeneration early","cacao regeneration late","old-growth forest"))
}, resp_data, names(resp_data))
data_cacao <- lapply(data_cacao, function(df) df %>% mutate(
  R_RegTime_s    = scale(R_RegTime)[,1],
  CMeanIndex1_s  = scale(CMeanIndex1)[,1],
  CDeltaIndex1_s = scale(CDeltaIndex1)[,1],
  abundance_s    = scale(abundance)[,1]
))
msg("data_cacao loaded; n per taxon: ", paste(sort(sapply(data_cacao, nrow)), collapse=" "))

## ── Step 06 "rec" — 06_SEMs_rec_combined_final.R ────────────────────────────
data_all_rt_06 <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data05, by="Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime), R_RegTime=dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))
rec_treatments <- c("pasture regeneration early","pasture regeneration late",
                    "cacao regeneration early","cacao regeneration late")
data_rec <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data06, by="Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime)) %>%
    left_join(data_all_rt_06[[nm]], by="Plot_ID") %>%
    filter(Treatment2 %in% rec_treatments)
}, resp_data, names(resp_data))
data_rec <- lapply(data_rec, function(df) df %>% mutate(
  R_RegTime_s       = scale(R_RegTime)[,1],
  Rec_MeanIndex1_s  = scale(Rec_MeanIndex1)[,1],
  Rec_DeltaIndex1_s = scale(Rec_DeltaIndex1)[,1],
  abundance_s       = scale(abundance)[,1]
))
msg("data_rec loaded; n per taxon: ", paste(sort(sapply(data_rec, nrow)), collapse=" "))

## ── Step 06 "recP" — 06_SEMs_rec_pasture_final.R ────────────────────────────
data_recP <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data06, by="Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime)) %>%
    left_join(data_all_rt_06[[nm]], by="Plot_ID") %>%
    filter(Treatment2 %in% c("pasture regeneration early","pasture regeneration late"))
}, resp_data, names(resp_data))
data_recP <- lapply(data_recP, function(df) df %>% mutate(
  R_RegTime_s        = scale(R_RegTime)[,1],
  Rec_PMeanIndex1_s  = scale(Rec_PMeanIndex1)[,1],
  Rec_PDeltaIndex1_s = scale(Rec_PDeltaIndex1)[,1],
  abundance_s        = scale(abundance)[,1]
))
msg("data_recP loaded; n per taxon: ", paste(sort(sapply(data_recP, nrow)), collapse=" "))

## ── Step 06 "recC" — 06_SEMs_rec_cacao_final.R ──────────────────────────────
data_recC <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data06, by="Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime)) %>%
    left_join(data_all_rt_06[[nm]], by="Plot_ID") %>%
    filter(Treatment2 %in% c("cacao regeneration early","cacao regeneration late"))
}, resp_data, names(resp_data))
data_recC <- lapply(data_recC, function(df) df %>% mutate(
  R_RegTime_s        = scale(R_RegTime)[,1],
  Rec_CMeanIndex1_s  = scale(Rec_CMeanIndex1)[,1],
  Rec_CDeltaIndex1_s = scale(Rec_CDeltaIndex1)[,1],
  abundance_s        = scale(abundance)[,1]
))
msg("data_recC loaded; n per taxon: ", paste(sort(sapply(data_recC, nrow)), collapse=" "))

## ── Step 06 "og" — 06_SEMs_og_final.R ──────────────────────────────────────
data_og <- Map(function(df, nm) {
  df %>% rename(Plot_ID=plot) %>%
    left_join(exp_data06, by="Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35","CR15")) %>%
    mutate(RegTime=if_else(RegTime==55,120,RegTime)) %>%
    left_join(data_all_rt_06[[nm]], by="Plot_ID") %>%
    filter(Treatment2 %in% c("old-growth forest"))
}, resp_data, names(resp_data))
data_og <- lapply(data_og, function(df) df %>% mutate(
  OG_MeanIndex1_s  = scale(OG_MeanIndex1)[,1],
  OG_DeltaIndex1_s = scale(OG_DeltaIndex1)[,1],
  abundance_s      = scale(abundance)[,1]
))
msg("data_og loaded; n per taxon: ", paste(sort(sapply(data_og, nrow)), collapse=" "))
msg("")

## ============================================================================
## FAMILY TABLES — verbatim from the *_final.R scripts
## Each subset has: abun_fam, abun_shape (may differ A/B for step05),
##                  rich_fam_B, rich_shape_B
## ============================================================================

## ── "a" subset ───────────────────────────────────────────────────────────────
## Source: Scripts/05_SEMs_data_all_final.R

abun_fam_a <- list(
  ants=poisson(), bats=negbinomial(), bees=negbinomial(), dbtl=negbinomial(),
  sbtl=negbinomial(), frogs=negbinomial(), ll_art=negbinomial(), moths=negbinomial(),
  bact=lognormal(), f_birds=zero_inflated_negbinomial(),
  g_birds=zero_inflated_negbinomial(), g_mmls=zero_inflated_negbinomial(),
  sdlngs=zero_inflated_negbinomial(), noc_insc=hurdle_lognormal()
)
## Section A: from 07_SEMs_remaining_a.R extracted priors
abun_shape_a_A <- list(
  ants=NULL, bats="gamma(1, 1)",
  bees="gamma(2, 0.9676)", dbtl="gamma(2, 1.9380)", sbtl="gamma(2, 2.1692)",
  frogs="gamma(2, 0.6367)", ll_art="gamma(2, 3.7879)", moths="gamma(2, 1.4255)",
  bact=NULL, f_birds="gamma(2, 1.6750)", g_birds="gamma(2, 1.7652)",
  g_mmls="gamma(2, 2.7322)", sdlngs="gamma(2, 0.9857)", noc_insc=NULL
)
## Section B: from 09_SEMs_all.R V/M diagnostics
abun_shape_a_B <- list(
  ants=NULL, bats="gamma(2, 1.0040)",
  bees="gamma(2, 0.7313)", dbtl="gamma(2, 2.2883)", sbtl="gamma(2, 2.0768)",
  frogs="gamma(2, 0.7055)", ll_art="gamma(2, 5.3763)", moths="gamma(2, 1.0438)",
  bact=NULL, f_birds="gamma(2, 2.3121)", g_birds="gamma(2, 1.1744)",
  g_mmls="gamma(2, 1.7953)", sdlngs="gamma(2, 0.9695)", noc_insc=NULL
)
rich_fam_a_B <- list(
  ants=negbinomial(), bats=negbinomial(), bees=negbinomial(), dbtl=negbinomial(),
  sbtl=negbinomial(), frogs=negbinomial(), ll_art=negbinomial(), moths=negbinomial(),
  bact=negbinomial(), f_birds=negbinomial(),
  g_birds=zero_inflated_poisson(), g_mmls=zero_inflated_poisson(),
  sdlngs=negbinomial(), noc_insc=negbinomial()
)
rich_shape_a_B <- list(
  ants="gamma(2, 0.0829)", bats="gamma(2, 0.0402)", bees="gamma(2, 0.0937)",
  dbtl="gamma(2, 0.2272)", sbtl="gamma(2, 0.3958)", frogs="gamma(2, 0.1823)",
  ll_art="gamma(2, 0.7358)", moths="gamma(2, 0.5724)", bact="gamma(2, 0.4715)",
  f_birds="gamma(2, 1.0025)", g_birds=NULL, g_mmls=NULL,
  sdlngs="gamma(2, 0.7641)", noc_insc="gamma(2, 0.2920)"
)

## ── "p" subset ───────────────────────────────────────────────────────────────
## Source: Scripts/05_SEMs_pasture_final.R

abun_fam_p <- list(
  ants=negbinomial(), bats=negbinomial(), bees=negbinomial(), dbtl=negbinomial(),
  sbtl=negbinomial(), frogs=negbinomial(), ll_art=negbinomial(), moths=negbinomial(),
  bact=lognormal(), f_birds=zero_inflated_negbinomial(),
  g_birds=zero_inflated_negbinomial(), g_mmls=zero_inflated_negbinomial(),
  sdlngs=zero_inflated_negbinomial(), noc_insc=hurdle_lognormal()
)
## Section A (same as B for pasture — same V/M source)
abun_shape_p_A <- list(
  ants="gamma(2, 0.0927)", bats="gamma(2, 1.0040)", bees="gamma(2, 0.7313)",
  dbtl="gamma(2, 2.2883)", sbtl="gamma(2, 2.0768)", frogs="gamma(2, 0.7055)",
  ll_art="gamma(2, 5.3763)", moths="gamma(2, 1.0438)", bact=NULL,
  f_birds="gamma(2, 2.3121)", g_birds="gamma(2, 1.1744)", g_mmls="gamma(2, 1.7953)",
  sdlngs="gamma(2, 0.9695)", noc_insc=NULL
)
## Section B: from 16_SEMs_pasture_rr.R (may differ by up to ±0.001)
abun_shape_p_B <- list(
  ants="gamma(2, 0.0927)", bats="gamma(2, 1.0042)", bees="gamma(2, 0.7312)",
  dbtl="gamma(2, 2.2874)", sbtl="gamma(2, 2.0771)", frogs="gamma(2, 0.7054)",
  ll_art="gamma(2, 5.3768)", moths="gamma(2, 1.0440)", bact=NULL,
  f_birds="gamma(2, 2.3115)", g_birds="gamma(2, 1.1746)", g_mmls="gamma(2, 1.7958)",
  sdlngs="gamma(2, 0.9695)", noc_insc=NULL
)
rich_fam_p_B <- list(
  ants=negbinomial(), bats=poisson(), bees=negbinomial(), dbtl=poisson(),
  sbtl=negbinomial(), frogs=poisson(), ll_art=negbinomial(), moths=negbinomial(),
  bact=negbinomial(), f_birds=zero_inflated_negbinomial(),
  g_birds=zero_inflated_poisson(), g_mmls=zero_inflated_poisson(),
  sdlngs=zero_inflated_negbinomial(), noc_insc=negbinomial()
)
rich_shape_p_B <- list(
  ants="gamma(2, 0.0927)", bats=NULL, bees="gamma(2, 0.0828)", dbtl=NULL,
  sbtl="gamma(2, 0.3774)", frogs=NULL, ll_art="gamma(2, 0.5357)",
  moths="gamma(2, 0.3403)", bact="gamma(2, 0.3649)",
  f_birds="gamma(2, 0.5329)", g_birds=NULL, g_mmls=NULL,
  sdlngs="gamma(2, 0.3233)", noc_insc="gamma(2, 0.3272)"
)

## ── "c" subset ───────────────────────────────────────────────────────────────
## Source: Scripts/05_SEMs_cacao_final.R
## NOTE: noc_insc excluded from cacao Section A (no M1 on disk — AppControl)

abun_fam_c <- list(
  ants=negbinomial(), bats=negbinomial(), bees=negbinomial(), dbtl=negbinomial(),
  sbtl=negbinomial(), frogs=negbinomial(), ll_art=negbinomial(), moths=negbinomial(),
  bact=lognormal(), noc_insc=negbinomial(),         # NB in Section B (1 zero)
  f_birds=zero_inflated_negbinomial(), g_birds=zero_inflated_negbinomial(),
  g_mmls=zero_inflated_negbinomial(), sdlngs=negbinomial() # NB: 0 zeros in cacao
)
## Section A (13 taxa; noc_insc excluded — no M1 on disk)
## abun_fam for Section A excludes noc_insc (handled via saturated path check)
abun_shape_c_A <- list(
  ants="gamma(2, 0.0600)", bats="gamma(2, 0.8244)", bees="gamma(2, 1.3055)",
  dbtl="gamma(2, 1.4440)", sbtl="gamma(2, 2.4010)", frogs="gamma(2, 0.4718)",
  ll_art="gamma(2, 2.0161)", moths="gamma(2, 2.0942)", bact=NULL,
  noc_insc="gamma(2, 0.3288)",  # from prior_summary(noc_insc_c_1.rds)
  f_birds="gamma(2, 0.7791)", g_birds="gamma(2, 1.5480)", g_mmls="gamma(2, 3.4014)",
  sdlngs="gamma(2, 0.8602)"
)
## Section B: from 17b_SEMs_cacao_rr.R
abun_shape_c_B <- list(
  ants="gamma(2, 0.0599)", bats="gamma(2, 0.8244)", bees="gamma(2, 1.3057)",
  dbtl="gamma(2, 1.4439)", sbtl="gamma(2, 2.4018)", frogs="gamma(2, 0.4718)",
  ll_art="gamma(2, 2.0167)", moths="gamma(2, 2.0941)", bact=NULL,
  noc_insc="gamma(2, 0.3015)",
  f_birds="gamma(2, 0.7792)", g_birds="gamma(2, 1.5476)", g_mmls="gamma(2, 3.4030)",
  sdlngs="gamma(2, 0.8603)"
)
rich_fam_c_B <- list(
  ants=negbinomial(), bats=poisson(), bees=negbinomial(), dbtl=poisson(),
  sbtl=negbinomial(), frogs=poisson(), ll_art=negbinomial(), moths=negbinomial(),
  bact=negbinomial(), noc_insc=negbinomial(),
  f_birds=zero_inflated_negbinomial(), g_birds=zero_inflated_poisson(),
  g_mmls=zero_inflated_poisson(), sdlngs=negbinomial() # DEVIATION: hist ZINB->NB (0 zeros)
)
rich_shape_c_B <- list(
  ants="gamma(2, 0.0599)", bats=NULL, bees="gamma(2, 0.0994)", dbtl=NULL,
  sbtl="gamma(2, 0.4360)", frogs=NULL, ll_art="gamma(2, 0.9886)",
  moths="gamma(2, 1.0702)", bact="gamma(2, 0.4866)", noc_insc="gamma(2, 0.2174)",
  f_birds="gamma(2, 0.7634)", g_birds=NULL, g_mmls=NULL,
  sdlngs="gamma(2, 0.0725)"
)

## ── "rec" subset ─────────────────────────────────────────────────────────────
## Source: Scripts/06_SEMs_rec_combined_final.R (abun_shape same A/B)

abun_fam_rec <- list(
  ants=negbinomial(), bats=negbinomial(), bact=lognormal(), bees=negbinomial(),
  dbtl=negbinomial(), sbtl=negbinomial(), frogs=negbinomial(), f_birds=negbinomial(),
  g_birds=zero_inflated_negbinomial(), g_mmls=zero_inflated_negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=negbinomial()
)
abun_shape_rec <- list(   # same for A and B
  ants="gamma(2, 0.0870)", bats="gamma(2, 0.8333)", bact=NULL,
  bees="gamma(2, 0.9091)", dbtl="gamma(2, 1.6667)", sbtl="gamma(2, 1.5385)",
  frogs="gamma(2, 0.6452)", f_birds="gamma(2, 1.8182)",
  g_birds="gamma(2, 2.2222)", g_mmls="gamma(2, 4.0000)",
  ll_art="gamma(2, 2.5000)", moths="gamma(2, 2.2222)",
  noc_insc="gamma(2, 0.3571)", sdlngs="gamma(2, 0.8000)"
)
rich_fam_rec_B <- list(
  ants=negbinomial(), bats=poisson(), bact=negbinomial(), bees=negbinomial(),
  dbtl=negbinomial(), sbtl=negbinomial(), frogs=poisson(), f_birds=negbinomial(),
  g_birds=zero_inflated_poisson(), g_mmls=zero_inflated_poisson(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=negbinomial()
)
rich_shape_rec_B <- list(
  ants="gamma(2, 0.0870)", bats=NULL, bact="gamma(2, 0.5556)",
  bees="gamma(2, 0.1493)", dbtl="gamma(2, 0.1667)", sbtl="gamma(2, 0.2667)",
  frogs=NULL, f_birds="gamma(2, 0.4167)",
  g_birds=NULL, g_mmls=NULL,
  ll_art="gamma(2, 0.8696)", moths="gamma(2, 0.9091)",
  noc_insc="gamma(2, 0.4348)", sdlngs="gamma(2, 0.7641)"
)

## ── "recP" subset ────────────────────────────────────────────────────────────
## Source: Scripts/06_SEMs_rec_pasture_final.R (abun_shape same A/B)

abun_fam_recP <- list(
  ants=negbinomial(), bats=negbinomial(), bact=lognormal(), bees=negbinomial(),
  dbtl=negbinomial(), sbtl=negbinomial(), frogs=negbinomial(), f_birds=negbinomial(),
  g_birds=zero_inflated_negbinomial(), g_mmls=negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=negbinomial()
)
abun_shape_recP <- list(
  ants="gamma(2, 0.1600)", bats="gamma(2, 0.8696)", bact=NULL,
  bees="gamma(2, 0.6250)", dbtl="gamma(2, 3.3333)", sbtl="gamma(2, 1.0526)",
  frogs="gamma(2, 1.3333)", f_birds="gamma(2, 2.5000)",
  g_birds="gamma(2, 1.8182)", g_mmls="gamma(2, 2.0000)",
  ll_art="gamma(2, 2.8571)", moths="gamma(2, 2.0000)",
  noc_insc="gamma(2, 0.4082)", sdlngs="gamma(2, 1.8182)"
)
rich_fam_recP_B <- list(
  ants=negbinomial(), bats=poisson(), bact=negbinomial(), bees=negbinomial(),
  dbtl=negbinomial(), sbtl=negbinomial(), frogs=poisson(), f_birds=negbinomial(),
  g_birds=zero_inflated_poisson(), g_mmls=negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=negbinomial()
)
rich_shape_recP_B <- list(
  ants="gamma(2, 0.1600)", bats=NULL, bact="gamma(2, 0.3571)",
  bees="gamma(2, 0.1905)", dbtl="gamma(2, 0.5882)", sbtl="gamma(2, 0.2381)",
  frogs=NULL, f_birds="gamma(2, 0.6667)",
  g_birds=NULL, g_mmls="gamma(2, 1.5385)",
  ll_art="gamma(2, 0.4651)", moths="gamma(2, 0.5882)",
  noc_insc="gamma(2, 0.5556)", sdlngs="gamma(2, 1.0526)"
)

## ── "recC" subset ────────────────────────────────────────────────────────────
## Source: Scripts/06_SEMs_rec_cacao_final.R (abun_shape same A/B)

abun_fam_recC <- list(
  ants=negbinomial(), bats=negbinomial(), bact=lognormal(), bees=negbinomial(),
  dbtl=negbinomial(), sbtl=negbinomial(), frogs=negbinomial(), f_birds=negbinomial(),
  g_birds=zero_inflated_negbinomial(), g_mmls=negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=negbinomial()
)
abun_shape_recC <- list(
  ants="gamma(2, 0.0277)", bats="gamma(2, 0.7692)", bact=NULL,
  bees="gamma(2, 1.2500)", dbtl="gamma(2, 0.9524)", sbtl="gamma(2, 1.6667)",
  frogs="gamma(2, 0.1802)", f_birds="gamma(2, 0.9524)",
  g_birds="gamma(2, 2.5000)", g_mmls="gamma(2, 4.0000)",
  ll_art="gamma(2, 2.5000)", moths="gamma(2, 2.2222)",
  noc_insc="gamma(2, 0.3279)", sdlngs="gamma(2, 0.2632)"
)
rich_fam_recC_B <- list(
  ants=negbinomial(), bats=poisson(), bact=negbinomial(), bees=negbinomial(),
  dbtl=poisson(), sbtl=negbinomial(), frogs=poisson(), f_birds=negbinomial(),
  g_birds=zero_inflated_poisson(), g_mmls=negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=negbinomial()
)
rich_shape_recC_B <- list(
  ants="gamma(2, 0.0277)", bats=NULL, bact="gamma(2, 0.8333)",
  bees="gamma(2, 0.1227)", dbtl=NULL, sbtl="gamma(2, 0.3030)",
  frogs=NULL, f_birds="gamma(2, 0.2667)",
  g_birds=NULL, g_mmls="gamma(2, 0.0556)",
  ll_art="gamma(2, 1.2500)", moths="gamma(2, 1.3333)",
  noc_insc="gamma(2, 0.3125)", sdlngs="gamma(2, 0.0725)"
)

## ── "og" subset ──────────────────────────────────────────────────────────────
## Source: Scripts/06_SEMs_og_final.R (abun_shape same A/B)
## NOTE: og has NO time gradient; restricted model uses intercept-only
##       structural subs, no R_RegTime_s anywhere.

abun_fam_og <- list(
  ants=poisson(), bats=negbinomial(), bact=lognormal(), bees=negbinomial(),
  dbtl=negbinomial(), sbtl=negbinomial(), frogs=negbinomial(), f_birds=negbinomial(),
  g_birds=zero_inflated_negbinomial(), g_mmls=negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=lognormal(), sdlngs=negbinomial()
)
abun_shape_og <- list(
  ants=NULL, bats="gamma(2, 0.8696)", bact=NULL,
  bees="gamma(2, 0.2985)", dbtl="gamma(2, 1.1111)", sbtl="gamma(2, 1.6667)",
  frogs="gamma(2, 0.0308)", f_birds="gamma(2, 1.5385)",
  g_birds="gamma(2, 0.0806)", g_mmls="gamma(2, 1.4286)",
  ll_art="gamma(2, 0.5263)", moths="gamma(2, 0.4444)",
  noc_insc=NULL, sdlngs="gamma(2, 0.6250)"
)
rich_fam_og_B <- list(
  ants=poisson(), bats=poisson(), bact=negbinomial(), bees=negbinomial(),
  dbtl=poisson(), sbtl=negbinomial(), frogs=poisson(), f_birds=negbinomial(),
  g_birds=zero_inflated_poisson(), g_mmls=negbinomial(),
  ll_art=negbinomial(), moths=negbinomial(), noc_insc=negbinomial(), sdlngs=poisson()
)
rich_shape_og_B <- list(
  ants=NULL, bats=NULL, bact="gamma(2, 0.4000)", bees="gamma(2, 0.0127)",
  dbtl=NULL, sbtl="gamma(2, 0.2469)", frogs=NULL, f_birds="gamma(2, 0.5128)",
  g_birds=NULL, g_mmls="gamma(2, 0.3279)",
  ll_art="gamma(2, 0.3636)", moths="gamma(2, 0.1183)",
  noc_insc="gamma(2, 0.1170)", sdlngs=NULL
)

## ============================================================================
## CELL MANIFEST
## ============================================================================

## Discover taxa from rec files (most complete set)
rec_files <- list.files(here("Output/Models_06"), pattern = "_rec_1\\.rds$")
all_taxa  <- sort(sub("_rec_1\\.rds$", "", rec_files))
msg("Discovered ", length(all_taxa), " taxa: ", paste(all_taxa, collapse=", "))

## Saturated model path function
sat_path <- function(taxon, code, section, step) {
  infix <- if (section == "B") "_rr" else ""
  if (code == "og") {
    here(paste0("Output/Models_06/", taxon, "_og", infix, "_4.rds"))
  } else if (step == "06") {
    here(paste0("Output/Models_06/", taxon, "_", code, infix, "_1.rds"))
  } else {
    here(paste0("Output/Models/",    taxon, "_", code, infix, "_1.rds"))
  }
}

## Restricted model output path
rest_path <- function(taxon, code, section) {
  infix <- if (section == "B") "_rr" else ""
  here(paste0("Output/Models/restricted/", taxon, "_", code, infix, "_R.rds"))
}

## Build manifest
cells <- do.call(rbind, lapply(all_taxa, function(taxon) {
  rows <- list()
  step06_codes <- c("rec","recP","recC","og")
  step05_codes <- c("a","p","c")

  for (code in step06_codes) {
    for (sec in c("A","B")) {
      if (sec == "A" && taxon %in% sec_a_skip) next
      sp <- sat_path(taxon, code, sec, "06")
      rows[[length(rows)+1]] <- data.frame(
        taxon=taxon, step="06", subset=code, section=sec,
        sat_rds=sp, sat_exists=file.exists(sp),
        rest_rds=rest_path(taxon,code,sec),
        stringsAsFactors=FALSE)
    }
  }
  for (code in step05_codes) {
    for (sec in c("A","B")) {
      if (sec == "A" && taxon %in% sec_a_skip) next
      sp <- sat_path(taxon, code, sec, "05")
      rows[[length(rows)+1]] <- data.frame(
        taxon=taxon, step="05", subset=code, section=sec,
        sat_rds=sp, sat_exists=file.exists(sp),
        rest_rds=rest_path(taxon,code,sec),
        stringsAsFactors=FALSE)
    }
  }
  do.call(rbind, rows)
}))

n_expected <- nrow(cells)
n_missing  <- sum(!cells$sat_exists)
msg("Manifest: ", n_expected, " cells | ", n_missing, " missing saturated models")
if (n_missing > 0) {
  miss <- cells[!cells$sat_exists, c("taxon","step","subset","section")]
  msg("  Missing: ", paste(apply(miss, 1, paste, collapse="|"), collapse="; "))
}

## ============================================================================
## INCREMENTAL OUTPUT — write each cell's results immediately after fitting
## ============================================================================
fixef_csv  <- file.path(out_dir, "step07R_fixef_allcells.csv")
decomp_csv <- file.path(out_dir, "step07R_decomposition_allcells.csv")
loo_csv    <- file.path(out_dir, "step07R_loo_vs_saturated.csv")
log_csv    <- file.path(out_dir, "step07R_cell_log.csv")

append_csv <- function(df, path) {
  write.table(df, path, sep=",", row.names=FALSE,
              col.names=!file.exists(path), append=file.exists(path), quote=TRUE)
}

## ============================================================================
## MAIN LOOP
## ============================================================================
for (i in seq_len(nrow(cells))) {

  taxon   <- cells$taxon[i]
  step    <- cells$step[i]
  subset  <- cells$subset[i]
  section <- cells$section[i]
  is_og   <- (subset == "og")
  run_tag <- paste0("step", step, "_", subset, "_sec", section, "_", taxon)

  msg(sprintf("[%d/%d] %s", i, n_expected, run_tag))

  ## Skip if saturated model missing
  if (!cells$sat_exists[i]) {
    msg("  SKIP: saturated model not found")
    append_csv(data.frame(taxon=taxon, step=step, subset=subset, section=section,
                          status="skipped_no_sat", stringsAsFactors=FALSE), log_csv)
    next
  }

  ## ── Look up variable names ──────────────────────────────────────────────────
  vv       <- vars_by_code[[subset]]
  mean_var <- vv$mean_var;  delta_var <- vv$delta_var
  mean_s   <- vv$mean_s;    delta_s   <- vv$delta_s
  mean_resp  <- strip_resp(mean_var)
  delta_resp <- strip_resp(delta_var)
  abun_resp  <- "abundance"
  rich_resp  <- if (section == "A") "rrrichmn" else "rawrich"

  ## ── Look up families ─────────────────────────────────────────────────────
  afam_list  <- get(paste0("abun_fam_",   subset))
  ashp_A_list <- tryCatch(get(paste0("abun_shape_", subset, "_A")),
                          error = function(e) get(paste0("abun_shape_", subset)))
  ashp_B_list <- tryCatch(get(paste0("abun_shape_", subset, "_B")),
                          error = function(e) get(paste0("abun_shape_", subset)))

  abun_family      <- afam_list[[taxon]]
  abun_shape_prior <- if (section == "A") ashp_A_list[[taxon]] else ashp_B_list[[taxon]]
  abun_fam_name    <- abun_family$family

  ## Rich family — Section A always gaussian; Section B per-taxon
  rich_family <- if (section == "A") {
    gaussian()
  } else {
    get(paste0("rich_fam_", subset, "_B"))[[taxon]]
  }
  rich_shape_prior <- if (section == "B") {
    get(paste0("rich_shape_", subset, "_B"))[[taxon]]
  } else NULL
  rich_fam_name <- rich_family$family

  ## ── Look up data ────────────────────────────────────────────────────────────
  dat_list <- switch(subset,
    "a"    = data_all,
    "p"    = data_pasture,
    "c"    = data_cacao,
    "rec"  = data_rec,
    "recP" = data_recP,
    "recC" = data_recC,
    "og"   = data_og
  )
  dat <- dat_list[[taxon]]

  ## ── Build priors ─────────────────────────────────────────────────────────
  ## og: structural subs are intercept-only → use "Intercept" class for struct
  prior_ok <- tryCatch({
    struct_cls <- if (is_og) "Intercept" else "b"
    struct_priors <- c(
      ps("normal(0, 1)",   struct_cls, mean_resp),
      ps("exponential(1)", "sigma",    mean_resp),
      ps("normal(0, 1)",   struct_cls, delta_resp),
      ps("exponential(1)", "sigma",    delta_resp)
    )

    abun_priors <- ps("normal(0, 1)", "b", abun_resp)
    if (abun_fam_name %in% c("negbinomial","zero_inflated_negbinomial")) {
      if (is.null(abun_shape_prior))
        stop("negbinomial family but abun_shape_prior is NULL — missing shape prior")
      abun_priors <- c(abun_priors, ps(abun_shape_prior, "shape", abun_resp))
    }
    if (abun_fam_name == "zero_inflated_negbinomial")
      abun_priors <- c(abun_priors, ps("beta(1, 1)", "zi", abun_resp))
    if (abun_fam_name %in% c("lognormal","hurdle_lognormal"))
      abun_priors <- c(abun_priors, ps("exponential(1)", "sigma", abun_resp))
    if (abun_fam_name == "hurdle_lognormal")
      abun_priors <- c(abun_priors, ps("beta(1, 1)", "hu", abun_resp))

    rich_priors <- ps("normal(0, 1)", "b", rich_resp)
    if (section == "A") {
      rich_priors <- c(rich_priors, ps("exponential(3)", "sigma", rich_resp))
    } else {
      if (rich_fam_name %in% c("negbinomial","zero_inflated_negbinomial")) {
        if (!is.null(rich_shape_prior))
          rich_priors <- c(rich_priors, ps(rich_shape_prior, "shape", rich_resp))
      }
      if (rich_fam_name %in% c("zero_inflated_poisson","zero_inflated_negbinomial"))
        rich_priors <- c(rich_priors, ps("beta(1, 1)", "zi", rich_resp))
      if (rich_fam_name %in% c("lognormal","hurdle_lognormal"))
        rich_priors <- c(rich_priors, ps("exponential(1)", "sigma", rich_resp))
      if (rich_fam_name == "hurdle_lognormal")
        rich_priors <- c(rich_priors, ps("beta(1, 1)", "hu", rich_resp))
    }

    all_priors <- c(struct_priors, abun_priors, rich_priors)
    TRUE
  }, error = function(e) {
    msg("  ERROR building priors: ", conditionMessage(e))
    append_csv(data.frame(taxon=taxon, step=step, subset=subset, section=section,
                          status=paste0("prior_error: ", conditionMessage(e)),
                          stringsAsFactors=FALSE), log_csv)
    FALSE
  })
  if (!prior_ok) next

  ## ── Build bf() formulas ────────────────────────────────────────────────────
  rich_col <- if (section == "A") "rr_rich_mn" else "raw_rich"

  if (is_og) {
    ## og: intercept-only structural; no time in any path
    bf_mean  <- bf(as.formula(paste(mean_var,  "~ 1")), family=gaussian())
    bf_delta <- bf(as.formula(paste(delta_var, "~ 1")), family=gaussian())
    bf_abun  <- bf(as.formula(paste("abundance ~", mean_s)),   family=abun_family)
    bf_rich  <- bf(as.formula(paste(rich_col, "~", delta_s, "+ abundance_s")),
                   family=rich_family)
  } else {
    ## non-og: time in structural and richness subs; abundance only gets mean_s
    bf_mean  <- bf(as.formula(paste(mean_var,  "~ R_RegTime_s")), family=gaussian())
    bf_delta <- bf(as.formula(paste(delta_var, "~ R_RegTime_s")), family=gaussian())
    bf_abun  <- bf(as.formula(paste("abundance ~", mean_s)),      family=abun_family)
    bf_rich  <- bf(as.formula(paste(rich_col, "~ R_RegTime_s +", delta_s, "+ abundance_s")),
                   family=rich_family)
  }

  ## ── Fit or load restricted model ──────────────────────────────────────────
  rds_R <- cells$rest_rds[i]
  fit_R <- tryCatch({
    if (file.exists(rds_R)) {
      msg("  Loading restricted model from disk")
      readRDS(rds_R)
    } else {
      msg("  Fitting restricted model...")
      gc()
      f <- brm(
        bf_mean + bf_delta + bf_abun + bf_rich + set_rescor(FALSE),
        data=dat, prior=all_priors,
        cores=2L, chains=4L, iter=2000L, seed=42L,
        silent=2
      )
      saveRDS(f, rds_R)
      msg("  -> saved ", basename(rds_R))
      f
    }
  }, error=function(e) {
    msg("  ERROR fitting restricted model: ", conditionMessage(e))
    NULL
  })

  if (is.null(fit_R)) {
    append_csv(data.frame(taxon=taxon, step=step, subset=subset, section=section,
                          status="fit_error", stringsAsFactors=FALSE), log_csv)
    next
  }

  ## ── Fixed-effects table (restricted model) ────────────────────────────────
  draws_R <- tryCatch(as_draws_df(fit_R), error=function(e) NULL)
  if (is.null(draws_R)) {
    msg("  ERROR extracting draws")
    append_csv(data.frame(taxon=taxon, step=step, subset=subset, section=section,
                          status="draws_error", stringsAsFactors=FALSE), log_csv)
    rm(fit_R); gc(verbose=FALSE); next
  }

  b_cols <- sort(grep("^b_", names(draws_R), value=TRUE))
  fixef_rows <- lapply(b_cols, function(p) {
    x <- draws_R[[p]]
    data.frame(taxon=taxon, step=step, subset=subset, section=section,
               param=p, median=round(median(x),4),
               q2.5=round(quantile(x,0.025),4), q97.5=round(quantile(x,0.975),4),
               P_direction=round(p_direction(x),4), stringsAsFactors=FALSE)
  })
  fixef_tbl <- do.call(rbind, fixef_rows)
  append_csv(fixef_tbl, fixef_csv)

  ## ── Hypothesis decomposition (restricted model draws) ────────────────────
  ## Parameters present in restricted model:
  ##   a_mean, b_abund, d_rich always present (non-og: also t_mean, t_delta, t_rich)
  ##   ABSENT by design: a_delta, t_abun, m_rich
  gdv <- function(pname) {
    if (pname %in% names(draws_R)) draws_R[[pname]] else rep(NA_real_, nrow(draws_R))
  }

  d_a_mean  <- gdv(mk_b(abun_resp,  mean_s))
  d_b_abund <- gdv(mk_b(rich_resp,  "abundance_s"))
  d_d_rich  <- gdv(mk_b(rich_resp,  delta_s))
  d_t_mean  <- gdv(mk_b(mean_resp,  "R_RegTime_s"))
  d_t_delta <- gdv(mk_b(delta_resp, "R_RegTime_s"))
  d_t_rich  <- gdv(mk_b(rich_resp,  "R_RegTime_s"))

  H1       <- d_a_mean * d_b_abund
  H2       <- d_d_rich
  H3       <- d_t_rich
  H4_mean  <- d_t_mean * d_a_mean * d_b_abund
  H4_delta <- d_t_delta * d_d_rich

  ## All three excluded paths are NA by construction in restricted model
  mean_direct_res  <- rep(NA_real_, nrow(draws_R))
  delta_energy     <- rep(NA_real_, nrow(draws_R))
  H4_delta_energy  <- rep(NA_real_, nrow(draws_R))
  time_abund_energy <- rep(NA_real_, nrow(draws_R))

  ## total_time: only H3, H4_mean, H4_delta present (non-og);
  ## og has no time → total_time ABSENT
  if (is_og) {
    total_time    <- rep(NA_real_, nrow(draws_R))
    tt_formula    <- "ABSENT (og: no time gradient)"
  } else {
    tc <- list(); tl <- character(0)
    if (!is_absent_v(H3))       { tc[["H3"]]      <- H3;       tl <- c(tl,"H3") }
    if (!is_absent_v(H4_mean))  { tc[["H4_mean"]] <- H4_mean;  tl <- c(tl,"H4_mean") }
    if (!is_absent_v(H4_delta)) { tc[["H4_delta"]]<- H4_delta; tl <- c(tl,"H4_delta") }
    tt_formula <- if (length(tl)>0) paste(tl,collapse=" + ") else "ABSENT"
    total_time <- if (length(tc)>0) Reduce("+", tc) else rep(NA_real_, nrow(draws_R))
  }

  quant_list <- list(
    H1=H1, H2=H2, H3=H3, H4_mean=H4_mean, H4_delta=H4_delta,
    mean_direct_res=mean_direct_res,     # ABSENT by design
    delta_energy=delta_energy,           # ABSENT by design
    H4_delta_energy=H4_delta_energy,     # ABSENT by design
    time_abund_energy=time_abund_energy, # ABSENT by design
    total_time=total_time
  )

  decomp_tbl <- do.call(rbind, lapply(names(quant_list), function(nm)
    summ_vec(quant_list[[nm]], nm)))
  decomp_tbl[,-1] <- lapply(decomp_tbl[,-1], function(x) round(x,4))
  decomp_tbl <- cbind(
    data.frame(taxon=taxon, step=step, subset=subset, section=section,
               stringsAsFactors=FALSE),
    decomp_tbl
  )
  decomp_tbl$total_time_formula <- tt_formula
  decomp_tbl$model <- "restricted"

  ## Support column
  decomp_tbl$support <- mapply(support_label,
                               decomp_tbl$median, decomp_tbl$q2.5, decomp_tbl$q97.5)
  append_csv(decomp_tbl, decomp_csv)

  ## ── LOO vs saturated ──────────────────────────────────────────────────────
  loo_status <- "ok"
  loo_row    <- NULL

  fit_sat <- tryCatch(readRDS(cells$sat_rds[i]), error=function(e) {
    msg("  ERROR loading saturated model: ", conditionMessage(e)); NULL
  })

  if (!is.null(fit_sat)) {
    ## Check nobs BEFORE add_criterion — mismatch makes LOO comparison invalid
    nobs_R   <- nobs(fit_R)
    nobs_sat <- nobs(fit_sat)
    if (nobs_R != nobs_sat) {
      msg("  SKIP LOO: nobs mismatch (rest=", nobs_R, " sat=", nobs_sat, ")")
      loo_status <- "nobs_mismatch"
    } else {
      loo_ok <- tryCatch({
        setTimeLimit(cpu=3600, elapsed=3600, transient=TRUE)
        on.exit(setTimeLimit(cpu=Inf, elapsed=Inf, transient=TRUE), add=TRUE)
        fit_R   <- add_criterion(fit_R,   "loo", moment_match=TRUE)
        fit_sat <- add_criterion(fit_sat, "loo", moment_match=TRUE)

        rest_nm  <- paste0(taxon,"_",subset,"_",if(section=="B")"rr_","R")
        sat_nm   <- paste0(taxon,"_",subset,"_",if(section=="B")"rr_",
                            if(subset=="og")"4" else "1")
        lc       <- loo_compare(fit_R, fit_sat, model_names=c(rest_nm, sat_nm))
        lc_df    <- as.data.frame(lc)
        best_nm  <- rownames(lc_df)[1]

        if (best_nm == sat_nm) {
          elpd_s <- -lc_df[rest_nm, "elpd_diff"]
          se_s   <-  lc_df[rest_nm, "se_diff"]
        } else {
          elpd_s <- lc_df[sat_nm, "elpd_diff"]
          se_s   <- lc_df[sat_nm, "se_diff"]
        }
        sat_better <- (elpd_s > 2 * se_s)
        ## NOTE: when sat_better=TRUE, default to saturated-model interpretation
        ## at analysis stage. Restricted coefficients are recorded here for
        ## consistency but are secondary for those cells.

        loo_row <- data.frame(
          taxon=taxon, step=step, subset=subset, section=section,
          elpd_diff_sat_vs_rest=round(elpd_s,3),
          se_diff=round(se_s,3),
          saturated_better=sat_better,
          note=NA_character_,
          stringsAsFactors=FALSE
        )
        msg(sprintf("  LOO: elpd_diff=%.2f se=%.2f saturated_better=%s",
                    elpd_s, se_s, sat_better))
        TRUE
      }, error=function(e) {
        msg("  ERROR in LOO: ", conditionMessage(e))
        loo_status <<- paste0("loo_error: ", conditionMessage(e))
        FALSE
      })
    }
  } else {
    loo_status <- "sat_load_error"
  }

  if (is.null(loo_row)) {
    loo_row <- data.frame(
      taxon=taxon, step=step, subset=subset, section=section,
      elpd_diff_sat_vs_rest=NA_real_, se_diff=NA_real_,
      saturated_better=NA_character_,
      note=loo_status,
      stringsAsFactors=FALSE
    )
  }
  append_csv(loo_row, loo_csv)

  log_row <- data.frame(taxon=taxon, step=step, subset=subset, section=section,
                        status=loo_status, stringsAsFactors=FALSE)
  append_csv(log_row, log_csv)

  rm(fit_R, fit_sat, draws_R); gc(verbose=FALSE)
}

## ── Completion summary (CSVs written incrementally throughout) ───────────────
msg("")
msg("=== LOOP COMPLETE ===")
if (file.exists(log_csv)) {
  log_all <- read.csv(log_csv, stringsAsFactors=FALSE)
  n_ok    <- sum(log_all$status == "ok",             na.rm=TRUE)
  n_skip  <- sum(log_all$status == "skipped_no_sat", na.rm=TRUE)
  n_err   <- sum(!log_all$status %in% c("ok","skipped_no_sat"), na.rm=TRUE)
  msg("  Cells ok:             ", n_ok)
  msg("  Skipped (no sat):     ", n_skip)
  msg("  Errors/skips:         ", n_err)
  if (n_err > 0) {
    err_cells <- log_all[!log_all$status %in% c("ok","skipped_no_sat"), ]
    msg("  Problem cells: ", paste(apply(err_cells[,1:4],1,paste,collapse="|"), collapse="; "))
  }
}
if (file.exists(loo_csv)) {
  loo_all <- read.csv(loo_csv, stringsAsFactors=FALSE)
  n_sat_better <- sum(loo_all$saturated_better %in% c(TRUE,"TRUE"), na.rm=TRUE)
  msg("  saturated_better=TRUE:", n_sat_better, " cells")
}
msg("  Incremental CSVs in: ", out_dir)

close(log_con)
