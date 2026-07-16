# Section A rerun only — fixes rich_resp tag "rrrichmn" (was "rr_rich_mn")
setwd("C:/Users/arebe/Senckenberg Dropbox/Anna Rebello Landim/GitHub/HH_synthesis")
source("renv/activate.R")
suppressPackageStartupMessages({ library(brms); library(dplyr); library(here) })
source(here("Scripts/06_sem_pipeline_og.R"))

resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))

data_all_rt <- Map(function(df, nm) {
  df %>% rename(Plot_ID = plot) %>%
    left_join(exp_data05, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}, resp_data, names(resp_data))

data_og_raw <- Map(function(df, nm) {
  df %>% rename(Plot_ID = plot) %>%
    left_join(exp_data06, by = "Plot_ID") %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
    left_join(data_all_rt[[nm]], by = "Plot_ID") %>%
    filter(Treatment2 %in% c("old-growth forest"))
}, resp_data, names(resp_data))

data_og <- lapply(data_og_raw, function(df) {
  df %>% mutate(
    OG_MeanIndex1_s  = scale(OG_MeanIndex1)[, 1],
    OG_DeltaIndex1_s = scale(OG_DeltaIndex1)[, 1],
    abundance_s      = scale(abundance)[, 1]
  )
})

abun_families_A <- list(
  ants     = poisson(),
  bats     = negbinomial(),
  bact     = lognormal(),
  bees     = negbinomial(),
  dbtl     = negbinomial(),
  sbtl     = negbinomial(),
  frogs    = negbinomial(),
  f_birds  = negbinomial(),
  g_birds  = zero_inflated_negbinomial(),
  g_mmls   = negbinomial(),
  ll_art   = negbinomial(),
  moths    = negbinomial(),
  noc_insc = lognormal(),
  sdlngs   = negbinomial()
)

abun_shape_priors_A <- list(
  ants     = NULL,
  bats     = "gamma(2, 0.8696)",
  bact     = NULL,
  bees     = "gamma(2, 0.2985)",
  dbtl     = "gamma(2, 1.1111)",
  sbtl     = "gamma(2, 1.6667)",
  frogs    = "gamma(2, 0.0308)",
  f_birds  = "gamma(2, 1.5385)",
  g_birds  = "gamma(2, 0.0806)",
  g_mmls   = "gamma(2, 1.4286)",
  ll_art   = "gamma(2, 0.5263)",
  moths    = "gamma(2, 0.4444)",
  noc_insc = NULL,
  sdlngs   = "gamma(2, 0.6250)"
)

taxa_A <- names(abun_families_A)

for (tx in taxa_A) {
  cat(sprintf("\n===== A: %s (og_only, rr_rich_mn) =====\n", tx))
  result <- tryCatch(
    run_sem_og(
      taxon_name       = tx,
      dat              = data_og[[tx]],
      abun_family      = abun_families_A[[tx]],
      abun_shape_prior = if (!is.null(abun_shape_priors_A[[tx]]))
                           abun_shape_priors_A[[tx]]
                         else "gamma(1, 1)",
      cores = 2L, chains = 4L, iter = 2000L
    ),
    error = function(e) {
      cat(sprintf("  *** ERROR fitting %s_og (rr_rich_mn): %s ***\n",
                  tx, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(result))
    cat(sprintf("  -> %s_og rr_rich_mn FAILED — skipping\n", tx))
}

cat("\n=== OG Section A (rr_rich_mn) rerun complete ===\n")
for (tx in taxa_A) {
  path <- here(paste0("Output/model_selection_06/", tx, "_og_stage1_winner.csv"))
  if (file.exists(path)) {
    w <- read.csv(path)
    sparse_flag <- if (tx %in% c("bact","frogs","ll_art","sdlngs")) " [PROVISIONAL: sparse n=8]" else ""
    cat(sprintf("  %-12s  winner=M%s  reason: %s%s\n",
                tx, w$winner_number[1], w$reason[1], sparse_flag))
  } else {
    cat(sprintf("  %-12s  NO WINNER FILE\n", tx))
  }
}
cat("\n=== 06_SEMs_og_sectionA_rerun.R complete ===\n")
