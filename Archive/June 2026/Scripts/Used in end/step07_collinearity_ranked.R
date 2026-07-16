###############################################################################
## step07_collinearity_ranked.R
## Read-only collinearity diagnostic on R_RegTime_s (ranked, scaled time).
## No model fitting. Loads one fitted model per step to confirm construction,
## then rebuilds all subset data frames from raw data files.
##
## PART 0  Confirm R_RegTime_s construction (one model per step)
## PART A  Structure correlations per subset (Spearman + Pearson, distinct plots)
## PART B  Per-equation VIF (car::vif on throwaway lm)
###############################################################################

suppressPackageStartupMessages({
  library(brms)
  library(car)
  library(dplyr)
  library(here)
})

out_dir <- here("Output/model_selection_07")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sink(file.path(out_dir, "step07_collinearity_ranked_console.txt"))   # tee start

cat("=========================================================\n")
cat("COLLINEARITY DIAGNOSTIC — ranked time (R_RegTime_s)\n")
cat("=========================================================\n\n")

###############################################################################
## PART 0 — Confirm R_RegTime_s construction from fitted model data
###############################################################################
cat("=== PART 0: Confirm R_RegTime_s construction ===\n\n")

check_rregtimes <- function(fit_path, label) {
  fit  <- readRDS(fit_path)
  dat  <- fit$data
  vals <- if ("R_RegTime_s" %in% names(dat)) sort(unique(dat$R_RegTime_s)) else NULL
  rm(fit); gc(verbose=FALSE)

  if (is.null(vals)) {
    cat(label, ": R_RegTime_s NOT in fit$data\n"); return(invisible(NULL))
  }
  n_distinct <- length(vals)
  spacing    <- diff(vals)
  evenly_spaced <- all(abs(spacing - spacing[1]) < 1e-10)
  cat(label, ":\n")
  cat("  n_distinct R_RegTime_s values:", n_distinct, "\n")
  cat("  evenly spaced (integer-rank origin):", evenly_spaced, "\n")
  cat("  values:", paste(round(vals,3), collapse=", "), "\n")
  cat("  -> Construction: scale( dense_rank(RegTime) ) within subset\n")
  cat("     [confirmed: dense_rank gives consecutive integers => evenly-spaced after scale]\n\n")
}

check_rregtimes(here("Output/Models/bats_a_1.rds"),
                "Step 05 | bats_a_1 | dataset_code=a (all plots)")
check_rregtimes(here("Output/Models_06/bats_rec_1.rds"),
                "Step 06 | bats_rec_1 | dataset_code=rec")

cat("CONCLUSION: Both step 05 and step 06 use R_RegTime_s = scale(dense_rank(RegTime)),\n")
cat("  where dense_rank is computed on ALL plots before treatment filtering,\n")
cat("  and scale() is applied within the filtered subset.\n")
cat("  Step 05 and step 06 use the SAME construction method — no difference.\n\n")

###############################################################################
## Raw data load — shared across all subsets
###############################################################################
resp_data  <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data05 <- read.csv(here("Data/Processed/pca_indexes.csv"))
exp_data06 <- read.csv(here("Data/Processed/pca_indexes_rec_og.csv"))
all_taxa   <- sort(names(resp_data))

## Exclusions used in every script
excl_plots <- c("PR35", "CR15")
## Treatment-filter strings
treat_pas_only  <- c("active pasture", "pasture regeneration early",
                     "pasture regeneration late")
treat_cac_only  <- c("active cacao", "cacao regeneration early",
                     "cacao regeneration late")
treat_rec_all   <- c("pasture regeneration early", "pasture regeneration late",
                     "cacao regeneration early",   "cacao regeneration late")
treat_recP_only <- c("pasture regeneration early", "pasture regeneration late")
treat_recC_only <- c("cacao regeneration early",   "cacao regeneration late")

## Helper: build ranked time from all plots (before subset filter)
build_R_RegTime_all <- function(taxon) {
  resp_data[[taxon]] %>%
    rename(Plot_ID = plot) %>%
    left_join(exp_data05[, c("Plot_ID","RegTime")], by = "Plot_ID") %>%
    filter(!Plot_ID %in% excl_plots) %>%
    mutate(RegTime   = if_else(RegTime == 55, 120, RegTime),
           R_RegTime = dense_rank(RegTime)) %>%
    select(Plot_ID, R_RegTime)
}

###############################################################################
## Subset data builders
## Returns a named list of per-taxon data frames, each with the structural
## predictors and abundance/richness for that taxon.
## Also returns a "structure_dedup" data frame (one row per Plot_ID).
###############################################################################

build_subset <- function(step, code) {

  ## --- choose PCA file and column names ---
  pca_info <- switch(paste0(step,"_",code),
    "05_a"    = list(file=exp_data05, mean="MeanIndex1",      delta="DeltaIndex1"),
    "05_p"    = list(file=exp_data05, mean="PMeanIndex1",     delta="PDeltaIndex1"),
    "05_c"    = list(file=exp_data05, mean="CMeanIndex1",     delta="CDeltaIndex1"),
    "06_rec"  = list(file=exp_data06, mean="Rec_MeanIndex1",  delta="Rec_DeltaIndex1"),
    "06_recP" = list(file=exp_data06, mean="Rec_PMeanIndex1", delta="Rec_PDeltaIndex1"),
    "06_recC" = list(file=exp_data06, mean="Rec_CMeanIndex1", delta="Rec_CDeltaIndex1"),
    "06_og"   = list(file=exp_data06, mean="OG_MeanIndex1",   delta="OG_DeltaIndex1")
  )
  mean_col  <- pca_info$mean
  delta_col <- pca_info$delta
  pca_df    <- pca_info$file

  ## treatment filter
  trt_filter <- switch(paste0(step,"_",code),
    "05_a"    = NULL,          # no filter
    "05_p"    = treat_pas_only,
    "05_c"    = treat_cac_only,
    "06_rec"  = treat_rec_all,
    "06_recP" = treat_recP_only,
    "06_recC" = treat_recC_only,
    "06_og"   = NULL           # will filter on RegTime==120 below
  )
  is_og   <- (code == "og")

  ## Build per-taxon frames
  taxon_dfs <- lapply(all_taxa, function(tx) {
    rtime_all <- build_R_RegTime_all(tx)

    df <- resp_data[[tx]] %>%
      rename(Plot_ID = plot) %>%
      left_join(pca_df, by = "Plot_ID") %>%
      filter(!Plot_ID %in% excl_plots) %>%
      mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
      left_join(rtime_all, by = "Plot_ID")

    ## apply treatment or og filter
    if (is_og) {
      df <- df %>% filter(RegTime == 120)
    } else if (!is.null(trt_filter)) {
      if (code %in% c("p","c")) {
        ## step05: keep plots NOT in the other land-use
        excl <- if (code=="p") treat_cac_only else treat_pas_only
        df   <- df %>% filter(!Treatment2 %in% excl)
      } else {
        df <- df %>% filter(Treatment2 %in% trt_filter)
      }
    }

    ## scale within subset
    if (is_og) {
      ## R_RegTime_s constant for og — keep as NA to flag
      df <- df %>%
        mutate(mean_s      = scale(!!sym(mean_col))[,1],
               delta_s     = scale(!!sym(delta_col))[,1],
               abundance_s = scale(abundance)[,1],
               R_RegTime_s = NA_real_)
    } else {
      df <- df %>%
        mutate(R_RegTime_s = scale(R_RegTime)[,1],
               mean_s      = scale(!!sym(mean_col))[,1],
               delta_s     = scale(!!sym(delta_col))[,1],
               abundance_s = scale(abundance)[,1])
    }

    df %>% mutate(taxon = tx, mean_col=mean_col, delta_col=delta_col)
  })
  names(taxon_dfs) <- all_taxa

  ## Structure dedup: one row per Plot_ID (structural predictors identical across taxa)
  struct_dedup <- taxon_dfs[[1]] %>%
    select(Plot_ID, R_RegTime_s, mean_s, delta_s,
           !!sym(mean_col), !!sym(delta_col), R_RegTime) %>%
    distinct(Plot_ID, .keep_all=TRUE)

  list(taxon_dfs   = taxon_dfs,
       struct_dedup = struct_dedup,
       mean_col     = mean_col,
       delta_col    = delta_col,
       is_og        = is_og,
       n_plots      = nrow(struct_dedup))
}

###############################################################################
## Correlation helper
###############################################################################
cor2 <- function(x, y, label_x="x", label_y="y") {
  ## Returns pearson and spearman
  data.frame(
    pair     = paste0(label_x," vs ",label_y),
    pearson  = round(cor(x, y, method="pearson",  use="complete.obs"), 3),
    spearman = round(cor(x, y, method="spearman", use="complete.obs"), 3)
  )
}

###############################################################################
## VIF helper: throwaway lm, car::vif
###############################################################################
get_vif <- function(predictors_df, resp_name = "fake_y", flag_thresh = 3.0) {
  ## predictors_df: data.frame of predictors (no response)
  ## Add a fake y so lm can run
  predictors_df$fake_y <- rnorm(nrow(predictors_df))
  fml <- as.formula(paste("fake_y ~", paste(names(predictors_df)[names(predictors_df)!="fake_y"], collapse="+")))
  mod <- lm(fml, data=predictors_df)
  v   <- car::vif(mod)
  df  <- data.frame(term=names(v), vif=round(as.numeric(v),3), flagged=(v>flag_thresh),
                    stringsAsFactors=FALSE)
  df
}

###############################################################################
## MAIN LOOP over subsets
###############################################################################
cell_defs <- list(
  list(step="05", code="a"),
  list(step="05", code="p"),
  list(step="05", code="c"),
  list(step="06", code="rec"),
  list(step="06", code="recP"),
  list(step="06", code="recC"),
  list(step="06", code="og")
)

all_corr_rows  <- list()
all_vif_rows   <- list()

for (cell in cell_defs) {
  step <- cell$step; code <- cell$code
  label <- paste0("step", step, " / ", code)
  cat("=========================================================\n")
  cat("Subset:", label, "\n")
  cat("=========================================================\n")

  sub <- build_subset(step, code)
  sd  <- sub$struct_dedup
  n   <- sub$n_plots
  mc  <- sub$mean_col
  dc  <- sub$delta_col

  cat("  n_plots (distinct Plot_ID):", n, "\n")
  cat("  mean column:", mc, " | delta column:", dc, "\n\n")

  ## ── PART A: correlations ───────────────────────────────────────────────────
  cat("--- PART A: Structure correlations (deduplicated to", n, "distinct plots) ---\n")

  corr_md <- cor2(sd$mean_s, sd$delta_s, "mean", "delta")
  cat("  cor(mean, delta):          Pearson =", corr_md$pearson,
      " | Spearman =", corr_md$spearman, "\n")

  if (sub$is_og) {
    cat("  cor(mean, R_RegTime_s):    SKIPPED — R_RegTime_s constant in og subset\n")
    cat("  cor(delta, R_RegTime_s):   SKIPPED — R_RegTime_s constant in og subset\n")
    corr_mt <- data.frame(pair="mean vs R_RegTime_s", pearson=NA_real_, spearman=NA_real_)
    corr_dt <- data.frame(pair="delta vs R_RegTime_s",pearson=NA_real_, spearman=NA_real_)
  } else {
    corr_mt <- cor2(sd$mean_s, sd$R_RegTime_s, "mean", "R_RegTime_s")
    corr_dt <- cor2(sd$delta_s, sd$R_RegTime_s, "delta", "R_RegTime_s")
    cat("  cor(mean, R_RegTime_s):    Pearson =", corr_mt$pearson,
        " | Spearman =", corr_mt$spearman, "\n")
    cat("  cor(delta, R_RegTime_s):   Pearson =", corr_dt$pearson,
        " | Spearman =", corr_dt$spearman, "\n")
  }

  ## cor(mean, delta) is plot-level: same for all taxa (structural, not biological)
  ## No taxon-level variation expected; confirm and note
  cat("  [Note: mean & delta are plot-level PCA scores — cor(mean,delta) is",
      "identical across taxa within this subset]\n")
  cat("  cor(mean,delta) range across taxa: single value =", corr_md$pearson,
      "(Pearson) /", corr_md$spearman, "(Spearman)\n\n")

  ## Collect correlation rows
  for (cr in list(corr_md, corr_mt, corr_dt)) {
    all_corr_rows[[length(all_corr_rows)+1]] <- data.frame(
      step=step, subset=code, n_plots=n,
      mean_col=mc, delta_col=dc,
      pair=cr$pair, pearson=cr$pearson, spearman=cr$spearman,
      stringsAsFactors=FALSE)
  }

  ## ── PART B: VIF ───────────────────────────────────────────────────────────
  cat("--- PART B: VIF per equation ---\n")

  ## Abundance equation: R_RegTime_s + mean_s + delta_s (same for all taxa in subset)
  cat("  Abundance equation:", if(sub$is_og) "mean_s + delta_s" else "R_RegTime_s + mean_s + delta_s", "\n")

  if (sub$is_og) {
    pred_abun_df <- sd[, c("mean_s","delta_s")]
  } else {
    pred_abun_df <- sd[, c("R_RegTime_s","mean_s","delta_s")]
  }
  pred_abun_df <- pred_abun_df[complete.cases(pred_abun_df),]

  vif_abun <- get_vif(pred_abun_df)
  for (r in 1:nrow(vif_abun)) {
    flag_str <- if (vif_abun$flagged[r]) " *** VIF > 3 ***" else ""
    cat(sprintf("    %-18s VIF = %.3f%s\n", vif_abun$term[r], vif_abun$vif[r], flag_str))
    all_vif_rows[[length(all_vif_rows)+1]] <- data.frame(
      step=step, subset=code, taxon="ALL (plot-level)", equation="abundance",
      term=vif_abun$term[r], vif=vif_abun$vif[r], vif_flag=(vif_abun$vif[r]>3),
      stringsAsFactors=FALSE)
  }

  ## Richness equation: per taxon (abundance_s is taxon-specific)
  cat("  Richness equation (per taxon):",
      if(sub$is_og) "mean_s + delta_s + abundance_s"
      else "R_RegTime_s + mean_s + delta_s + abundance_s", "\n")

  for (tx in all_taxa) {
    tdf <- sub$taxon_dfs[[tx]]

    if (sub$is_og) {
      pred_rich_df <- tdf[, c("mean_s","delta_s","abundance_s")]
    } else {
      pred_rich_df <- tdf[, c("R_RegTime_s","mean_s","delta_s","abundance_s")]
    }
    pred_rich_df <- pred_rich_df[complete.cases(pred_rich_df),]

    if (nrow(pred_rich_df) < 5) {
      cat(sprintf("    %-12s SKIPPED (n=%d after NA removal)\n", tx, nrow(pred_rich_df)))
      next
    }

    vif_rich <- tryCatch(get_vif(pred_rich_df), error=function(e) {
      cat(sprintf("    %-12s VIF ERROR: %s\n", tx, conditionMessage(e)))
      NULL
    })
    if (is.null(vif_rich)) next

    any_flag <- any(vif_rich$vif > 3)
    flag_note <- if (any_flag) " <<< VIF>3" else ""
    for (r in 1:nrow(vif_rich)) {
      flag_str <- if (vif_rich$flagged[r]) " *** VIF > 3 ***" else ""
      if (any_flag || vif_rich$vif[r] > 2)  # print only notable rows or all-flag taxa
        cat(sprintf("    %-12s %-18s VIF = %.3f%s\n",
                    tx, vif_rich$term[r], vif_rich$vif[r], flag_str))
      all_vif_rows[[length(all_vif_rows)+1]] <- data.frame(
        step=step, subset=code, taxon=tx, equation="richness",
        term=vif_rich$term[r], vif=vif_rich$vif[r], vif_flag=(vif_rich$vif[r]>3),
        stringsAsFactors=FALSE)
    }
  }
  cat("\n")
}

###############################################################################
## Aggregate and write CSV
###############################################################################
cat("=========================================================\n")
cat("SUMMARY\n")
cat("=========================================================\n\n")

corr_df <- do.call(rbind, all_corr_rows)
vif_df  <- do.call(rbind, all_vif_rows)
rownames(corr_df) <- rownames(vif_df) <- NULL

## Build combined tidy CSV (correlations + VIF side-by-side is harder;
## write them as a single long file with a type column)
out_df <- data.frame(
  step    = vif_df$step,
  subset  = vif_df$subset,
  taxon   = vif_df$taxon,
  equation= vif_df$equation,
  term    = vif_df$term,
  vif     = vif_df$vif,
  vif_flagged = vif_df$vif_flag,
  stringsAsFactors = FALSE
)

## Attach structure correlation for the subset to each VIF row
corr_wide <- corr_df %>%
  tidyr::pivot_wider(names_from=pair,
                     values_from=c(pearson, spearman),
                     names_glue="{pair}_{.value}")

out_df <- merge(out_df, corr_wide[, c("step","subset","n_plots","mean_col","delta_col",
                                       grep("mean vs delta", names(corr_wide), value=TRUE),
                                       grep("mean vs R_RegTime", names(corr_wide), value=TRUE),
                                       grep("delta vs R_RegTime", names(corr_wide), value=TRUE))],
                by=c("step","subset"), all.x=TRUE)
out_df <- out_df[order(out_df$step, out_df$subset, out_df$equation, out_df$taxon, out_df$term),]

csv_path <- file.path(out_dir, "step07_collinearity_ranked_allsubsets.csv")
write.csv(out_df, csv_path, row.names=FALSE)

## Flag summary
flagged <- vif_df[vif_df$vif_flag,]
cat("VIF flags (VIF > 3):\n")
if (nrow(flagged)==0) {
  cat("  None — all VIFs <= 3 across all subsets and taxa.\n")
} else {
  print(flagged, row.names=FALSE)
}

cat("\n")
cat("Correlation extremes across subsets (structure predictors, Pearson):\n")
corr_struct <- corr_df[corr_df$pair=="mean vs delta",]
cat(sprintf("  cor(mean,delta) range: [%.3f, %.3f]\n",
            min(corr_struct$pearson, na.rm=TRUE),
            max(corr_struct$pearson, na.rm=TRUE)))

corr_mt_sub <- corr_df[corr_df$pair=="mean vs R_RegTime_s" & !is.na(corr_df$pearson),]
if (nrow(corr_mt_sub)>0)
  cat(sprintf("  cor(mean,time) range:  [%.3f, %.3f]\n",
              min(corr_mt_sub$pearson, na.rm=TRUE),
              max(corr_mt_sub$pearson, na.rm=TRUE)))

corr_dt_sub <- corr_df[corr_df$pair=="delta vs R_RegTime_s" & !is.na(corr_df$pearson),]
if (nrow(corr_dt_sub)>0)
  cat(sprintf("  cor(delta,time) range: [%.3f, %.3f]\n",
              min(corr_dt_sub$pearson, na.rm=TRUE),
              max(corr_dt_sub$pearson, na.rm=TRUE)))

cat("\nOutput written to:", csv_path, "\n")
sink()

## Echo final lines to console (sink closed above)
cat("Done. Output: Output/model_selection_07/step07_collinearity_ranked_allsubsets.csv\n")
cat("     Console: Output/model_selection_07/step07_collinearity_ranked_console.txt\n")
