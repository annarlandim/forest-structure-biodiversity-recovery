# First, superficial check

ms <- here("Output/model_selection")

taxa <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
          "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")

# --- read one value from a file that may be comma- OR semicolon-separated ---
read_field <- function(file, field) {
  raw <- readLines(file, warn = FALSE)
  raw <- raw[nzchar(gsub("[;, ]", "", raw))]      # drop blank/filler lines
  if (length(raw) < 2) return(NA_character_)
  sep <- if (grepl(";", raw[1])) ";" else ","
  header <- strsplit(gsub('"', '', raw[1]), sep)[[1]]
  vals   <- strsplit(gsub('"', '', raw[2]), sep)[[1]]
  idx <- which(header == field)
  if (length(idx) == 0 || idx > length(vals)) return(NA_character_)
  vals[idx]
}

# --- read an R2 estimate by parameter name, any format ---
get_r2 <- function(tx, param) {
  f <- file.path(ms, paste0(tx, "_a_bayes_r2.csv"))
  raw <- readLines(f, warn = FALSE)
  line <- raw[grepl(param, raw)]
  if (length(line) == 0) return(NA_real_)
  sep <- if (grepl(";", line[1])) ";" else ","
  parts <- strsplit(gsub('"', '', line[1]), sep)[[1]]
  # estimate is the field right after the parameter name
  p_idx <- which(grepl(param, parts))[1]
  as.numeric(parts[p_idx + 1])
}

summary_tbl <- map_dfr(taxa, function(tx) {
  win_f <- file.path(ms, paste0(tx, "_a_stage1_winner.csv"))
  tibble(
    taxon        = tx,
    winner       = read_field(win_f, "winner_number"),
    top_model    = read_field(win_f, "top_elpd_model"),       # NA for old-format files
    base_differs = read_field(win_f, "stage2_base_differs_from_top"),
    R2_richness  = round(get_r2(tx, "R2rrrichmn"), 4),
    R2_abundance = round(get_r2(tx, "R2abundance"), 3)
  )
})
print(summary_tbl, n = 14)

# pasture

ms <- here("Output/model_selection")
taxa <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
          "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")

# --- read one value from a file that may be comma- OR semicolon-separated ---
read_field <- function(file, field) {
  if (!file.exists(file)) return(NA_character_)          # guard: file may not exist yet
  raw <- readLines(file, warn = FALSE)
  raw <- raw[nzchar(gsub("[;, ]", "", raw))]
  if (length(raw) < 2) return(NA_character_)
  sep <- if (grepl(";", raw[1])) ";" else ","
  header <- strsplit(gsub('"', '', raw[1]), sep)[[1]]
  vals   <- strsplit(gsub('"', '', raw[2]), sep)[[1]]
  idx <- which(header == field)
  if (length(idx) == 0 || idx > length(vals)) return(NA_character_)
  vals[idx]
}

# --- read an R2 estimate by parameter name, any format ---
get_r2 <- function(tx, param) {
  f <- file.path(ms, paste0(tx, "_p_bayes_r2.csv"))       # _p_
  if (!file.exists(f)) return(NA_real_)                   # guard
  raw <- readLines(f, warn = FALSE)
  line <- raw[grepl(param, raw)]
  if (length(line) == 0) return(NA_real_)
  sep <- if (grepl(";", line[1])) ";" else ","
  parts <- strsplit(gsub('"', '', line[1]), sep)[[1]]
  p_idx <- which(grepl(param, parts))[1]
  as.numeric(parts[p_idx + 1])
}

summary_tbl <- map_dfr(taxa, function(tx) {
  win_f <- file.path(ms, paste0(tx, "_p_stage1_winner.csv"))   # _p_
  tibble(
    taxon        = tx,
    winner       = read_field(win_f, "winner_number"),
    top_model    = read_field(win_f, "top_elpd_model"),
    base_differs = read_field(win_f, "stage2_base_differs_from_top"),
    R2_richness  = round(get_r2(tx, "R2rrrichmn"), 4),
    R2_abundance = round(get_r2(tx, "R2abundance"), 3)
  )
})
print(summary_tbl, n = 14)

# Second, deep check

## For raw richness

DATASET <- "c"                       # "a" / "p" / "c"
MODELS_DIR <- here::here("Output/Models")
MOMENT_MATCH <- TRUE

taxa <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
          "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")
BOTH_PATHWAYS <- c("1" = TRUE, "2" = TRUE, "3" = FALSE, "4" = FALSE)

# ---- raw-richness models carry the _rr suffix ----

model_path <- function(tx, d, tag)
  file.path(MODELS_DIR, paste0(tx, "_", d, "_rr_", tag, ".rds"))
load_model <- function(tx, d, tag) {
  p <- model_path(tx, d, tag); if (!file.exists(p)) return(NULL)
  tryCatch(readRDS(p), error = function(e) NULL)
}
get_loo <- function(fit) {
  if (is.null(fit)) return(NULL)
  out <- tryCatch(loo::loo(fit, moment_match = MOMENT_MATCH),
                  error = function(e) NULL, warning = function(w) NULL)
  if (!inherits(out, "loo")) out <- tryCatch(loo::loo(fit), error = function(e) NULL)
  out
}

# ---- flexible R2 row finders (raw_rich tag may be R2rawrich or R2raw_rich) ----
get_r2_value <- function(r2, which = c("richness","abundance")) {
  which <- match.arg(which)
  rn <- rownames(r2)
  patt <- if (which == "richness") "rich" else "abund"
  hit <- rn[grepl(patt, rn, ignore.case = TRUE)][1]
  if (is.na(hit)) return(NA_real_)
  r2[hit, "Estimate"]
}

derive_winner <- function(s1_comp) {
  df <- as.data.frame(s1_comp); df$mnum <- sub(".*_", "", rownames(df))
  top <- df$mnum[1]
  in_tie <- abs(df$elpd_diff) <= 2 * df$se_diff; in_tie[1] <- TRUE
  tied <- df$mnum[in_tie]
  if (length(tied) == 1) return(list(winner = top, top = top, tie_set = top))
  tied_both <- tied[BOTH_PATHWAYS[tied]]
  winner <- if ("2" %in% tied_both) "2" else
    if (length(tied_both)) tied_both[which.min(as.integer(tied_both))] else top
  list(winner = winner, top = top, tie_set = paste(sort(tied), collapse = ","))
}

simplicity_rank <- function(lbl, tx) {
  if (grepl("_4_rr$|_4$", lbl)) return(1)
  if (grepl("_3_rr$|_3$", lbl)) return(2)
  if (grepl("_5_rr$|_6_rr$|_5$|_6$", lbl)) return(3)
  if (grepl("_2_rr$|_2$", lbl)) return(4)
  if (grepl("_1_rr$|_1$", lbl)) return(5)
  return(99)
}

d <- DATASET
results <- list()

for (tx in taxa) {
  cat("\n==================================================\n")
  cat(sprintf("  %s  (dataset = %s, RAW richness)\n", tx, d))
  cat("==================================================\n")
  
  s1 <- setNames(lapply(c("1","2","3","4"), function(m) load_model(tx, d, m)),
                 c("1","2","3","4"))
  if (any(vapply(s1, is.null, logical(1)))) { cat("  SKIP: Stage 1 incomplete\n"); next }
  s1_loo <- lapply(s1, get_loo); names(s1_loo) <- paste0(tx, "_", c("1","2","3","4"))
  s1_comp <- loo::loo_compare(x = s1_loo)
  cat("\n-- Stage 1 loo_compare --\n"); print(s1_comp)
  
  win <- derive_winner(s1_comp); w <- win$winner
  cat(sprintf("\n  Stage 2 base = Model %s (top elpd = Model %s, Stage1 tie = {%s})\n",
              w, win$top, win$tie_set))
  
  s2_5 <- load_model(tx, d, paste0(w, "_5")); s2_6 <- load_model(tx, d, paste0(w, "_6"))
  if (is.null(s2_5) || is.null(s2_6)) { cat("  SKIP: Stage 2 models missing\n"); next }
  l_5 <- get_loo(s2_5); l_6 <- get_loo(s2_6)
  
  combo <- list(
    s1_loo[[paste0(tx, "_3")]],
    s1_loo[[paste0(tx, "_", w)]],
    l_5, l_6)
  names(combo) <- c(paste0(tx, "_3"), paste0(tx, "_", w),
                    paste0(tx, "_", w, "_5"), paste0(tx, "_", w, "_6"))
  combo <- combo[!vapply(combo, is.null, logical(1))]
  combo_comp <- loo::loo_compare(x = combo)
  cat("\n-- Combined comparison (Model 3 vs Stage-2 set) --\n"); print(combo_comp)
  
  cdf <- as.data.frame(combo_comp); cdf$label <- rownames(cdf)
  nz_se <- cdf$se_diff[cdf$se_diff > 0]
  se_guard <- if (length(nz_se)) 3 * median(nz_se) else Inf
  cdf$degenerate <- cdf$se_diff > se_guard
  in_tie <- (abs(cdf$elpd_diff) <= 2 * cdf$se_diff) & !cdf$degenerate
  in_tie[1] <- TRUE
  tied <- cdf$label[in_tie]
  
  has_m3 <- any(grepl("_3$", tied))
  has_5  <- any(grepl("_5$", tied))
  has_6  <- any(grepl("_6$", tied))
  ranks <- vapply(tied, simplicity_rank, numeric(1), tx = tx)
  simplest_rank <- min(ranks)
  simplest_tied <- tied[ranks == simplest_rank]
  
  case <- if (length(tied) == 1) "single_clear_winner"
  else if (has_m3 && simplest_rank == 2) "M3_tied_structurefree_not_rejected"
  else if (has_5 && has_6 && simplest_rank == 3) "H1_H2_indistinguishable"
  else "simplest_tied_unique"
  
  cat(sprintf("\n  TIE SET: {%s}\n", paste(tied, collapse = ", ")))
  if (any(cdf$degenerate))
    cat(sprintf("  (excluded, anomalous se: %s)\n",
                paste(cdf$label[cdf$degenerate], collapse = ", ")))
  cat(sprintf("  CASE: %s | simplest tied: %s\n", case, paste(simplest_tied, collapse = ", ")))
  
  fit_for <- function(lbl) {
    if (lbl == paste0(tx, "_3"))              s1[["3"]]
    else if (lbl == paste0(tx, "_", w))       s1[[w]]
    else if (lbl == paste0(tx, "_", w, "_5")) s2_5
    else if (lbl == paste0(tx, "_", w, "_6")) s2_6
    else NULL
  }
  for (lbl in tied) {
    f <- fit_for(lbl)
    cat(sprintf("\n--- TIED MODEL: %s ---\n", lbl))
    print(summary(f))
    r2 <- tryCatch(bayes_R2(f), error = function(e) NULL)
    if (!is.null(r2)) { cat("  bayes_R2:\n"); print(round(r2, 4)) }
  }
  
  # capture R2 of the simplest tied model for the summary table
  simplest_fit <- fit_for(simplest_tied[1])
  r2s <- tryCatch(bayes_R2(simplest_fit), error = function(e) NULL)
  results[[tx]] <- tibble(
    taxon = tx, stage1_winner = w,
    tie_set = paste(tied, collapse = ","),
    case = case,
    simplest_tied = paste(simplest_tied, collapse = ","),
    R2_richness  = if (!is.null(r2s)) round(get_r2_value(r2s, "richness"), 4)  else NA,
    R2_abundance = if (!is.null(r2s)) round(get_r2_value(r2s, "abundance"), 3) else NA
  )
}

cat("\n\n=================== ACROSS TAXA (RAW richness) ===================\n")
print(as.data.frame(bind_rows(results)), row.names = FALSE)

## For rarified richness

DATASET <- "a"                       # "a" / "p" / "c"
MODELS_DIR <- here::here("Output/Models")
MOMENT_MATCH <- TRUE

taxa <- c("ants","bats","bees","dbtl","sbtl","frogs","ll_art","moths",
          "bact","f_birds","g_birds","g_mmls","sdlngs","noc_insc")
BOTH_PATHWAYS <- c("1" = TRUE, "2" = TRUE, "3" = FALSE, "4" = FALSE)

model_path <- function(tx, d, tag)
  file.path(MODELS_DIR, paste0(tx, "_", d, "_", tag, ".rds"))
load_model <- function(tx, d, tag) {
  p <- model_path(tx, d, tag); if (!file.exists(p)) return(NULL)
  tryCatch(readRDS(p), error = function(e) NULL)
}
get_loo <- function(fit) {
  if (is.null(fit)) return(NULL)
  out <- tryCatch(loo::loo(fit, moment_match = MOMENT_MATCH),
                  error = function(e) NULL, warning = function(w) NULL)
  if (!inherits(out, "loo")) out <- tryCatch(loo::loo(fit), error = function(e) NULL)
  out
}
derive_winner <- function(s1_comp) {
  df <- as.data.frame(s1_comp); df$mnum <- sub(".*_", "", rownames(df))
  top <- df$mnum[1]
  in_tie <- abs(df$elpd_diff) <= 2 * df$se_diff; in_tie[1] <- TRUE
  tied <- df$mnum[in_tie]
  if (length(tied) == 1) return(list(winner = top, top = top, tie_set = top))
  tied_both <- tied[BOTH_PATHWAYS[tied]]
  winner <- if ("2" %in% tied_both) "2" else
    if (length(tied_both)) tied_both[which.min(as.integer(tied_both))] else top
  list(winner = winner, top = top, tie_set = paste(sort(tied), collapse = ","))
}

# parameter count proxy for "simplicity" (fewer = simpler)
# M4 structure-only(intercept str) , M3 structure-free, single-pathway _5/_6,
# full base M2/M1. Lower number = simpler.
simplicity_rank <- function(lbl, tx) {
  if (grepl("_4$", lbl)) return(1)          # structure-only
  if (grepl("_3$", lbl)) return(2)          # structure-free (time+abundance)
  if (grepl("_5$|_6$", lbl)) return(3)      # single-pathway reductions
  if (grepl("_2$", lbl)) return(4)          # full mediation
  if (grepl("_1$", lbl)) return(5)          # partial (most paths)
  return(99)
}

d <- DATASET
results <- list()

for (tx in taxa) {
  cat("\n==================================================\n")
  cat(sprintf("  %s  (dataset = %s)\n", tx, d)); cat("==================================================\n")
  
  s1 <- setNames(lapply(c("1","2","3","4"), function(m) load_model(tx, d, m)),
                 c("1","2","3","4"))
  if (any(vapply(s1, is.null, logical(1)))) { cat("  SKIP: Stage 1 incomplete\n"); next }
  s1_loo <- lapply(s1, get_loo); names(s1_loo) <- paste0(tx, "_", c("1","2","3","4"))
  s1_comp <- loo::loo_compare(x = s1_loo)
  cat("\n-- Stage 1 loo_compare --\n"); print(s1_comp)
  
  win <- derive_winner(s1_comp); w <- win$winner
  cat(sprintf("\n  Stage 2 base = Model %s (top elpd = Model %s, Stage1 tie = {%s})\n",
              w, win$top, win$tie_set))
  
  s2_5 <- load_model(tx, d, paste0(w, "_5")); s2_6 <- load_model(tx, d, paste0(w, "_6"))
  if (is.null(s2_5) || is.null(s2_6)) { cat("  SKIP: Stage 2 models missing\n"); next }
  l_5 <- get_loo(s2_5); l_6 <- get_loo(s2_6)
  
  # ---- combined comparison: Model 3, Stage-2 base, H1_only, H2_only ----
  combo <- list(
    s1_loo[[paste0(tx, "_3")]],
    s1_loo[[paste0(tx, "_", w)]],
    l_5, l_6)
  names(combo) <- c(paste0(tx, "_3"), paste0(tx, "_", w),
                    paste0(tx, "_", w, "_5"), paste0(tx, "_", w, "_6"))
  combo <- combo[!vapply(combo, is.null, logical(1))]
  combo_comp <- loo::loo_compare(x = combo)
  cat("\n-- Combined comparison (Model 3 vs Stage-2 set) --\n"); print(combo_comp)
  
  cdf <- as.data.frame(combo_comp); cdf$label <- rownames(cdf)
  nz_se <- cdf$se_diff[cdf$se_diff > 0]
  se_guard <- if (length(nz_se)) 3 * median(nz_se) else Inf
  cdf$degenerate <- cdf$se_diff > se_guard
  in_tie <- (abs(cdf$elpd_diff) <= 2 * cdf$se_diff) & !cdf$degenerate
  in_tie[1] <- TRUE
  tied <- cdf$label[in_tie]
  
  # classify the situation
  has_m3   <- any(grepl("_3$", tied))
  has_5    <- any(grepl("_5$", tied))
  has_6    <- any(grepl("_6$", tied))
  m3_decisive <- !has_m3 && grepl("_3$", rownames(combo_comp)[1])  # 3 tops & is alone? handled below
  # simplest tied model(s)
  ranks <- vapply(tied, simplicity_rank, numeric(1), tx = tx)
  simplest_rank <- min(ranks)
  simplest_tied <- tied[ranks == simplest_rank]
  
  # case flags
  case <- if (length(tied) == 1) {
    "single_clear_winner"
  } else if (has_m3 && simplest_rank == 2) {
    "M3_tied_structurefree_not_rejected"
  } else if (has_5 && has_6 && simplest_rank == 3) {
    "H1_H2_indistinguishable"
  } else {
    "simplest_tied_unique"
  }
  cat(sprintf("\n  TIE SET: {%s}\n", paste(tied, collapse = ", ")))
  if (any(cdf$degenerate))
    cat(sprintf("  (excluded, anomalous se: %s)\n",
                paste(cdf$label[cdf$degenerate], collapse = ", ")))
  cat(sprintf("  CASE: %s | simplest tied: %s\n", case, paste(simplest_tied, collapse = ", ")))
  
  # ---- summary + R2 of EVERY model in the tie set ----
  fit_for <- function(lbl) {
    if (lbl == paste0(tx, "_3"))            s1[["3"]]
    else if (lbl == paste0(tx, "_", w))     s1[[w]]
    else if (lbl == paste0(tx, "_", w, "_5")) s2_5
    else if (lbl == paste0(tx, "_", w, "_6")) s2_6
    else NULL
  }
  for (lbl in tied) {
    f <- fit_for(lbl)
    cat(sprintf("\n--- TIED MODEL: %s ---\n", lbl))
    print(summary(f))
    r2 <- tryCatch(bayes_R2(f), error = function(e) NULL)
    if (!is.null(r2)) { cat("  bayes_R2:\n"); print(round(r2, 4)) }
  }
  
  results[[tx]] <- tibble(
    taxon = tx, stage1_winner = w,
    tie_set = paste(tied, collapse = ","),
    case = case,
    simplest_tied = paste(simplest_tied, collapse = ",")
  )
}

cat("\n\n=================== ACROSS TAXA ===================\n")
print(as.data.frame(bind_rows(results)), row.names = FALSE)



