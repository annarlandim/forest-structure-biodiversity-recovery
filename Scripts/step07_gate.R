###############################################################################
## step07_gate.R  (v2 — coef name fix)
## Gate run: ants | step06 rec | Section A (rr_rich_mn)
## READ-ONLY: loads M1 posterior draws; no model fitting.
##
## brms parameter naming convention:
##   b_<resp_stripped>_<coef_verbatim>
##   where resp_stripped = gsub("[^[:alnum:]]","",response_variable_name)
##   and   coef_verbatim = predictor name WITH underscores preserved.
###############################################################################

suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(here)
})

## ---- output dirs -----------------------------------------------------------
out_dir  <- here("Output/model_selection_07")
sum_dir  <- here("Output/model_selection_07/step07_summaries")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(sum_dir,  showWarnings = FALSE, recursive = TRUE)

## ---- helpers ---------------------------------------------------------------
p_direction <- function(x) { pp <- mean(x > 0, na.rm=TRUE); max(pp, 1-pp) }

## NOTE (Fix 2): In the full loop, Section A skips ants and g_birds.
## This gate re-run is verification-only; the skip is NOT applied here.

summ_draws <- function(x, name) {
  if (all(is.na(x))) return(data.frame(quantity=name, median=NA_real_,
                                        q2.5=NA_real_, q97.5=NA_real_,
                                        P_direction=NA_real_, stringsAsFactors=FALSE))
  data.frame(
    quantity    = name,
    median      = median(x),
    q2.5        = quantile(x, 0.025),
    q97.5       = quantile(x, 0.975),
    P_direction = p_direction(x),
    stringsAsFactors = FALSE
  )
}

support_label <- function(med, lo, hi) {
  if (is.na(med)) return("ABSENT")
  excludes_zero <- (lo > 0) | (hi < 0)
  if (excludes_zero) return("supported")
  if (abs(med) < 0.05) return("null")
  return("ambiguous")
}

strip_resp <- function(x) gsub("[^[:alnum:]]", "", x)  ## for RESPONSE tags only

###############################################################################
## 1. Load model
###############################################################################
run_tag  <- "step06_rec_secA"
rds_path <- here("Output/Models_06/ants_rec_1.rds")
cat("Loading:", rds_path, "\n")
fit <- readRDS(rds_path)

###############################################################################
## 2. Path-set check
###############################################################################
cat("\n=== 1. PATH-SET CHECK ===\n")
fml      <- fit$formula
fml_list <- fml$forms

cat("All subformulas:\n")
print(fml)

path_check <- lapply(fml_list, function(f) all.vars(f$formula)[-1])
for (nm in names(path_check))
  cat(sprintf("  %-18s: %s\n", nm, paste(path_check[[nm]], collapse=", ")))

## Identify structural response tags from fit$family
fam_names <- names(fit$family)
cat("\nfit$family names:", paste(fam_names, collapse=", "), "\n")

mean_tag <- delta_tag <- rich_tag <- NULL
for (fn in fam_names) {
  if (fn == "abundance") next
  if (fn %in% c("rrrichmn","rawrich")) { rich_tag <- fn; next }
  resp_var <- as.character(fml_list[[fn]]$formula[[2]])
  if (grepl("Mean|mean", resp_var)) mean_tag  <- fn
  else                              delta_tag <- fn
}
rich_tag <- if ("rrrichmn" %in% fam_names) "rrrichmn" else "rawrich"

## Raw variable names (with underscores, as in data)
mean_var_raw  <- as.character(fml_list[[mean_tag]]$formula[[2]])
delta_var_raw <- as.character(fml_list[[delta_tag]]$formula[[2]])
mean_s        <- paste0(mean_var_raw,  "_s")
delta_s       <- paste0(delta_var_raw, "_s")

## brms response-stripped tags
mean_rtag  <- strip_resp(mean_var_raw)
delta_rtag <- strip_resp(delta_var_raw)
rich_rtag  <- rich_tag      # already clean (rrrichmn / rawrich)
abun_rtag  <- "abundance"

cat(sprintf("\nIdentified: mean=%s | delta=%s | rich=%s\n", mean_tag, delta_tag, rich_tag))
cat(sprintf("Var names: mean=%s | delta=%s\n", mean_var_raw, delta_var_raw))
cat(sprintf("Scaled names: mean=%s | delta=%s\n", mean_s, delta_s))
cat(sprintf("Resp tags: mean=%s | delta=%s | rich=%s\n", mean_rtag, delta_rtag, rich_rtag))

rhs_mean  <- path_check[[mean_tag]]
rhs_delta <- path_check[[delta_tag]]
rhs_abun  <- path_check[["abundance"]]
rhs_rich  <- path_check[[rich_tag]]

has_time_mean  <- "R_RegTime_s" %in% rhs_mean
has_time_delta <- "R_RegTime_s" %in% rhs_delta
has_time_abun  <- "R_RegTime_s" %in% rhs_abun
has_time_rich  <- "R_RegTime_s" %in% rhs_rich
has_mean_abun  <- mean_s        %in% rhs_abun
has_delta_abun <- delta_s       %in% rhs_abun   # delta->abundance path?
has_mean_rich  <- mean_s        %in% rhs_rich
has_delta_rich <- delta_s       %in% rhs_rich
has_abun_rich  <- "abundance_s" %in% rhs_rich

cat("\n--- Path presence ---\n")
cat(sprintf("  time -> mean    (t_mean)  : %s\n",  has_time_mean))
cat(sprintf("  time -> delta   (t_delta) : %s\n",  has_time_delta))
cat(sprintf("  time -> abun    (t_abun)  : %s  [Fix 1: contributes time_abund_energy if also abun->rich]\n", has_time_abun))
cat(sprintf("  time -> rich    (t_rich)  : %s\n",  has_time_rich))
cat(sprintf("  mean -> abun    (a_mean)  : %s\n",  has_mean_abun))
cat(sprintf("  delta -> abun   (a_delta) : %s  [key check]\n", has_delta_abun))
cat(sprintf("  mean -> rich    (m_rich)  : %s\n",  has_mean_rich))
cat(sprintf("  delta -> rich   (d_rich)  : %s\n",  has_delta_rich))
cat(sprintf("  abun -> rich    (b_abund) : %s\n",  has_abun_rich))

###############################################################################
## 3. Literal parameter names + mapping
###############################################################################
cat("\n=== 2. LITERAL b_* PARAMETER NAMES IN DRAWS ===\n")
draws <- as_draws_df(fit)
b_cols <- sort(grep("^b_", names(draws), value=TRUE))
cat(paste(b_cols, collapse="\n"), "\n")

## brms naming: b_<resp_stripped>_<coef_verbatim>
## coef verbatim = predictor name as it appears in the data / formula
mk_b <- function(resp_rtag, coef_verbatim) paste0("b_", resp_rtag, "_", coef_verbatim)

p_a_mean  <- mk_b(abun_rtag,  mean_s)          # b_abundance_Rec_MeanIndex1_s
p_a_delta <- mk_b(abun_rtag,  delta_s)
p_t_abun  <- mk_b(abun_rtag,  "R_RegTime_s")  # Fix 1: time->abun path
p_b_abund <- mk_b(rich_rtag,  "abundance_s")
p_d_rich  <- mk_b(rich_rtag,  delta_s)
p_m_rich  <- mk_b(rich_rtag,  mean_s)
p_t_rich  <- mk_b(rich_rtag,  "R_RegTime_s")
p_t_mean  <- mk_b(mean_rtag,  "R_RegTime_s")
p_t_delta <- mk_b(delta_rtag, "R_RegTime_s")

## Validate against actual draws
check_param <- function(nm, pn, present_flag) {
  if (!present_flag) { cat(sprintf("  %-18s -> ABSENT (path not in model)\n", nm)); return("ABSENT") }
  if (pn %in% names(draws)) {
    cat(sprintf("  %-18s -> %s  [FOUND]\n", nm, pn)); return(pn)
  }
  cat(sprintf("  %-18s -> NOT FOUND in draws (tried: %s)\n", nm, pn))
  return("ABSENT")
}

cat("\n--- Parameter mapping ---\n")
mapping <- list(
  a_mean  = check_param("a_mean",  p_a_mean,  has_mean_abun),
  a_delta = check_param("a_delta", p_a_delta, has_delta_abun),
  t_abun  = check_param("t_abun",  p_t_abun,  has_time_abun),   # Fix 1
  b_abund = check_param("b_abund", p_b_abund, has_abun_rich),
  d_rich  = check_param("d_rich",  p_d_rich,  has_delta_rich),
  m_rich  = check_param("m_rich",  p_m_rich,  has_mean_rich),
  t_rich  = check_param("t_rich",  p_t_rich,  has_time_rich),
  t_mean  = check_param("t_mean",  p_t_mean,  has_time_mean),
  t_delta = check_param("t_delta", p_t_delta, has_time_delta)
)

cat("\n--- Final mapping ---\n")
for (nm in names(mapping)) cat(sprintf("  %-18s -> %s\n", nm, mapping[[nm]]))

###############################################################################
## 4. Fixed-effects table (from draws for consistency)
###############################################################################
cat("\n=== 3. FIXED-EFFECTS TABLE ===\n")
fixef_rows <- lapply(b_cols, function(p) {
  x <- draws[[p]]
  data.frame(param=p, median=round(median(x),4),
             q2.5=round(quantile(x,0.025),4), q97.5=round(quantile(x,0.975),4),
             P_direction=round(p_direction(x),4), stringsAsFactors=FALSE)
})
fixef_tbl <- do.call(rbind, fixef_rows)
rownames(fixef_tbl) <- NULL
print(fixef_tbl, row.names=FALSE)

cat("\n--- Bayes R2 ---\n")
r2_result <- tryCatch({
  r2 <- bayes_R2(fit, summary=TRUE)
  r2_df <- as.data.frame(r2); r2_df$response <- rownames(r2_df)
  print(r2_df[,c("response","Estimate","Q2.5","Q97.5")]); r2_df
}, error=function(e){ cat("Bayes R2 failed:", conditionMessage(e), "\n"); NULL })

###############################################################################
## 5. Hypothesis decomposition
###############################################################################
cat("\n=== 4. HYPOTHESIS DECOMPOSITION ===\n")

get_draws_vec <- function(pname) {
  if (pname=="ABSENT") rep(NA_real_, nrow(draws)) else draws[[pname]]
}

d_a_mean  <- get_draws_vec(mapping[["a_mean"]])
d_a_delta <- get_draws_vec(mapping[["a_delta"]])
d_t_abun  <- get_draws_vec(mapping[["t_abun"]])   # Fix 1
d_b_abund <- get_draws_vec(mapping[["b_abund"]])
d_d_rich  <- get_draws_vec(mapping[["d_rich"]])
d_m_rich  <- get_draws_vec(mapping[["m_rich"]])
d_t_rich  <- get_draws_vec(mapping[["t_rich"]])
d_t_mean  <- get_draws_vec(mapping[["t_mean"]])
d_t_delta <- get_draws_vec(mapping[["t_delta"]])

H1               <- d_a_mean * d_b_abund
H2               <- d_d_rich
H3               <- d_t_rich
H4_mean          <- d_t_mean  * d_a_mean  * d_b_abund
H4_delta         <- d_t_delta * d_d_rich
mean_direct_res  <- d_t_mean  * d_m_rich
delta_energy     <- d_a_delta * d_b_abund
H4_delta_energy  <- d_t_delta * d_a_delta * d_b_abund
time_abund_energy <- d_t_abun * d_b_abund   # Fix 1: time->abun->rich

is_absent <- function(x) all(is.na(x))

## Build total_time from ALL non-absent time-originating routes to richness:
##   H3                (t_rich)
##   time_abund_energy (t_abun * b_abund)          [Fix 1 — NEW]
##   mean_direct_res   (t_mean * m_rich)
##   H4_mean           (t_mean * a_mean * b_abund)
##   H4_delta          (t_delta * d_rich)
##   H4_delta_energy   (t_delta * a_delta * b_abund)
time_comps  <- list()
time_labels <- character(0)
if (!is_absent(H3))               { time_comps[["H3"]]               <- H3;               time_labels <- c(time_labels,"H3") }
if (!is_absent(time_abund_energy)){ time_comps[["time_abund_energy"]] <- time_abund_energy; time_labels <- c(time_labels,"time_abund_energy") }
if (!is_absent(mean_direct_res))  { time_comps[["mean_direct_res"]]  <- mean_direct_res;  time_labels <- c(time_labels,"mean_direct_res") }
if (!is_absent(H4_mean))          { time_comps[["H4_mean"]]          <- H4_mean;          time_labels <- c(time_labels,"H4_mean") }
if (!is_absent(H4_delta))         { time_comps[["H4_delta"]]         <- H4_delta;         time_labels <- c(time_labels,"H4_delta") }
if (!is_absent(H4_delta_energy))  { time_comps[["H4_delta_energy"]]  <- H4_delta_energy;  time_labels <- c(time_labels,"H4_delta_energy") }
total_time_formula <- paste(time_labels, collapse=" + ")
total_time <- if (length(time_comps)>0) Reduce("+", time_comps) else rep(NA_real_, nrow(draws))

cat(sprintf("total_time summation formula (%d routes):\n  %s\n\n",
            length(time_comps), total_time_formula))
## Sanity-check approximate medians for time_abund_energy
cat(sprintf("  [check] median(t_abun)=%.4f * median(b_abund)=%.4f => approx %.4f\n",
            median(d_t_abun, na.rm=TRUE), median(d_b_abund, na.rm=TRUE),
            median(d_t_abun, na.rm=TRUE)*median(d_b_abund, na.rm=TRUE)))
cat(sprintf("  [check] median(time_abund_energy per draw)=%.4f\n\n",
            median(time_abund_energy, na.rm=TRUE)))

quant_list <- list(
  H1                = H1,
  H2                = H2,
  H3                = H3,
  H4_mean           = H4_mean,
  H4_delta          = H4_delta,
  mean_direct_res   = mean_direct_res,
  delta_energy      = delta_energy,
  H4_delta_energy   = H4_delta_energy,
  time_abund_energy = time_abund_energy,   # Fix 1
  total_time        = total_time
)

decomp_tbl <- do.call(rbind, lapply(names(quant_list), function(nm)
  summ_draws(quant_list[[nm]], nm)))
rownames(decomp_tbl) <- NULL
decomp_tbl[,-1] <- lapply(decomp_tbl[,-1], function(x) round(x,4))
print(decomp_tbl, row.names=FALSE)

###############################################################################
## 6. Support matrix row
###############################################################################
cat("\n=== 5. SUPPORT MATRIX ROW ===\n")
support_tbl <- do.call(rbind, lapply(1:nrow(decomp_tbl), function(i) {
  r <- decomp_tbl[i,]
  data.frame(taxon="ants", step="06", subset="rec", section="A",
             quantity=r$quantity,
             support=support_label(r$median, r$q2.5, r$q97.5),
             median=r$median, q2.5=r$q2.5, q97.5=r$q97.5, P_dir=r$P_direction,
             stringsAsFactors=FALSE)
}))
print(support_tbl, row.names=FALSE)

###############################################################################
## 7. Trimmed-diagram spec
###############################################################################
cat("\n=== 6. TRIMMED-DIAGRAM SPEC ===\n")
trimmed_tbl <- transform(fixef_tbl, keep_flag = (q2.5 > 0) | (q97.5 < 0))
print(trimmed_tbl, row.names=FALSE)

###############################################################################
## 8. Write outputs
###############################################################################
cat("\n=== WRITING OUTPUTS ===\n")
write.csv(fixef_tbl,  file.path(out_dir, paste0("step07_fullmodel_fixef_",  run_tag,".csv")), row.names=FALSE)
write.csv(decomp_tbl, file.path(out_dir, paste0("step07_decomposition_",    run_tag,".csv")), row.names=FALSE)
write.csv(support_tbl,file.path(out_dir, paste0("step07_support_matrix_",   run_tag,".csv")), row.names=FALSE)
write.csv(trimmed_tbl,file.path(out_dir, paste0("step07_trimmed_paths_",    run_tag,".csv")), row.names=FALSE)
write.csv(data.frame(key="total_time_formula",value=total_time_formula),
          file.path(out_dir, paste0("step07_decomp_meta_", run_tag,".csv")), row.names=FALSE)

sum_path <- file.path(sum_dir, paste0("summary_ants_", run_tag, ".txt"))
sink(sum_path)
cat("=== summary(fit) — ants | step06 rec | Section A ===\n")
print(summary(fit))
sink()
cat("Written:", sum_path, "\n")

cat("\n=== GATE RUN COMPLETE — ants | step06 rec | Section A ===\n")
cat("Awaiting approval before looping.\n")
