###########
## Utils ##
###########

# Function to bootstrap species richness rarefaction using vegan

# boot_rarefy <- function(cm, n = 5, nboot = 999) {
#   
#   if ("Plot" %in% names(cm)) {
#     rownames(cm) <- cm$Plot
#     cm <- cm[ , names(cm) != "Plot"]
#   }
#   
#   abund    <- rowSums(cm)
#   eligible <- abund >= n
#   
#   result <- data.frame(
#     plot      = rownames(cm),
#     abundance = abund,
#     raw_rich  = vegan::specnumber(cm),
#     rr_rich_mn = vegan::specnumber(cm),  # default = raw richness for everyone
#     rr_rich_sd   = NA_real_                # default = NA for everyone
#   )
#   
#   # overwrite eligible plots with rarefied estimates
#   if (any(eligible)) {
#     cm_sub     <- cm[eligible, , drop = FALSE]
#     boot_array <- replicate(nboot, vegan::rrarefy(cm_sub, sample = n))
#     rich_boot  <- apply(boot_array, c(1, 3), function(x) sum(x > 0))
#     result$rr_rich_mn[eligible] <- rowMeans(rich_boot)
#     result$rr_rich_sd[eligible]   <- apply(rich_boot, 1, sd)
#   }
#   
#   result
# }

boot_rarefy <- function(cm, nboot = 999) {
  
  if ("Plot" %in% names(cm)) {
    rownames(cm) <- cm$Plot
    cm <- cm[ , names(cm) != "Plot"]
  }
  
  abund    <- rowSums(cm)
  nonzero  <- abund[abund > 0]
  n        <- max(floor(quantile(nonzero, 0.10)), 2)
  eligible <- abund >= n
  
  result <- data.frame(
    plot       = rownames(cm),
    abundance  = abund,
    raref_n    = n,
    raw_rich   = vegan::specnumber(cm),
    rr_rich_mn = vegan::specnumber(cm),
    rr_rich_sd = NA_real_
  )
  
  if (any(eligible)) {
    cm_sub <- cm[eligible, , drop = FALSE]
    
    # Compute richness inside the replicate loop -- never materialize
    # the full rarefied community matrix for all nboot replicates at once.
    rich_boot <- replicate(nboot, {
      rare_mat <- vegan::rrarefy(cm_sub, sample = n)
      rowSums(rare_mat > 0)
    })
    
    result$rr_rich_mn[eligible] <- rowMeans(rich_boot)
    result$rr_rich_sd[eligible] <- apply(rich_boot, 1, sd)
  }
  
  result
}
