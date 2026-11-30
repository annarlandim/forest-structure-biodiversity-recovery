#############################################################
## 03_PCAs.R
## PCAs of the structure variables (all plots, for the VIFs; recovery plots only, for the SEMs) and projection of old-growth plots onto the recovery axes
##
## Input : Data/Processed/exp_data.csv
## Output: Data/Processed/{pca_indexes.csv, pca_indexes_rec.csv, pca_outputs_rec.rds, pca_indexes_rec_og_proj.csv}
#############################################################

##########################
## Mean and delta index ##
##########################

# Loading the plot-level structure data:

exp_data <- read.csv(file = here("Data/Processed/exp_data.csv"))
str(exp_data)
exp_data$R_RegTime <- dense_rank(exp_data$RegTime)

# PCA ALL (recovery + old-growth plots; used only for the "all plots" VIFs in 04_VIFs.R)

pca_data_all <- exp_data %>%
  mutate(
    std_mean_vvh = scale((mean_vvh)^3),
    std_mean_scl = scale((mean_scl)^3),
    std_mean_cnh = scale(mean_cnh),

    std_delta_vvh = scale((delta_vvh)^(1/3)),
    std_delta_scl = scale((delta_scl)^2),
    std_delta_cnh = scale(sqrt(delta_cnh))
  )

pca_mean_all <- principal(pca_data_all[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")
pca_delta_all <- principal(pca_data_all[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

pca_ind_all <- exp_data %>% select(Plot_ID, Treatment2, RegTime)
pca_ind_all$MeanIndex1  <- as.numeric(pca_mean_all$scores)
pca_ind_all$DeltaIndex1 <- as.numeric(pca_delta_all$scores)
str(pca_ind_all)

write.csv(pca_ind_all, file = here("Data/Processed/pca_indexes.csv"), row.names = FALSE)

# Separating between old-growth and recovery

# Preparing the data for the PCAs:

data_rec <- exp_data %>% filter(Treatment2 != "old-growth forest")
data_rec_pasture <- exp_data %>% filter(Treatment2 %in% c("active pasture", "pasture regeneration early", "pasture regeneration late"))
data_rec_cacao <- exp_data %>% filter(Treatment2 %in% c("active cacao", "cacao regeneration early", "cacao regeneration late"))

data_og <- exp_data %>% filter(Treatment2 == "old-growth forest")
data_og <- data_og %>%
  mutate(
    mean_cnh  = if_else(is.na(mean_cnh),  mean(mean_cnh,  na.rm = TRUE), mean_cnh),
    delta_cnh = if_else(is.na(delta_cnh), mean(delta_cnh, na.rm = TRUE), delta_cnh)
  )

# PCA REC

hist(exp(data_rec$mean_vvh))
hist((data_rec$mean_scl)^3)
hist(data_rec$mean_enl)
hist(data_rec$mean_cnh)
ggpairs(data.frame(
  t_mean_vvh = exp(data_rec$mean_vvh),
  t_mean_scl = (data_rec$mean_scl)^3,
  # mean_enl   = data_rec$mean_enl,
  mean_cnh   = data_rec$mean_cnh
))

hist((data_rec$delta_vvh)^(1/3))
hist(exp(data_rec$delta_scl))
hist(sqrt(data_rec$delta_cnh))
ggpairs(data.frame(
  t_delta_vvh = (data_rec$delta_vvh)^(1/3),
  t_delta_scl = exp(data_rec$delta_scl),
  # t_delta_enl   = sqrt(data_rec$delta_enl),
  t_delta_cnh   = sqrt(data_rec$delta_cnh)
))

pca_data_rec <- data_rec %>%
  mutate(
    t_mean_vvh = exp(data_rec$mean_vvh),
    t_mean_scl = (data_rec$mean_scl)^3,
    # t_mean_agb = log1p(mean_agb),
    std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    # std_mean_enl = scale(mean_enl),
    std_mean_cnh = scale(mean_cnh),
    # std_mean_agb = scale(t_mean_agb),
    # std_mean_ssci = scale(mean_ssci),
    
    t_delta_vvh = (data_rec$delta_vvh)^(1/3),
    t_delta_scl = exp(data_rec$delta_scl),
    t_delta_cnh = sqrt(delta_cnh),
    # t_delta_agb = sqrt(delta_agb),
    # t_delta_ssci = sqrt(delta_ssci),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    # std_delta_enl = scale(delta_enl),
    std_delta_cnh = scale(t_delta_cnh)
    # std_delta_agb = scale(t_delta_agb),
  )


pca_mean_rec <- principal(pca_data_rec[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_rec <- as.data.frame(pca_mean_rec$scores) 
mean_index_rec$Plot_ID <- data_rec$Plot_ID
colnames(mean_index_rec)[1] <- c("Rec_MeanIndex1")

mean_loadings_rec <- as.data.frame(pca_mean_rec$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_rec)[1] <- c("Rec_MeanIndex1")

pca_delta_rec <- principal(pca_data_rec[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index_rec <- as.data.frame(pca_delta_rec$scores) 
delta_index_rec$Plot_ID <- data_rec$Plot_ID
colnames(delta_index_rec)[1] <- c("Rec_DeltaIndex1")

delta_loadings_rec <- as.data.frame(pca_delta_rec$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings_rec)[1] <- c("Rec_DeltaIndex1")

# Plotting

plot_pca_mean_rec <- ggplot() +
  geom_point(data = mean_index_rec, aes(x = Rec_MeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_rec, aes(x = Rec_MeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_rec,
               aes(x = 0, xend = Rec_MeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_rec,
            aes(x = Rec_MeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean_rec$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_rec

plot_pca_delta_rec <- ggplot() +
  # points
  geom_point(data = delta_index_rec, aes(x = Rec_DeltaIndex1, y = 0
                                     # DeltaIndex2
  ), size = 2, alpha = 0.6) +
  # labels
  geom_text(data = delta_index_rec, aes(x = Rec_DeltaIndex1, y = 0
                                    # DeltaIndex2
                                    , label = Plot_ID),
            size = 2.5, vjust = -0.5) +
  # arrows
  geom_segment(data = delta_loadings_rec,
               aes(x = 0,  xend = Rec_DeltaIndex1 * 3
                   , y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_rec))
                   # y = 0, , yend = DeltaIndex2 * 3
               ),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  # arrow labels
  geom_text(data = delta_loadings_rec,
            aes(x = Rec_DeltaIndex1 * 3 * 1.15, 
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_rec)),
                # y = DeltaIndex2 * 3 * 1.15,
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Deltas",
       x = paste0("PC1 (", round(pca_delta_rec$Vaccounted[2,1]*100, 1), "% variance)"),
       y = ""
  ) +
  theme_classic()
plot_pca_delta_rec

# enl does not work here

# Checking for correlation among indices:

pca_ind_rec <- data_rec %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index_rec, by = "Plot_ID") %>%
  left_join(delta_index_rec, by = "Plot_ID") %>%
  mutate(R_RegTime = dense_rank(RegTime))   # rank within recovery plots
str(pca_ind_rec)

plot(Rec_MeanIndex1 ~ R_RegTime, data = pca_ind_rec)
plot(Rec_DeltaIndex1 ~ R_RegTime, data = pca_ind_rec)
plot(Rec_DeltaIndex1 ~ Rec_MeanIndex1, data = pca_ind_rec)

cor(pca_ind_rec$Rec_MeanIndex1, pca_ind_rec$Rec_DeltaIndex1)
cor(pca_ind_rec$Rec_MeanIndex1, pca_ind_rec$R_RegTime)
cor(pca_ind_rec$Rec_DeltaIndex1, pca_ind_rec$R_RegTime)

write.csv(pca_ind_rec, file = here("Data/Processed/pca_indexes_rec.csv"), row.names = FALSE)

saveRDS(list(
  pca_mean_rec    = pca_mean_rec,
  pca_delta_rec   = pca_delta_rec,
  mean_loadings_rec  = mean_loadings_rec,
  delta_loadings_rec  = delta_loadings_rec
), here("Data/Processed/", "pca_outputs_rec.rds"))

# =============================================================
# Project old-growth plots onto the recovery-fitted PCA axes,
# then add them to Fig. 3 (panels A-D)
#
# Why not use pca_mean_og / pca_delta_og directly:
# those are separate PCA fits with different transformations
# and different scale() centering, so their scores are NOT on
# the same axis as Rec_MeanIndex1 / Rec_DeltaIndex1. We instead
# score data_og using the loadings and standardization already
# fitted on data_rec (pca_mean_rec / pca_delta_rec).
# =============================================================

formals(psych::principal)$impute
impute_fun <- median

score_like_principal <- function(newdata_std, refdata_std, weights) {
  # 1. impute NAs using the REFERENCE (recovery) columns' central value
  ref_fill <- apply(refdata_std, 2, impute_fun, na.rm = TRUE)
  
  ref_imp <- refdata_std
  for (j in seq_len(ncol(ref_imp))) {
    ref_imp[is.na(ref_imp[, j]), j] <- ref_fill[j]
  }
  
  new_imp <- newdata_std
  for (j in seq_len(ncol(new_imp))) {
    new_imp[is.na(new_imp[, j]), j] <- ref_fill[j]
  }
  
  # 2. re-standardize using the IMPUTED reference matrix's center/scale
  ctr <- colMeans(ref_imp)
  scl <- apply(ref_imp, 2, sd)
  new_scaled <- sweep(sweep(new_imp, 2, ctr, "-"), 2, scl, "/")
  
  # 3. multiply by the fitted weights
  as.numeric(new_scaled %*% weights)
}
mean_vars  <- c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")
delta_vars <- c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")
ref_mean_std  <- as.matrix(pca_data_rec[, mean_vars])
ref_delta_std <- as.matrix(pca_data_rec[, delta_vars])

# VERIFY on the recovery plots themselves — this must now be ~0
check <- score_like_principal(ref_mean_std, ref_mean_std, pca_mean_rec$weights)
max(abs(check - mean_index_rec$Rec_MeanIndex1), na.rm = TRUE)

check_d <- score_like_principal(ref_delta_std, ref_delta_std, pca_delta_rec$weights)
max(abs(check_d - delta_index_rec$Rec_DeltaIndex1), na.rm = TRUE)

pca_data_og_on_rec_axis <- data_og %>%
  mutate(
    t_mean_vvh  = exp(mean_vvh),
    t_mean_scl  = (mean_scl)^3,
    
    t_delta_vvh = (delta_vvh)^(1/3),
    t_delta_scl = exp(delta_scl),
    t_delta_cnh = sqrt(delta_cnh)
  )

std_with_rec_params <- function(x_new, x_rec_ref) {
  (x_new - mean(x_rec_ref, na.rm = TRUE)) / sd(x_rec_ref, na.rm = TRUE)
}

pca_data_og_on_rec_axis <- pca_data_og_on_rec_axis %>%
  mutate(
    std_mean_vvh  = std_with_rec_params(t_mean_vvh,  pca_data_rec$t_mean_vvh),
    std_mean_scl  = std_with_rec_params(t_mean_scl,  pca_data_rec$t_mean_scl),
    std_mean_cnh  = std_with_rec_params(mean_cnh,    pca_data_rec$mean_cnh),
    
    std_delta_vvh = std_with_rec_params(t_delta_vvh, pca_data_rec$t_delta_vvh),
    std_delta_scl = std_with_rec_params(t_delta_scl, pca_data_rec$t_delta_scl),
    std_delta_cnh = std_with_rec_params(t_delta_cnh, pca_data_rec$t_delta_cnh)
  )

og_mean_scores  <- score_like_principal(
  as.matrix(pca_data_og_on_rec_axis[, mean_vars]),  ref_mean_std,  pca_mean_rec$weights)
og_delta_scores <- score_like_principal(
  as.matrix(pca_data_og_on_rec_axis[, delta_vars]), ref_delta_std, pca_delta_rec$weights)

mean_index_og_proj  <- data.frame(Plot_ID = data_og$Plot_ID,
                                  Rec_MeanIndex1 = og_mean_scores,  Group = "Old-growth")
delta_index_og_proj <- data.frame(Plot_ID = data_og$Plot_ID,
                                  Rec_DeltaIndex1 = og_delta_scores, Group = "Old-growth")

# Plotting

plot_pca_mean_og <- ggplot() +
  geom_point(data = mean_index_og_proj, aes(x = Rec_MeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_og_proj, aes(x = Rec_MeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_rec,
               aes(x = 0, xend = Rec_MeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_rec,
            aes(x = Rec_MeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean_rec$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_og

plot_pca_delta_og <- ggplot() +
  geom_point(data = delta_index_og_proj, aes(x = Rec_DeltaIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = delta_index_og_proj, aes(x = Rec_DeltaIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = delta_loadings_rec,
               aes(x = 0, xend = Rec_DeltaIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_rec))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = delta_loadings_rec,
            aes(x = Rec_DeltaIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_rec)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Delta",
       x = paste0("PC1 (", round(pca_delta_rec$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_delta_og

# Checking for correlation among indices:

pca_ind_og <- data_og %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index_og_proj, by = "Plot_ID") %>%
  left_join(select(delta_index_og_proj, -Group), by = "Plot_ID")
str(pca_ind_og)

plot(Rec_DeltaIndex1 ~ Rec_MeanIndex1, data = pca_ind_og)

cor(pca_ind_og$Rec_MeanIndex1, pca_ind_og$Rec_DeltaIndex1)

## Correlation = 0.57

# Saving

write.csv(pca_ind_og, file = here("Data/Processed/pca_indexes_rec_og_proj.csv"), row.names = FALSE)
