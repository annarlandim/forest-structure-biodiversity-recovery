##########################
## Mean and delta index ##
##########################

# Preparing the data for the PCAs:

exp_data <- read.csv(file = "Data/Processed/exp_data.csv")
str(exp_data)

exp_data <- exp_data %>%
  mutate(
    std_mean_vvh = scale(mean_vvh),
    std_mean_enl = scale(mean_enl),
    std_mean_mfc = scale(mean_mfc),
    std_mean_cnh = scale(mean_cnh),
    std_mean_agb = scale(mean_agb),
    std_delta_vvh = scale(delta_vvh),
    std_delta_enl = scale(delta_enl),
    std_delta_mfc = scale(delta_mfc),
    std_delta_cnh = scale(delta_cnh),
    std_delta_agb = scale(delta_agb)
  )


# # Number of components to be used for the means' PCA:
# cor <- cor.smooth(exp_data[, c("mean_vvh", "mean_enl", "mean_mfc", "mean_cnh", "mean_agb")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=5)
# for(i in 1:1000){
#   permuted_data <- apply(exp_data[, c("mean_vvh", "mean_enl", "mean_mfc", "mean_cnh", "mean_agb")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_mean <- principal(exp_data[, c("std_mean_vvh", "std_mean_enl", "std_mean_mfc", "std_mean_cnh", "std_mean_agb")], nfactor = 2, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index <- as.data.frame(pca_mean$scores) 
mean_index$Plot_ID <- exp_data$Plot_ID
colnames(mean_index)[c(1,2)] <- c("MeanIndex1", "MeanIndex2")

mean_loadings <- as.data.frame(pca_mean$loadings[,1:2]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings)[1:2] <- c("MeanIndex1", "MeanIndex2")

# # Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(exp_data[, c("delta_vvh", "delta_enl", "delta_mfc", "delta_cnh", "delta_agb")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=5)
# for(i in 1:1000){
#   permuted_data <- apply(exp_data[, c("delta_vvh", "delta_enl", "delta_mfc", "delta_cnh", "delta_agb")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_delta <- principal(exp_data[, c("std_delta_vvh", "std_delta_enl", "std_delta_mfc", "std_delta_cnh", "std_delta_agb")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index <- as.data.frame(pca_delta$scores) 
delta_index$Plot_ID <- exp_data$Plot_ID
colnames(delta_index)[1] <- "DeltaIndex1"

delta_loadings <- as.data.frame(pca_delta$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings)[1] <- "DeltaIndex1"

# Plotting

plot_pca_mean <- ggplot() +
  # points
  geom_point(data = mean_index, aes(x = MeanIndex1, y = MeanIndex2), size = 2, alpha = 0.6) +
  # labels
  geom_text(data = mean_index, aes(x = MeanIndex1, y = MeanIndex2, label = Plot_ID),
            size = 2.5, vjust = -0.5) +
  # arrows
  geom_segment(data = mean_loadings,
               aes(x = 0, y = 0, xend = MeanIndex1 * 3, yend = MeanIndex2 * 3),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  # arrow labels
  geom_text(data = mean_loadings,
            aes(x = MeanIndex1 * 3 * 1.15, y = MeanIndex2 * 3 * 1.15,
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean$Vaccounted[2,1]*100, 1), "% variance)"),
       y = paste0("PC2 (", round(pca_mean$Vaccounted[2,2]*100, 1), "% variance)")) +
  theme_classic()

plot_pca_delta <- ggplot() +
  # points on the single axis (y = 0 for all)
  geom_point(data = delta_index, aes(x = DeltaIndex1, y = 0), size = 2, alpha = 0.6) +
  # plot labels
  geom_text(data = delta_index, aes(x = DeltaIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  # arrows for loadings
  geom_segment(data = delta_loadings,
               aes(x = 0, y = 0, xend = DeltaIndex1 * 2,
                   yend = seq(-0.3, 0.3, length.out = nrow(delta_loadings))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  # arrow labels
  geom_text(data = delta_loadings,
            aes(x = DeltaIndex1 * 2.2,
                y = seq(-0.35, 0.35, length.out = nrow(delta_loadings)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Deltas",
       x = paste0("PC1 (", round(pca_delta$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# ggsave(here("Output/Figures/", "pca_mean.png"), 
#        plot = plot_pca_mean, 
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta.png"), 
#        plot = plot_pca_delta, 
#        width = 10, height = 8, dpi = 300)
# 
# saveRDS(list(
#   pca_mean    = pca_mean,
#   pca_delta   = pca_delta,
#   mean_loadings  = mean_loadings,
#   delta_loadings  = delta_loadings
# ), here("Data/Processed/", "pca_outputs.rds"))
