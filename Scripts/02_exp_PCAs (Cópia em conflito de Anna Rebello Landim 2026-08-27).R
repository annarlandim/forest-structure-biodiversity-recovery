##########################
## Mean and delta index ##
##########################

# Preparing the data for the PCAs with all data:

exp_data <- read.csv(file = "Data/Processed/exp_data.csv")
str(exp_data)
exp_data$R_RegTime <- dense_rank(exp_data$RegTime)

hist((exp_data$mean_vvh)^3)
hist((exp_data$mean_scl)^3)
hist(exp_data$mean_enl)
# hist(exp_data$mean_mfc)
hist(exp_data$mean_cnh)
# hist((exp_data$mean_agb)^(1/3))
# hist((exp_data$mean_ssci))
ggpairs(data.frame(
  t_mean_vvh = exp_data$mean_vvh^3,
  t_mean_scl = exp_data$mean_scl^3,
  mean_enl   = exp_data$mean_enl,
  mean_cnh   = exp_data$mean_cnh
))

hist((exp_data$delta_vvh)^(1/3))
hist((exp_data$delta_scl)^2)
hist(sqrt(exp_data$delta_enl))
# hist((exp_data$delta_mfc)^(1/3))
hist(sqrt(exp_data$delta_cnh))
# hist((exp_data$delta_agb)^(1/3))
# hist(log(exp_data$delta_ssci))
ggpairs(data.frame(
  t_delta_vvh = (exp_data$delta_vvh)^(1/3),
  t_delta_scl = (exp_data$delta_scl)^2,
  t_delta_enl   = sqrt(exp_data$delta_enl),
  delta_cnh   = sqrt(exp_data$delta_cnh)
))

pca_data <- exp_data %>%
  mutate(
    t_mean_vvh = (mean_vvh)^3,
    t_mean_scl = (mean_scl)^3,
    # t_mean_agb = (mean_agb)^(1/3),
    std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    # std_mean_enl = scale(mean_enl),
    # std_mean_mfc = scale(mean_mfc),
    std_mean_cnh = scale(mean_cnh),
    # std_mean_agb = scale(t_mean_agb),
    # std_mean_ssci = scale(mean_ssci),
    
    t_delta_vvh = (delta_vvh)^(1/3),
    t_delta_scl = (delta_scl)^2,
    # t_delta_enl = sqrt(delta_enl),
    # t_delta_mfc = (delta_mfc)^(1/3),
    t_delta_cnh = sqrt(delta_cnh),
    # t_delta_agb = (delta_agb)^(1/3),
    # t_delta_ssci = log(delta_ssci),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    # std_delta_enl = scale(t_delta_enl),
    # std_delta_mfc = scale(t_delta_mfc),
    std_delta_cnh = scale(t_delta_cnh),
    # std_delta_agb = scale(t_delta_agb),
    # std_delta_ssci = scale(t_delta_ssci)
  )# %>%
  # removing outliers from delta_mfc
  # mutate(t2_delta_mfc = Winsorize(delta_mfc^(1/3), val = quantile(delta_mfc^(1/3), probs = c(0, 0.95), na.rm = TRUE))) %>%
  # mutate(std2_delta_mfc = scale(t2_delta_mfc))

# hist(pca_data$t_delta_mfc)
# hist(pca_data$t2_delta_mfc)

# # Number of components to be used for the means' PCA:
# cor <- cor.smooth(pca_data[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_mean <- principal(pca_data[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index <- as.data.frame(pca_mean$scores) 
mean_index$Plot_ID <- exp_data$Plot_ID
colnames(mean_index)[1] <- c("MeanIndex1")

mean_loadings <- as.data.frame(pca_mean$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings)[1] <- c("MeanIndex1")

# # Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(pca_data[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

## Should be 2 factors, but then scl is absent from pc1 and goes in different direction. 
## I therefore opted for maintaining only 1 factor, and scl contribution is lower, but present

pca_delta <- principal(pca_data[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index <- as.data.frame(pca_delta$scores) 
delta_index$Plot_ID <- exp_data$Plot_ID
colnames(delta_index)[1] <- c("DeltaIndex1")

delta_loadings <- as.data.frame(pca_delta$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings)[1] <- c("DeltaIndex1")

# Plotting

plot_pca_mean <- ggplot() +
  geom_point(data = mean_index, aes(x = MeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index, aes(x = MeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings,
               aes(x = 0, xend = MeanIndex1 * 2,
               y = seq(-0.1, 0.1, length.out = nrow(mean_loadings))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings,
            aes(x = MeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean

plot_pca_delta <- ggplot() +
  # points
  geom_point(data = delta_index, aes(x = DeltaIndex1, y = 0
                                       # DeltaIndex2
                                     ), size = 2, alpha = 0.6) +
  # labels
  geom_text(data = delta_index, aes(x = DeltaIndex1, y = 0
                                      # DeltaIndex2
                                    , label = Plot_ID),
            size = 2.5, vjust = -0.5) +
  # arrows
  geom_segment(data = delta_loadings,
               aes(x = 0,  xend = DeltaIndex1 * 3
                   , y = seq(-0.1, 0.1, length.out = nrow(delta_loadings))
                   # y = 0, , yend = DeltaIndex2 * 3
                   ),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  # arrow labels
  geom_text(data = delta_loadings,
            aes(x = DeltaIndex1 * 3 * 1.15, 
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings)),
                # y = DeltaIndex2 * 3 * 1.15,
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Deltas",
       x = paste0("PC1 (", round(pca_delta$Vaccounted[2,1]*100, 1), "% variance)"),
       y = ""
       # y = paste0("PC2 (", round(pca_delta$Vaccounted[2,2]*100, 1), "% variance)")
       ) +
  theme_classic()
plot_pca_delta

# Checking for correlation among indices:

pca_ind <- exp_data %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index, by = "Plot_ID") %>%
  left_join(delta_index, by = "Plot_ID")
str(pca_ind)
pca_ind$R_RegTime <- dense_rank(pca_ind$RegTime)

plot(MeanIndex1 ~ RegTime, data = pca_ind)
plot(DeltaIndex1 ~ RegTime, data = pca_ind)
plot(DeltaIndex1 ~ MeanIndex1, data = pca_ind)

cor(pca_ind$MeanIndex1, pca_ind$DeltaIndex1)
cor(pca_ind$MeanIndex1, pca_ind$R_RegTime)
cor(pca_ind$R_RegTime, pca_ind$DeltaIndex1)

# Preparing the data for the PCAs with pasture only:

pasture_data <- exp_data %>% filter(!Treatment2 %in% c("active cacao", "cacao regeneration early", "cacao regeneration late"))
str(pasture_data)

hist((pasture_data$mean_vvh)^3)
hist((pasture_data$mean_scl)^3)
# hist(pasture_data$mean_enl)
# hist((pasture_data$mean_mfc)^3)
hist(pasture_data$mean_cnh)
# hist((pasture_data$mean_agb)^(1/3))
# hist((pasture_data$mean_ssci)^3)

hist((pasture_data$delta_vvh)^(1/3))
hist(exp(pasture_data$delta_scl))
# hist(sqrt(pasture_data$delta_enl))
# hist((pasture_data$delta_mfc)^(1/3))
hist(sqrt(pasture_data$delta_cnh))
# hist((pasture_data$delta_agb)^(1/3))
# hist(log(pasture_data$delta_ssci))

pasture_pca_data <- pasture_data %>%
  mutate(
    t_mean_vvh = (mean_vvh)^3,
    t_mean_scl = (mean_scl)^3,
    # t_mean_mfc = (mean_mfc)^3,
    # t_mean_agb = (mean_agb)^(1/3),
    # t_mean_ssci = (mean_ssci)^3,
    std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    # std_mean_enl = scale(mean_enl),
    # std_mean_mfc = scale(t_mean_mfc),
    std_mean_cnh = scale(mean_cnh),
    # std_mean_agb = scale(t_mean_agb),
    # std_mean_ssci = scale(t_mean_ssci),
    
    t_delta_vvh = (delta_vvh)^(1/3),
    t_delta_scl = exp(delta_scl),
    # t_delta_enl = sqrt(delta_enl),
    # t_delta_mfc = (delta_mfc)^(1/3),
    t_delta_cnh = sqrt(delta_cnh),
    # t_delta_agb = (delta_agb)^(1/3),
    # t_delta_ssci = log(delta_ssci),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    # std_delta_enl = scale(t_delta_enl),
    # std_delta_mfc = scale(t_delta_mfc),
    std_delta_cnh = scale(t_delta_cnh)
    # std_delta_agb = scale(t_delta_agb),
    # std_delta_ssci = scale(t_delta_ssci)
  )

# Number of components to be used for the means' PCA:
# cor <- cor.smooth(pasture_pca_data[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pasture_pca_data[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_mean_pasture <- principal(pasture_pca_data[, c("std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_pasture <- as.data.frame(pca_mean_pasture$scores) 
mean_index_pasture$Plot_ID <- pasture_data$Plot_ID
colnames(mean_index_pasture)[1] <- c("PMeanIndex1")

mean_loadings_pasture <- as.data.frame(pca_mean_pasture$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_pasture)[1] <- c("PMeanIndex1")

# Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(pasture_pca_data[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pasture_pca_data[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_delta_pasture <- principal(pasture_pca_data[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index_pasture <- as.data.frame(pca_delta_pasture$scores) 
delta_index_pasture$Plot_ID <- pasture_data$Plot_ID
colnames(delta_index_pasture)[1] <- "PDeltaIndex1"

delta_loadings_pasture <- as.data.frame(pca_delta_pasture$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings_pasture)[1] <- "PDeltaIndex1"

# Plotting

plot_pca_mean_pasture <- ggplot() +
  geom_point(data = mean_index_pasture, aes(x = PMeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_pasture, aes(x = PMeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_pasture,
               aes(x = 0, xend = PMeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_pasture))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_pasture,
            aes(x = PMeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_pasture)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA Pasture - Mean",
       x = paste0("PC1 (", round(pca_mean_pasture$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_pasture


plot_pca_delta_pasture <- ggplot() +
  geom_point(data = delta_index_pasture, aes(x = PDeltaIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = delta_index_pasture, aes(x = PDeltaIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = delta_loadings_pasture,
               aes(x = 0, xend = PDeltaIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_pasture))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = delta_loadings_pasture,
            aes(x = PDeltaIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_pasture)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA Pasture - Deltas",
       x = paste0("PC1 (", round(pca_delta_pasture$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_delta_pasture

# Checking for correlation among indices:

pca_ind_pasture <- pasture_data %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index_pasture, by = "Plot_ID") %>%
  left_join(delta_index_pasture, by = "Plot_ID")
str(pca_ind_pasture)

plot(PMeanIndex1 ~ RegTime, data = pca_ind_pasture)
plot(PDeltaIndex1 ~ RegTime, data = pca_ind_pasture)
plot(PDeltaIndex1 ~ PMeanIndex1, data = pca_ind_pasture)

cor(pca_ind_pasture$PMeanIndex1, pca_ind_pasture$PDeltaIndex1)

res_mean_p <- lm(PDeltaIndex1 ~ RegTime, data = pca_ind_pasture)
res_mean_p <- res_mean_p$residuals

res_delta_p <- lm(PMeanIndex1 ~ RegTime, data = pca_ind_pasture)
res_delta_p <- res_delta_p$residuals

cor(res_mean_p, res_delta_p)

# Preparing the data for the PCAs with cacao only:

cacao_data <- exp_data %>% filter(!Treatment2 %in% c("active pasture", "pasture regeneration early", "pasture regeneration late"))
str(cacao_data)

# hist((cacao_data$mean_vvh)^3)
hist((cacao_data$mean_scl)^3)
# hist(cacao_data$mean_enl)
# hist((cacao_data$mean_mfc)^3)
hist(cacao_data$mean_cnh)
hist((cacao_data$mean_agb)^(1/3))
hist((cacao_data$mean_ssci)^3)

# hist((cacao_data$delta_vvh)^(1/3))
hist(exp(cacao_data$delta_scl))
# hist(sqrt(cacao_data$delta_enl))
# hist((cacao_data$delta_mfc)^(1/3))
hist(sqrt(cacao_data$delta_cnh))
hist((cacao_data$delta_agb)^(1/3))
hist(log(cacao_data$delta_ssci))

cacao_pca_data <- cacao_data %>%
  mutate(
    # t_mean_vvh = (mean_vvh)^3,
    t_mean_scl = (mean_scl)^3,
    # t_mean_mfc = (mean_mfc)^3,
    t_mean_agb = (mean_agb)^(1/3),
    t_mean_ssci = (mean_ssci)^3,
    # std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    # std_mean_enl = scale(mean_enl),
    # std_mean_mfc = scale(t_mean_mfc),
    std_mean_cnh = scale(mean_cnh),
    std_mean_agb = scale(t_mean_agb),
    std_mean_ssci = scale(t_mean_ssci),
    
    # t_delta_vvh = (delta_vvh)^(1/3),
    t_delta_scl = exp(delta_scl),
    # t_delta_enl = sqrt(delta_enl),
    # t_delta_mfc = (delta_mfc)^(1/3),
    t_delta_cnh = sqrt(delta_cnh),
    t_delta_agb = (delta_agb)^(1/3),
    t_delta_ssci = log(delta_ssci),
    # std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    # std_delta_enl = scale(t_delta_enl),
    # std_delta_mfc = scale(t_delta_mfc),
    std_delta_cnh = scale(t_delta_cnh),
    std_delta_agb = scale(t_delta_agb),
    std_delta_ssci = scale(t_delta_ssci)
  )

# # Number of components to be used for the means' PCA:
# cor <- cor.smooth(cacao_pca_data[, c("t_mean_scl", "mean_cnh", "t_mean_agb", "t_delta_ssci")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=4)
# for(i in 1:1000){
#   permuted_data <- apply(cacao_pca_data[, c("t_mean_scl", "mean_cnh", "t_mean_agb", "t_delta_ssci")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_mean_cacao <- principal(cacao_pca_data[, c("std_mean_scl", "std_mean_cnh", "std_mean_agb", "std_mean_ssci")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_cacao <- as.data.frame(pca_mean_cacao$scores) 
mean_index_cacao$Plot_ID <- cacao_data$Plot_ID
colnames(mean_index_cacao)[1] <- c("CMeanIndex1")

mean_loadings_cacao <- as.data.frame(pca_mean_cacao$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_cacao)[1] <- c("CMeanIndex1")

# # Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(cacao_pca_data[, c("t_delta_scl", "t_delta_cnh", "t_delta_agb", "t_delta_ssci")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=4)
# for(i in 1:1000){
#   permuted_data <- apply(cacao_pca_data[, c("t_delta_scl", "t_delta_cnh", "t_delta_agb", "t_delta_ssci")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_delta_cacao <- principal(cacao_pca_data[, c("std_delta_scl", "std_delta_cnh", "std_delta_agb", "std_delta_ssci")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index_cacao <- as.data.frame(pca_delta_cacao$scores) 
delta_index_cacao$Plot_ID <- cacao_data$Plot_ID
colnames(delta_index_cacao)[1] <- "CDeltaIndex1"

delta_loadings_cacao <- as.data.frame(pca_delta_cacao$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings_cacao)[1] <- "CDeltaIndex1"

# Plotting

plot_pca_mean_cacao <- ggplot() +
  geom_point(data = mean_index_cacao, aes(x = CMeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_cacao, aes(x = CMeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_cacao,
               aes(x = 0, xend = CMeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_cacao))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_cacao,
            aes(x = CMeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_cacao)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA Cacao - Mean",
       x = paste0("PC1 (", round(pca_mean_cacao$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_cacao


plot_pca_delta_cacao <- ggplot() +
  geom_point(data = delta_index_cacao, aes(x = CDeltaIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = delta_index_cacao, aes(x = CDeltaIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = delta_loadings_cacao,
               aes(x = 0, xend = CDeltaIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_cacao))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = delta_loadings_cacao,
            aes(x = CDeltaIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_cacao)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA Cacao - Deltas",
       x = paste0("PC1 (", round(pca_delta_cacao$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_delta_cacao

# Checking for correlation among indices:

pca_ind_cacao <- cacao_data %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index_cacao, by = "Plot_ID") %>%
  left_join(delta_index_cacao, by = "Plot_ID")
str(pca_ind_cacao)

plot(CMeanIndex1 ~ RegTime, data = pca_ind_cacao)
plot(CDeltaIndex1 ~ RegTime, data = pca_ind_cacao)
plot(CDeltaIndex1 ~ CMeanIndex1, data = pca_ind_cacao)

cor(pca_ind_cacao$CMeanIndex1, pca_ind_cacao$CDeltaIndex1)

res_mean_c <- lm(CDeltaIndex1 ~ RegTime, data = pca_ind_cacao)
res_mean_c <- res_mean_c$residuals

res_delta_c <- lm(CMeanIndex1 ~ RegTime, data = pca_ind_cacao)
res_delta_c <- res_delta_c$residuals

cor(res_mean_c, res_delta_c)

# Saving:

head(pca_ind)
head(pca_ind_pasture)
head(pca_ind_cacao)

pca_ind <- pca_ind %>% 
  left_join(select(pca_ind_pasture, - Treatment2, -RegTime), by = "Plot_ID") %>% 
  left_join(select(pca_ind_cacao, - Treatment2, -RegTime), by = "Plot_ID")
str(pca_ind)

# write.csv(pca_ind, file = "Data/Processed/pca_indexes.csv", row.names = FALSE)

# ggsave(here("Output/Figures/", "pca_mean.png"),
#        plot = plot_pca_mean,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta.png"),
#        plot = plot_pca_delta,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_mean_pasture.png"),
#        plot = plot_pca_mean_pasture,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta_pasture.png"),
#        plot = plot_pca_delta_pasture,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_mean_cacao.png"),
#        plot = plot_pca_mean_cacao,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta_cacao.png"),
#        plot = plot_pca_delta_cacao,
#        width = 10, height = 8, dpi = 300)


# saveRDS(list(
#   pca_mean    = pca_mean,
#   pca_delta   = pca_delta,
#   mean_loadings  = mean_loadings,
#   delta_loadings  = delta_loadings,
#   pca_mean_pasture    = pca_mean_pasture,
#   pca_delta_pasture   = pca_delta_pasture,
#   mean_loadings_pasture  = mean_loadings_pasture,
#   delta_loadings_pasture  = delta_loadings_pasture,
#   pca_mean_cacao    = pca_mean_cacao,
#   pca_delta_cacao   = pca_delta_cacao,
#   mean_loadings_cacao  = mean_loadings_cacao,
#   delta_loadings_cacao  = delta_loadings_cacao
# ), here("Data/Processed/", "pca_outputs.rds"))


# Separating between old-growth and recovery

# Preparing the data for the PCAs:

data_rec <- exp_data %>% filter(Treatment2 != "old-growth forest")
data_rec_pasture <- exp_data %>% filter(Treatment2 %in% c("active pasture", "pasture regeneration early", "pasture regeneration late"))
data_rec_cacao <- exp_data %>% filter(Treatment2 %in% c("active cacao", "cacao regeneration early", "cacao regeneration late"))

data_og <- exp_data %>% filter(Treatment2 == "old-growth forest")

# PCA REC

hist(exp(data_rec$mean_vvh))
hist((data_rec$mean_scl)^3)
hist(data_rec$mean_enl)
hist(data_rec$mean_cnh)
# hist(log1p(data_rec$mean_agb))
# hist((data_rec$mean_ssci))
ggpairs(data.frame(
  t_mean_vvh = exp(data_rec$mean_vvh),
  t_mean_scl = (data_rec$mean_scl)^3,
  # mean_enl   = data_rec$mean_enl,
  mean_cnh   = data_rec$mean_cnh
))

hist((data_rec$delta_vvh)^(1/3))
hist(exp(data_rec$delta_scl))
# hist(sqrt(data_rec$delta_enl))
hist(sqrt(data_rec$delta_cnh))
# hist(sqrt(data_rec$delta_agb))
# hist(sqrt(data_rec$delta_ssci))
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
    # std_delta_ssci = scale(t_delta_ssci)
  )



# # Number of components to be used for the means' PCA:
# cor <- cor.smooth(pca_data_rec[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_rec[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_mean_rec <- principal(pca_data_rec[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_rec <- as.data.frame(pca_mean_rec$scores) 
mean_index_rec$Plot_ID <- data_rec$Plot_ID
colnames(mean_index_rec)[1] <- c("Rec_MeanIndex1")

mean_loadings_rec <- as.data.frame(pca_mean_rec$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_rec)[1] <- c("Rec_MeanIndex1")

# Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(pca_data_rec[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_rec[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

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
       # y = paste0("PC2 (", round(pca_delta$Vaccounted[2,2]*100, 1), "% variance)")
  ) +
  theme_classic()
plot_pca_delta_rec

# enl does not work here

# Checking for correlation among indices:

pca_ind_rec <- data_rec %>% select(Plot_ID, Treatment2, R_RegTime) %>%
  left_join(mean_index_rec, by = "Plot_ID") %>%
  left_join(delta_index_rec, by = "Plot_ID")
str(pca_ind_rec)

plot(Rec_MeanIndex1 ~ R_RegTime, data = pca_ind_rec)
plot(Rec_DeltaIndex1 ~ R_RegTime, data = pca_ind_rec)
plot(Rec_DeltaIndex1 ~ Rec_MeanIndex1, data = pca_ind_rec)

cor(pca_ind_rec$Rec_MeanIndex1, pca_ind_rec$Rec_DeltaIndex1)
cor(pca_ind_rec$Rec_MeanIndex1, pca_ind_rec$R_RegTime)
cor(pca_ind_rec$Rec_DeltaIndex1, pca_ind_rec$R_RegTime)

# write.csv(pca_ind_rec, file = "Data/Processed/pca_indexes_rec.csv", row.names = FALSE)

# saveRDS(list(
#   pca_mean_rec    = pca_mean_rec,
#   pca_delta_rec   = pca_delta_rec,
#   mean_loadings_rec  = mean_loadings_rec,
#   delta_loadings_rec  = delta_loadings_rec
# ), here("Data/Processed/", "pca_outputs_rec.rds"))

# PCA REC - pasture

hist(exp(data_rec_pasture$mean_vvh))
hist((data_rec_pasture$mean_scl)^3)
hist(data_rec_pasture$mean_cnh)
# hist(log1p(data_rec_pasture$mean_agb))
# hist((data_rec_pasture$mean_ssci))

hist(sqrt(data_rec_pasture$delta_vvh))
hist((data_rec_pasture$delta_scl)^3)
hist(sqrt(data_rec_pasture$delta_cnh))
# hist((data_rec_pasture$delta_agb)^(1/3))
# hist((data_rec_pasture$delta_ssci)^(1/3))

pca_data_rec_p <- data_rec_pasture %>%
  mutate(
    t_mean_vvh = exp(mean_vvh),
    t_mean_scl = (mean_scl)^3,
    # t_mean_agb = log1p(mean_agb),
    std_mean_vvh = scale(t_mean_vvh),
    std_mean_scl = scale(t_mean_scl),
    std_mean_cnh = scale(mean_cnh),
    # std_mean_agb = scale(t_mean_agb),
    # std_mean_ssci = scale(mean_ssci),
    
    t_delta_vvh = sqrt(delta_vvh),
    t_delta_scl = (delta_scl)^3,
    t_delta_cnh = sqrt(delta_cnh),
    # t_delta_agb = (delta_agb)^(1/3),
    # t_delta_ssci = (delta_ssci)^(1/3),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(t_delta_scl),
    std_delta_cnh = scale(t_delta_cnh)
    # std_delta_agb = scale(t_delta_agb),
    # std_delta_ssci = scale(t_delta_ssci)
  )

# Number of components to be used for the means' PCA:
cor <- cor.smooth(pca_data_rec_p[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")])
eigen <- eigen(cor)
permuted <- matrix(nrow=1000, ncol=3)
for(i in 1:1000){
  permuted_data <- apply(pca_data_rec_p[, c("t_mean_vvh", "t_mean_scl", "mean_cnh")],2,sample)
  permuted[i,] <- eigen(cor.smooth(permuted_data))$values
}
thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
print(eigen$values)
print(thresholds)

pca_mean_rec_p <- principal(pca_data_rec_p[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_rec_p <- as.data.frame(pca_mean_rec_p$scores) 
mean_index_rec_p$Plot_ID <- data_rec_pasture$Plot_ID
colnames(mean_index_rec_p)[1] <- c("Rec_PMeanIndex1")

mean_loadings_rec_p <- as.data.frame(pca_mean_rec_p$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_rec_p)[1] <- c("Rec_PMeanIndex1")

# Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(pca_data_rec_p[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_rec_p[, c("t_delta_vvh", "t_delta_scl", "t_delta_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_delta_rec_p <- principal(pca_data_rec_p[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index_rec_p <- as.data.frame(pca_delta_rec_p$scores) 
delta_index_rec_p$Plot_ID <- data_rec_pasture$Plot_ID
colnames(delta_index_rec_p)[1] <- c("Rec_PDeltaIndex1")

delta_loadings_rec_p <- as.data.frame(pca_delta_rec_p$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings_rec_p)[1] <- c("Rec_PDeltaIndex1")

# Plotting

plot_pca_mean_rec_p <- ggplot() +
  geom_point(data = mean_index_rec_p, aes(x = Rec_PMeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_rec_p, aes(x = Rec_PMeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_rec_p,
               aes(x = 0, xend = Rec_PMeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec_p))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_rec_p,
            aes(x = Rec_PMeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec_p)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean_rec_p$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_rec_p

plot_pca_delta_rec_p <- ggplot() +
  geom_point(data = delta_index_rec_p, aes(x = Rec_PDeltaIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = delta_index_rec_p, aes(x = Rec_PDeltaIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = delta_loadings_rec_p,
               aes(x = 0, xend = Rec_PDeltaIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_rec_p))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = delta_loadings_rec_p,
            aes(x = Rec_PDeltaIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_rec_p)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Delta",
       x = paste0("PC1 (", round(pca_delta_rec_p$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_delta_rec_p

# Checking for correlation among indices:

pca_ind_rec_p <- data_rec_pasture %>% select(Plot_ID, Treatment2, R_RegTime) %>%
  left_join(mean_index_rec_p, by = "Plot_ID") %>%
  left_join(delta_index_rec_p, by = "Plot_ID")

str(pca_ind_rec_p)

plot(Rec_PMeanIndex1 ~ R_RegTime, data = pca_ind_rec_p)
plot(Rec_PDeltaIndex1 ~ R_RegTime, data = pca_ind_rec_p)
plot(Rec_PDeltaIndex1 ~ Rec_PMeanIndex1, data = pca_ind_rec_p)

cor(pca_ind_rec_p$Rec_PMeanIndex1, pca_ind_rec_p$Rec_PDeltaIndex1)
cor(pca_ind_rec_p$R_RegTime, pca_ind_rec_p$Rec_PDeltaIndex1)
cor(pca_ind_rec_p$Rec_PMeanIndex1, pca_ind_rec_p$R_RegTime)

## Low correlation (0.59)

# PCA REC - cacao

hist((data_rec_cacao$mean_scl)^3)
hist((data_rec_cacao$mean_cnh))
hist(sqrt(data_rec_cacao$mean_agb))
hist((data_rec_cacao$mean_ssci))

hist((data_rec_cacao$delta_scl))
hist((data_rec_cacao$delta_cnh))
hist((data_rec_cacao$delta_agb)^(1/3))
hist(sqrt(data_rec_cacao$delta_ssci))

pca_data_rec_c <- data_rec_cacao %>%
  mutate(
    t_mean_scl = (mean_scl)^3,
    t_mean_agb = sqrt(mean_agb),
    std_mean_scl = scale(t_mean_scl),
    std_mean_cnh = scale(mean_cnh),
    std_mean_agb = scale(t_mean_agb),
    std_mean_ssci = scale(mean_ssci),
    
    t_delta_agb = (delta_agb)^(1/3),
    t_delta_ssci = sqrt(delta_ssci),
    std_delta_scl = scale(delta_scl),
    std_delta_cnh = scale(delta_cnh),
    std_delta_agb = scale(t_delta_agb),
    std_delta_ssci = scale(t_delta_ssci)
  )

# # Number of components to be used for the means' PCA:
# cor <- cor.smooth(pca_data_rec_c[, c("t_mean_scl", "mean_cnh", "t_mean_agb", "mean_ssci")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=4)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_rec_c[, c("t_mean_scl", "mean_cnh", "t_mean_agb", "mean_ssci")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)

pca_mean_rec_c <- principal(pca_data_rec_c[, c("std_mean_scl", "std_mean_cnh", "std_mean_agb", "std_mean_ssci")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_rec_c <- as.data.frame(pca_mean_rec_c$scores) 
mean_index_rec_c$Plot_ID <- data_rec_cacao$Plot_ID
colnames(mean_index_rec_c)[1] <- c("Rec_CMeanIndex1")

mean_loadings_rec_c <- as.data.frame(pca_mean_rec_c$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_rec_c)[1] <- c("Rec_CMeanIndex1")

# # Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(pca_data_rec_c[, c("delta_scl", "delta_cnh", "t_delta_agb", "t_delta_ssci")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=4)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_rec_c[, c("delta_scl", "delta_cnh", "t_delta_agb", "t_delta_ssci")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)
# No eigenvalue > threshold, so applying Kaiser criteria here and including all eigenvalues above 1.

pca_delta_rec_c <- principal(pca_data_rec_c[, c("std_delta_scl", "std_delta_cnh", "std_delta_agb", "std_delta_ssci")], nfactor = 2, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index_rec_c <- as.data.frame(pca_delta_rec_c$scores) 
delta_index_rec_c$Plot_ID <- data_rec_cacao$Plot_ID
colnames(delta_index_rec_c)[1:2] <- c("Rec_CDeltaIndex1", "Rec_CDeltaIndex2")

delta_loadings_rec_c <- as.data.frame(pca_delta_rec_c$loadings[,1:2]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings_rec_c)[1:2] <- c("Rec_CDeltaIndex1", "Rec_CDeltaIndex2")

# Plotting

plot_pca_mean_rec_c <- ggplot() +
  geom_point(data = mean_index_rec_c, aes(x = Rec_CMeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_rec_c, aes(x = Rec_CMeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_rec_c,
               aes(x = 0, xend = Rec_CMeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec_c))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_rec_c,
            aes(x = Rec_CMeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_rec_c)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean_rec_c$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_rec_c

plot_pca_delta_rec_c <- ggplot() +
  # points
  geom_point(data = delta_index_rec_c, aes(x = Rec_CDeltaIndex1, y = Rec_CDeltaIndex2), size = 2, alpha = 0.6) +
  # labels
  geom_text(data = delta_index_rec_c, aes(x = Rec_CDeltaIndex1, y = Rec_CDeltaIndex2, label = Plot_ID),
            size = 2.5, vjust = -0.5) +
  # arrows
  geom_segment(data = delta_loadings_rec_c,
               aes(x = 0, y = 0, xend = Rec_CDeltaIndex1 * 3, yend = Rec_CDeltaIndex2 * 3),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  # arrow labels
  geom_text(data = delta_loadings_rec_c,
            aes(x = Rec_CDeltaIndex1 * 3 * 1.15, y = Rec_CDeltaIndex2 * 3 * 1.15,
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Deltas",
       x = paste0("PC1 (", round(pca_delta_rec_c$Vaccounted[2,1]*100, 1), "% variance)"),
       y = paste0("PC2 (", round(pca_delta_rec_c$Vaccounted[2,2]*100, 1), "% variance)")) +
  theme_classic()
plot_pca_delta_rec_c

# Checking for correlation among indices:

pca_ind_rec_c <- data_rec_cacao %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index_rec_c, by = "Plot_ID") %>%
  left_join(delta_index_rec_c, by = "Plot_ID")
str(pca_ind_rec_c)

plot(Rec_CMeanIndex1 ~ RegTime, data = pca_ind_rec_c)
plot(Rec_CDeltaIndex1 ~ RegTime, data = pca_ind_rec_c)
plot(Rec_CDeltaIndex1 ~ Rec_CMeanIndex1, data = pca_ind_rec_c)

cor(pca_ind_rec_c$Rec_CMeanIndex1, pca_ind_rec_c$Rec_CDeltaIndex1)

## Low correlation (0.64)

# PCA OG

hist((data_og$mean_vvh))
hist((data_og$mean_scl))
# hist((data_og$mean_enl))
hist(data_og$mean_cnh)
# hist((data_og$mean_agb))
# hist((data_og$mean_ssci))

hist(sqrt(data_og$delta_vvh))
hist((data_og$delta_scl))
# hist((data_og$delta_enl))
hist(sqrt(data_og$delta_cnh))
# hist((data_og$delta_agb))
# hist((data_og$delta_ssci)^(1/3))

pca_data_og <- data_og %>%
  mutate(
    std_mean_vvh = scale(mean_vvh),
    std_mean_scl = scale(mean_scl),
    std_mean_cnh = scale(mean_cnh),
    # std_mean_agb = scale(mean_agb),
    # std_mean_ssci = scale(mean_ssci),
    
    t_delta_vvh = sqrt(data_og$delta_vvh),
    t_delta_cnh = sqrt(data_og$delta_cnh),
    # t_delta_agb = sqrt(delta_agb),
    # t_delta_ssci = (delta_ssci)^(1/3),
    std_delta_vvh = scale(t_delta_vvh),
    std_delta_scl = scale(delta_scl),
    # std_delta_enl = scale(delta_enl),
    std_delta_cnh = scale(delta_cnh),
    # std_delta_agb = scale(t_delta_agb),
    # std_delta_ssci = scale(t_delta_ssci)
  )

# # Number of components to be used for the means' PCA:
# cor <- cor.smooth(pca_data_og[, c("mean_vvh", "mean_scl", "mean_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_og[, c("mean_vvh", "mean_scl", "mean_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)
# No eigenvalue > threshold, so applying Kaiser criteria here and including all eigenvalues above 1.

pca_mean_og <- principal(pca_data_og[, c("std_mean_vvh", "std_mean_scl", "std_mean_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

mean_index_og <- as.data.frame(pca_mean_og$scores) 
mean_index_og$Plot_ID <- data_og$Plot_ID
colnames(mean_index_og)[1] <- c("OG_MeanIndex1")

mean_loadings_og <- as.data.frame(pca_mean_og$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(mean_loadings_og)[1] <- c("OG_MeanIndex1")

# # Number of components to be used for the deltas' PCA:
# cor <- cor.smooth(pca_data_og[, c("t_delta_vvh", "delta_scl", "t_delta_cnh")])
# eigen <- eigen(cor)
# permuted <- matrix(nrow=1000, ncol=3)
# for(i in 1:1000){
#   permuted_data <- apply(pca_data_og[, c("t_delta_vvh", "delta_scl", "t_delta_cnh")],2,sample)
#   permuted[i,] <- eigen(cor.smooth(permuted_data))$values
# }
# thresholds <- apply(permuted, 2, function(x) quantile(x, 0.95))
# print(eigen$values)
# print(thresholds)
# No eigenvalue > threshold, so applying Kaiser criteria here and including all eigenvalues above 1.

pca_delta_og <- principal(pca_data_og[, c("std_delta_vvh", "std_delta_scl", "std_delta_cnh")], nfactor = 1, scores = TRUE, rotate = "varimax", covar = FALSE, missing = TRUE, use = "pairwise")

delta_index_og <- as.data.frame(pca_delta_og$scores) 
delta_index_og$Plot_ID <- data_og$Plot_ID
colnames(delta_index_og)[1] <- c("OG_DeltaIndex1")

delta_loadings_og <- as.data.frame(pca_delta_og$loadings[,1]) %>%
  mutate(variable = rownames(.))
colnames(delta_loadings_og)[1] <- c("OG_DeltaIndex1")

# Plotting

plot_pca_mean_og <- ggplot() +
  geom_point(data = mean_index_og, aes(x = OG_MeanIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = mean_index_og, aes(x = OG_MeanIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = mean_loadings_og,
               aes(x = 0, xend = OG_MeanIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_og))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = mean_loadings_og,
            aes(x = OG_MeanIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(mean_loadings_og)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_mean_og$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_mean_og

plot_pca_delta_og <- ggplot() +
  geom_point(data = delta_index_og, aes(x = OG_DeltaIndex1, y = 0), size = 2, alpha = 0.6) +
  geom_text(data = delta_index_og, aes(x = OG_DeltaIndex1, y = 0, label = Plot_ID),
            size = 2.5, vjust = -0.8) +
  geom_segment(data = delta_loadings_og,
               aes(x = 0, xend = OG_DeltaIndex1 * 2,
                   y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_og))),
               arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
  geom_text(data = delta_loadings_og,
            aes(x = OG_DeltaIndex1 * 2.5,
                y = seq(-0.1, 0.1, length.out = nrow(delta_loadings_og)),
                label = variable),
            color = "blue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.4) +
  labs(title = "PCA - Means",
       x = paste0("PC1 (", round(pca_delta_og$Vaccounted[2,1]*100, 1), "% variance)"),
       y = "") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
plot_pca_delta_og

# Checking for correlation among indices:

pca_ind_og <- data_og %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(mean_index_og, by = "Plot_ID") %>%
  left_join(delta_index_og, by = "Plot_ID")
str(pca_ind_og)

plot(OG_DeltaIndex1 ~ OG_MeanIndex1, data = pca_ind_og)

cor(pca_ind_og$OG_MeanIndex1, pca_ind_og$OG_DeltaIndex1)

## Correlation = 0.67

# Saving

head(pca_ind_rec)
head(pca_ind_rec_p)
head(pca_ind_rec_c)
head(pca_ind_og)

pca_ind_rec_og <- exp_data %>% select(Plot_ID, Treatment2, RegTime) %>%
  left_join(select(pca_ind_og, - Treatment2, -RegTime), by = "Plot_ID") %>% 
  left_join(select(pca_ind_rec, - Treatment2, -RegTime), by = "Plot_ID") %>% 
  left_join(select(pca_ind_rec_p, - Treatment2, -RegTime), by = "Plot_ID") %>% 
  left_join(select(pca_ind_rec_c, - Treatment2, -RegTime), by = "Plot_ID")
str(pca_ind_rec_og)

# write.csv(pca_ind_rec_og, file = "Data/Processed/pca_indexes_rec_og.csv", row.names = FALSE)
# 
# ggsave(here("Output/Figures/", "pca_mean_rec.png"),
#        plot = plot_pca_mean_rec,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta_rec.png"),
#        plot = plot_pca_delta_rec,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_mean_rec_pasture.png"),
#        plot = plot_pca_mean_rec_p,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta_rec_pasture.png"),
#        plot = plot_pca_delta_rec_p,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_mean_rec_cacao.png"),
#        plot = plot_pca_mean_rec_c,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta_rec_cacao.png"),
#        plot = plot_pca_delta_rec_c,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_mean_og.png"),
#        plot = plot_pca_mean_og,
#        width = 10, height = 8, dpi = 300)
# 
# ggsave(here("Output/Figures/", "pca_delta_og.png"),
#        plot = plot_pca_delta_og,
#        width = 10, height = 8, dpi = 300)

# saveRDS(list(
#   pca_mean_rec    = pca_mean_rec,
#   pca_delta_rec   = pca_delta_rec,
#   mean_loadings_rec  = mean_loadings_rec,
#   delta_loadings_rec  = delta_loadings_rec,
#   pca_mean_rec_pasture    = pca_mean_rec_p,
#   pca_delta_rec_pasture   = pca_delta_rec_p,
#   mean_loadings_rec_pasture  = mean_loadings_rec_p,
#   delta_loadings_rec_pasture  = delta_loadings_rec_p,
#   pca_mean_rec_cacao    = pca_mean_rec_c,
#   pca_delta_rec_cacao   = pca_delta_rec_c,
#   mean_loadings_rec_cacao  = mean_loadings_rec_c,
#   delta_loadings_rec_cacao  = delta_loadings_rec_c,
#   pca_mean_og    = pca_mean_og,
#   pca_delta_og   = pca_delta_og,
#   mean_loadings_og  = mean_loadings_og,
#   delta_loadings_og  = delta_loadings_og
# ), here("Data/Processed/", "pca_outputs_rec_og.rds"))


