#############################################################
## S6_covariate_correlations.R
## Supplementary: correlations between the predictors used in the SEMs
## (recovery time, mean structure and structural heterogeneity indices)
## and other plot-level covariates not included in the models:
## SSCI (Ehbrecht et al.), above-ground biomass, tree diversity and
## forest cover in the surroundings.
##
## Input : Data/Processed/{exp_data.csv, pca_indexes_rec.csv}
##         Data/Raw/Explanatory/{Trees.csv, Reassembly_SP5_env_E.Tamargo.csv}
## Output: Output/Supplementary/{SI_covariate_plot_data.csv,
##                               SI_covariate_correlations.csv}
##         Output/Figures/SI_covariate_correlations.{png,svg}
## Paths are relative to the project root via here().
#############################################################

exp_data    <- read.csv(here("Data/Processed/exp_data.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

# Tree diversity --------------------------------------------------------------
# Same Trees.csv as in 01; same PR28 -> OG28 fix. Unidentified stems
# (blank species) are excluded; morphospecies (e.g. "Inga sp.1") are kept
# as distinct species.

tree <- read.csv(here("Data/Raw/Explanatory/Trees.csv"), encoding = "latin1") %>%
  rename(Plot_ID = Plot) %>%
  mutate(Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID)) %>%
  filter(!is.na(Species), trimws(Species) != "")

tree_div <- tree %>%
  count(Plot_ID, Species) %>%
  group_by(Plot_ID) %>%
  summarise(n_trees       = sum(n),
            tree_richness = n_distinct(Species),
            tree_shannon  = diversity(n, index = "shannon"),
            .groups = "drop")

# Forest cover in the surroundings ---------------------------------------------
# Forest_500m: proportion of forest within a 500 m buffer around the plot
# Distance_forest: distance (m) to the nearest forest

env <- read.csv(here("Data/Raw/Explanatory/plots_expl.csv")) %>%
  select(Plot_ID, Forest_500m, Distance_forest) %>%
  mutate(Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID))

# Plot-level table: recovery plots used in the SEMs (45) ----------------------

cov_data <- pca_ind_rec %>%
  filter(!Plot_ID %in% c("PR35", "CR15"), !is.na(Rec_MeanIndex1)) %>%
  select(Plot_ID, Treatment2, RegTime,
         MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1) %>%
  left_join(exp_data %>% select(Plot_ID, mean_ssci, mean_agb), by = "Plot_ID") %>%
  left_join(tree_div, by = "Plot_ID") %>%
  left_join(env, by = "Plot_ID")
str(cov_data)
nrow(cov_data) # 45
colSums(is.na(cov_data))

# Correlation matrix (Spearman, pairwise complete observations) ---------------

cov_vars <- c(
  "RegTime"         = "Recovery time",
  "MeanIndex1"      = "Amount of structure",
  "DeltaIndex1"     = "Structural heterogeneity",
  "mean_ssci"       = "SSCI",
  "mean_agb"        = "Above-ground biomass",
  "tree_richness"   = "Tree species richness",
  "tree_shannon"    = "Tree Shannon diversity",
  "Forest_500m"     = "Forest cover (500 m)",
  "Distance_forest" = "Distance to forest"
)

cor_mat <- cor(cov_data[, names(cov_vars)], method = "spearman", use = "pairwise.complete.obs")
n_mat   <- crossprod(!is.na(as.matrix(cov_data[, names(cov_vars)])))
dimnames(cor_mat) <- dimnames(n_mat) <- list(cov_vars, cov_vars)
round(cor_mat, 2)
n_mat

cor_long <- as.data.frame(as.table(cor_mat)) %>%
  rename(var1 = Var1, var2 = Var2, rho = Freq) %>%
  left_join(as.data.frame(as.table(n_mat)) %>% rename(var1 = Var1, var2 = Var2, n = Freq),
            by = c("var1", "var2")) %>%
  mutate(i = as.integer(var1), j = as.integer(var2))

# Figure: lower triangle ------------------------------------------------------

plot_cor <- ggplot(cor_long %>% filter(i > j), aes(x = var2, y = var1, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       midpoint = 0, limits = c(-1, 1), name = expression("Spearman's " * rho)) +
  scale_y_discrete(limits = rev(levels(cor_long$var1))[-length(cov_vars)]) +
  scale_x_discrete(limits = levels(cor_long$var2)[-length(cov_vars)]) +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line   = element_blank(),
        axis.ticks  = element_blank())
plot_cor

# SAVE ------------------------------------------------------------------------

dir.create(here("Output", "Supplementary"), showWarnings = FALSE, recursive = TRUE)

write.csv(cov_data, here("Output/Supplementary/SI_covariate_plot_data.csv"), row.names = FALSE)
write.csv(data.frame(variable = rownames(cor_mat), round(cor_mat, 2), check.names = FALSE),
          here("Output/Supplementary/SI_covariate_correlations.csv"), row.names = FALSE)

ggsave(here("Output/Figures/SI_covariate_correlations.png"), plot = plot_cor,
       width = 18, height = 15, units = "cm", dpi = 300)
ggsave(here("Output/Figures/SI_covariate_correlations.svg"), plot = plot_cor,
       width = 18, height = 15, units = "cm")
