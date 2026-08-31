# =============================================================
# Figure 2: Mean forest structure and structural heterogeneity
#           as a function of recovery time
#
# Assumes a PLOT-LEVEL dataframe (one row per plot, n = 45 recovery
# plots), not the taxon-stacked pooled dataframe. Structural axes
# (MeanIndex1, DeltaIndex1) are shared across taxa, so this should
# be fit once on the plot-level data, not per taxon.
#
# Requires: brms model objects for the two structural equations,
# OR a quick standalone fit if you don't want to reuse the SEM fits.
# Both options are shown below — use whichever matches your workflow.
# =============================================================

# -------------------------------------------------------------
# 1. Load plot-level data
#    Expect columns: R_RegTime, MeanIndex1, DeltaIndex1
#    (one row per plot; n = 45 recovery plots)
# -------------------------------------------------------------
plot_data <- read.csv(here("Data", "Processed", "pca_indexes_rec.csv"))
og_data <- read.csv(here("Data", "Processed", "pca_indexes_rec_og_proj.csv"))
# plot_data <- data_rec$frogs %>% distinct(R_RegTime, MeanIndex1, DeltaIndex1)  # example fallback

# -------------------------------------------------------------
# 2. Fit the two structural equations

# fit_struct <- brm(
#   bf(Rec_MeanIndex1 ~ scale(log(R_RegTime))) +
#     bf(Rec_DeltaIndex1 ~ scale(R_RegTime)) +
#     set_rescor(FALSE),
#   data = plot_data,
#   chains = 4, iter = 2000, warmup = 1000, cores = 4,
#   seed = 123
# )
# saveRDS(fit_struct, here("Output", "Models", "fit_struct_plotlevel.rds"))

fit_struct <- readRDS(here("Output", "Models", "fit_struct_plotlevel.rds"))

# -------------------------------------------------------------
# 3. Posterior draws for the fitted line + credible ribbon
#    (on the ORIGINAL R_RegTime scale, not the scaled predictor,
#    so the x-axis is directly interpretable)
# -------------------------------------------------------------
newdata <- tibble(R_RegTime = seq(min(plot_data$R_RegTime),
                                  max(plot_data$R_RegTime),
                                  length.out = 200))

mean_epred <- newdata %>%
  add_epred_draws(fit_struct, resp = "RecMeanIndex1", ndraws = 1000) %>%
  group_by(R_RegTime) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") %>%
  left_join(select(plot_data, R_RegTime, RegTime), by = "R_RegTime")

delta_epred <- newdata %>%
  add_epred_draws(fit_struct, resp = "RecDeltaIndex1", ndraws = 1000) %>%
  group_by(R_RegTime) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") %>%
  left_join(select(plot_data, R_RegTime, RegTime), by = "R_RegTime")

# -------------------------------------------------------------
# 4. Publication theme
# -------------------------------------------------------------
theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line          = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks         = element_line(linewidth = 0.4, colour = "black"),
      axis.text          = element_text(colour = "black", size = base_size - 1),
      axis.title         = element_text(colour = "black", size = base_size),
      panel.grid         = element_blank(),
      plot.title         = element_text(size = base_size, face = "plain", hjust = 0),
      legend.position    = "none",
      plot.margin        = margin(5, 8, 5, 5)
    )
}

og_col <- "#5e655a" 
point_col <- "black"
line_col  <- "grey50"   # swap for your figure's H1 colour if matching Fig. 1/3

age_breaks <- plot_data %>%
  distinct(R_RegTime, RegTime) %>%
  arrange(R_RegTime)

thin_idx <- round(seq(1, nrow(age_breaks), length.out = 8))
age_breaks_thinned <- age_breaks[thin_idx, ]

# -------------------------------------------------------------
# Panels A/B — PCA ordinations, restyled to match theme_pub()
# -------------------------------------------------------------
var_labels <- c(
  std_mean_vvh  = "VVH", std_mean_scl  = "SCL", std_mean_cnh  = "CNH",
  std_delta_vvh = "VVH", std_delta_scl = "SCL", std_delta_cnh = "CNH"
)

pca_mean_rec <- readRDS("Data/Processed/pca_outputs_rec.rds")[[1]]
pca_delta_rec <- readRDS("Data/Processed/pca_outputs_rec.rds")[[2]]

mean_loadings_rec <- readRDS("Data/Processed/pca_outputs_rec.rds")[[3]]
mean_loadings_rec  <- mean_loadings_rec  %>% mutate(label = dplyr::recode(variable, !!!var_labels))
delta_loadings_rec <- readRDS("Data/Processed/pca_outputs_rec.rds")[[4]]
delta_loadings_rec <- delta_loadings_rec %>% mutate(label = dplyr::recode(variable, !!!var_labels))

p_pca_mean <- ggplot() +
  # geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_point(data = plot_data, aes(x = Rec_MeanIndex1, y = 0),
             colour = point_col, size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_MeanIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = mean_loadings_rec,
               aes(x = 0, xend = Rec_MeanIndex1 * 2,
                   y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), colour = "black", linewidth = 0.5) +
  geom_text(data = mean_loadings_rec,
            aes(x = Rec_MeanIndex1 * 2.3,
                y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Amount of structure (PC1, ", round(pca_mean_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "A)") +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())
p_pca_mean

p_pca_delta <- ggplot() +
  # geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(data = plot_data, aes(x = Rec_DeltaIndex1, y = 0),
             colour = point_col, size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_DeltaIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = delta_loadings_rec,
               aes(x = 0, xend = Rec_DeltaIndex1 * 3,
                   y = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), colour = "black", linewidth = 0.5) +
  geom_text(data = delta_loadings_rec,
            aes(x = Rec_DeltaIndex1 * 3 * 1.15,
                y = seq(0.05, 0.20, length.out = nrow(delta_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Structural heterogeneity (PC1, ", round(pca_delta_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "B)") +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())
p_pca_delta

# -------------------------------------------------------------
# 5. Panel C — Mean forest structure ~ recovery time
# -------------------------------------------------------------

og_x_position <- max(plot_data$R_RegTime) + 2

p_mean <- ggplot() +
  geom_ribbon(data = mean_epred, aes(x = R_RegTime, ymin = lower, ymax = upper),
              fill = line_col, alpha = 0.15) +
  geom_line(data = mean_epred, aes(x = R_RegTime, y = estimate),
            colour = line_col, linewidth = 0.8) +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_MeanIndex1),
             colour = point_col, size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_MeanIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Amount of structure", title = "C)") +
  theme_pub()
p_mean

# -------------------------------------------------------------
# 6. Panel D — Structural heterogeneity ~ recovery time
#    (raw points matter here — this is the variance-collapse
#    pattern, not a clean linear decline, so don't let the fitted
#    line visually dominate the scatter)
# -------------------------------------------------------------
p_delta <- ggplot() +
  geom_ribbon(data = delta_epred, aes(x = R_RegTime, ymin = lower, ymax = upper),
              fill = line_col, alpha = 0.15) +
  geom_line(data = delta_epred, aes(x = R_RegTime, y = estimate),
            colour = line_col, linewidth = 0.8, linetype = "dashed") +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_DeltaIndex1),
             colour = point_col, size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_DeltaIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Structural heterogeneity", title = "D)") +
  theme_pub()
p_delta

# -------------------------------------------------------------
# 7. Combine and export
# -------------------------------------------------------------
fig2 <- p_pca_mean + p_pca_delta + p_mean + p_delta + plot_layout(nrow = 2, ncol = 2)

ggsave(here("Output", "Figures", "Figure2_structure_vs_time.svg"),
       fig2, width = 7.2, height = 6.5, units = "in")

fig2
