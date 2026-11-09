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
plot_data <- plot_data %>%
  mutate(Legacy = case_when(
    grepl("cacao", Treatment2, ignore.case = TRUE) ~ "Cacao",
    grepl("pasture", Treatment2, ignore.case = TRUE) ~ "Pasture"
  ))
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
newdata <- expand_grid(
  R_RegTime = seq(min(plot_data$R_RegTime), max(plot_data$R_RegTime), length.out = 200),
  Legacy    = c("Cacao", "Pasture")
)

mean_epred <- newdata %>%
  add_epred_draws(fit_struct, resp = "RecMeanIndex1",
                  ndraws = 1000, re_formula = NA) %>%
  group_by(R_RegTime, Legacy) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups  = "drop") %>%
  left_join(select(plot_data, R_RegTime, RegTime), by = "R_RegTime")

delta_epred <- newdata %>%
  add_epred_draws(fit_struct, resp = "RecDeltaIndex1", ndraws = 1000) %>%
  group_by(R_RegTime, Legacy) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") 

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
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_MeanIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_MeanIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  labs(x = "Recovery time (years)", y = "Amount of structure", title = "a") +
  theme_pub() +
  theme(legend.position = c(0.08, 0.9))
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
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_DeltaIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_DeltaIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Structural heterogeneity", title = "b") +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  theme_pub()
p_delta

# -------------------------------------------------------------
# 7. Combine and export
# -------------------------------------------------------------
fig2 <- p_mean + p_delta + plot_layout(nrow = 1, ncol = 2)

ggsave(here("Output", "Figures", "Figure2_structure_vs_time.svg"),
       fig2, width = 7.2, height = 3.2, units = "in")

fig2

# =============================================================
# Supplementary figure: raw richness-age correlation vs.
# SEM direct-time path, per taxon — styled to match Fig. 2/3/4
# =============================================================

# -------------------------------------------------------------
# Category assignment, from main-text results (Fig. 3/4):
# used to color points consistently with the paper's established
# pathway color scheme (blue = MIH, light green = direct-time,
# orange = habitat-heterogeneity, black = unsupported)
# -------------------------------------------------------------

taxa1 <- c("ants", "bats", "bees", "dbtl", "f_birds", "frogs",
           "g_birds", "g_mmls", "ll_art", "moths", "sbtl",
           "sdlngs", "trmt")

taxa2 <- taxa <- c("ants", "bats", "bees", "dbtl", "fbirds", "frogs",
                    "gbirds", "gmmls", "llart", "moths", "sbtl",
                    "sdlngs", "trmt")

simp_hs <- read.csv("Output/std_ef_simp_hs.csv")

resp_data   <- readRDS("Data/Processed/resp_data.RDS")
exp_data    <- read.csv("Data/Processed/pca_indexes.csv")
pca_ind_rec <- read.csv("Data/Processed/pca_indexes_rec.csv")

# not including noc_insc anymore because they have no true abundance:

resp_data[["noc_insc"]] <- NULL

global_rank <- exp_data %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime)) %>%
  distinct(Plot_ID, RegTime) %>%
  mutate(R_RegTime_global = dense_rank(RegTime))

data_rec <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(pca_ind_rec %>% select(-R_RegTime), by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime,
           MeanIndex1 = Rec_MeanIndex1, DeltaIndex1 = Rec_DeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
              by = "Plot_ID") %>%
    filter(!is.na(MeanIndex1))
}, resp_data, names(resp_data))


# -------------------------------------------------------------
# 1. Raw richness ~ recovery time, per taxon (unchanged)
# -------------------------------------------------------------
raw_time_assoc <- purrr::map_dfr(taxa1, function(tx) {
  df <- data_rec[[tx]]
  data.frame(
    taxon = tx,
    r_spearman = cor(df$raw_rich, df$R_RegTime,
                     method = "spearman", use = "complete.obs")
  )
}) %>%
  mutate(taxon_key = gsub("_", "", taxon))


# -------------------------------------------------------------
# 2. Standardized direct-time path from the hypothesis-specified
#    community models (same values as in Fig. 4 and Table S1)
# -------------------------------------------------------------
sem_direct_time <- simp_hs %>%
  filter(param == "rawrich_scaleR_RegTime", taxon != "nocinsc") %>%
  transmute(taxon_key = taxon,
            beta_time = beta_std,
            beta_lo   = beta_std_lo,
            beta_hi   = beta_std_hi,
            pd_time   = pd)

# -------------------------------------------------------------
# 3. Combine with pathway category and readable labels
# -------------------------------------------------------------
taxon_labels <- c(
  ants = "Ants", bats = "Bats", bees = "Bees", dbtl = "Dung beetles",
  sbtl = "Saproxylic beetles", frogs = "Frogs", fbirds = "Frugivorous birds",
  gbirds = "Ground-dwelling birds", gmmls = "Ground mammals",
  llart = "Leaf-litter arthropods", moths = "Moths",
  sdlngs = "Seedlings", trmt = "Termites"
)

## plot:

category_lookup <- tibble::tribble(
  ~taxon,    ~category,
  "sdlngs",  "MIH",
  "fbirds",  "MIH",
  "dbtl",    "MIH",
  "frogs",   "MIH",
  "gmmls",   "MIH",
  "gbirds",  "Direct-time",
  "sbtl",    "Direct-time",
  "llart",   "Habitat-heterogeneity",
  "ants",    "None",
  "bats",    "None",
  "bees",    "None",
  "moths",   "None",
  "trmt",    "None"
)

pathway_colors <- c(
  "MIH"                   = "#2C6DAF",  # blue, match Fig. 3/4
  "Direct-time"           = "#7FB37A",  # light green, match Fig. 3/4
  "Habitat-heterogeneity" = "#E08A2E",  # orange, match Fig. 3/4
  "None"                  = "black"
)

time_check <- raw_time_assoc %>%
  left_join(sem_direct_time, by = "taxon_key") %>%
  left_join(category_lookup, by = c("taxon_key" = "taxon")) %>%
  mutate(label = taxon_labels[taxon_key])

# check nothing is missing before plotting
stopifnot(!any(is.na(time_check$beta_time)), nrow(time_check) == 13)
print(time_check)

p_time_check <- ggplot(time_check, aes(x = r_spearman, y = beta_time)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_linerange(aes(ymin = beta_lo, ymax = beta_hi, colour = category),
                 linewidth = 0.5, alpha = 0.6) +
  geom_point(aes(colour = category), size = 2.2) +
  # ggrepel::geom_text_repel(aes(label = label), size = 3, colour = "black",
  #                          seed = 123, max.overlaps = 20) +
  scale_colour_manual(values = pathway_colors, guide = "none") +
  labs(x = "Correlation between richness and recovery time (Spearman r)",
       y = "Direct effect of recovery time on richness\n(standardized path coefficient)") +
  theme_pub()

p_time_check

ggsave(here("Output", "Figures", "FigureS_time_check.svg"),
       p_time_check, width = 5.5, height = 4.5, units = "in")

# =============================================================
# Supplementary figure: Figure 2 separated by legacy
# =============================================================

# bf_mean_sm  <- bf(MeanIndex1  ~ scale(log(R_RegTime)) * Legacy, family = gaussian())
# bf_delta <- bf(DeltaIndex1 ~ scale(R_RegTime) * Legacy,       family = gaussian())
# 
# fit_struct_sm <- brm(
#     bf(Rec_MeanIndex1 ~ scale(log(R_RegTime)) * Legacy) +
#       bf(Rec_DeltaIndex1 ~ scale(R_RegTime) * Legacy) +
#       set_rescor(FALSE),
#     data = plot_data,
#     chains = 4, iter = 2000, warmup = 1000, cores = 4,
#     seed = 123
#   )
# saveRDS(fit_struct_sm, here("Output", "Models", "fit_struct_plotlevel_sm.rds"))

fit_struct_sm <- readRDS(here("Output", "Models", "fit_struct_plotlevel_sm.rds"))
summary(fit_struct_sm)

p_pca_mean_sm <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_point(data = plot_data, 
             aes(x = Rec_MeanIndex1, y = 0, colour = Legacy), 
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data, aes(x = Rec_MeanIndex1, y = 0),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  geom_segment(data = mean_loadings_rec,
               aes(x = 0, xend = Rec_MeanIndex1 * 2,
                   y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                   yend = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec))),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.5) +
  geom_text(data = mean_loadings_rec,
            aes(x = Rec_MeanIndex1 * 2.3,
                y = seq(0.05, 0.20, length.out = nrow(mean_loadings_rec)),
                label = label),
            colour = "black", size = 3) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Amount of structure (PC1, ", round(pca_mean_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "a", colour = "Land-use Legacy") +
  theme_pub() +
  theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        legend.position = c(0.2,0.8))
p_pca_mean_sm

p_pca_delta_sm <- ggplot() +
  # geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(data = plot_data, aes(x = Rec_DeltaIndex1, y = 0, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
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
  scale_color_manual(values = c("Cacao" = "#FFBD00", "Pasture" = "#390099")) +
  scale_y_continuous(limits = c(-0.1, 0.3)) +
  labs(x = paste0("Structural heterogeneity (PC1, ", round(pca_delta_rec$Vaccounted[2,1] * 100, 1), "%)"),
       y = NULL, title = "b") +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        legend.position = "none")
p_pca_delta_sm

# -------------------------------------------------------------
# 5. Panel C — Mean forest structure ~ recovery time
# -------------------------------------------------------------

newdata_sm <- expand_grid(
  R_RegTime = seq(min(plot_data$R_RegTime),
                  max(plot_data$R_RegTime),
                  length.out = 200),
  Legacy = c("Cacao", "Pasture") 
)

time_mapping <- plot_data %>% distinct(R_RegTime, RegTime)

mean_epred_sm <- newdata_sm %>%
  add_epred_draws(fit_struct_sm, resp = "RecMeanIndex1", ndraws = 1000) %>%
  group_by(Legacy, R_RegTime) %>% 
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") %>%
  left_join(time_mapping, by = "R_RegTime")

og_x_position <- max(plot_data$R_RegTime) + 2

p_mean_sm <- ggplot() +
  geom_ribbon(data = mean_epred_sm, aes(x = R_RegTime, ymin = lower, ymax = upper, fill = Legacy),
              alpha = 0.15) +
  geom_line(data = mean_epred_sm, aes(x = R_RegTime, y = estimate, colour = Legacy),
            linewidth = 0.8) +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_MeanIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_MeanIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", 
                                "Pasture" = "#390099", 
                                "Old-growth" = og_col)) +
  scale_fill_manual(values = c("Cacao" = "#FFBD00", 
                               "Pasture" = "#390099")) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Amount of structure", title = "C)", colour = "Legacy", fill = "Legacy") +
  theme_pub()
p_mean_sm

# -------------------------------------------------------------
# 6. Panel D — Structural heterogeneity ~ recovery time
#    (raw points matter here — this is the variance-collapse
#    pattern, not a clean linear decline, so don't let the fitted
#    line visually dominate the scatter)
# -------------------------------------------------------------

delta_epred_sm <- newdata_sm %>%
  add_epred_draws(fit_struct_sm, resp = "RecDeltaIndex1", ndraws = 1000) %>%
  group_by(Legacy, R_RegTime) %>%
  summarise(estimate = median(.epred),
            lower    = quantile(.epred, 0.025),
            upper    = quantile(.epred, 0.975),
            .groups = "drop") %>%
  left_join(time_mapping, by = "R_RegTime")

p_delta_sm <- ggplot() +
  geom_ribbon(data = delta_epred_sm, aes(x = R_RegTime, ymin = lower, ymax = upper, fill = Legacy),
              alpha = 0.15) +
  geom_line(data = delta_epred_sm, aes(x = R_RegTime, y = estimate, colour = Legacy),
            linewidth = 0.8, linetype = "dashed") +
  geom_point(data = plot_data, aes(x = R_RegTime, y = Rec_DeltaIndex1, colour = Legacy),
             size = 1.8, alpha = 0.75, shape = 16) +
  geom_point(data = og_data,
             aes(x = og_x_position, y = Rec_DeltaIndex1),
             colour = og_col, size = 1.8, alpha = 0.75, shape = 17) +
  scale_color_manual(values = c("Cacao" = "#FFBD00", 
                                "Pasture" = "#390099", 
                                "Old-growth" = og_col)) +
  scale_fill_manual(values = c("Cacao" = "#FFBD00", 
                               "Pasture" = "#390099")) +
  scale_x_continuous(breaks = age_breaks_thinned$R_RegTime, labels = age_breaks_thinned$RegTime) +
  labs(x = "Recovery time (years)", y = "Structural heterogeneity", title = "D)", colour = "Legacy", fill = "Legacy") +
  theme_pub()
p_delta_sm

# -------------------------------------------------------------
# 7. Combine and export
# -------------------------------------------------------------
fig_sm <- p_pca_mean_sm + p_pca_delta_sm + plot_layout(nrow = 1, ncol = 2)
fig_sm

ggsave(here("Output", "Figures", "FigureSM_structure_PCAs.svg"),
       fig_sm, width = 7.2, height = 3.2, units = "in")
