##################################
## SEMs to test the hypotheses: ##
## I) Energy-richness           ##
## II) Habitat heterogeneity    ##
##################################

# Data:

resp_data <- read.csv("Data/Processed/resp_data.csv")
str(resp_data)
exp_data <- readRDS("Data/Processed/pca_indexes.rds")
str(exp_data)
mean_exp_data <- exp_data[[1]]
delta_exp_data <- exp_data[[2]]

data_all <- resp_data %>% 
  left_join(mean_exp_data, by = "Plot_ID") %>%
  left_join(delta_exp_data, by = "Plot_ID") %>%
  select(Plot_ID, Treatment2, Legacy, RegTime, MeanIndex1, MeanIndex2, DeltaIndex1, group, Abundance, alpha_q0, alpha_q0_rar) %>%
  filter(!Plot_ID %in% c("PR35", "CR15")) # no explanatory data information for these plots. Only ants sampled them

data_rec <- data_all %>% filter(Treatment2 != "old-growth forest")

data_all %>%
  group_by(group) %>%
  summarise(
    n = n()
  ) %>%
  arrange(n)

data_rec %>%
  group_by(group) %>%
  summarise(
    n = n()
  ) %>%
  arrange(n)

## Small n for lavaan, so continuing with brms

# SEM with the full data set and non-standardized data:

## Checkin brms SEM model assumptions:

### Multicollinearity

data_all %>% 
  select(MeanIndex1, MeanIndex2, DeltaIndex1) %>%
  distinct() %>%  # plot-level, so deduplicate
  cor(use = "complete.obs") %>%
  round(2)

data_rec %>%
  select(MeanIndex1, MeanIndex2, DeltaIndex1, RegTime) %>%
  distinct() %>%
  cor(use = "complete.obs") %>%
  round(2)

## Distributions and overdispersion

### Richness:
resp_data %>%
  group_by(group) %>%
  summarise(
    mean_rich = mean(alpha_q0),
    var_rich = var(alpha_q0),
    ratio = var_rich / mean_rich  # if >> 1, overdispersed 
  ) # Mostly all overdispersed, but ground birds are underdispersed - should be acknowledged

### Abundance:
resp_data %>%
  group_by(group) %>%
  summarise(
    mean_ab = mean(Abundance),
    var_ab = var(Abundance),
    ratio = var_ab / mean_ab  # if >> 1, overdispersed → negbinomial
  ) # Mostly all overdispersed

### Richness:
resp_data %>%
  ggplot(aes(x = alpha_q0)) +
  geom_histogram(bins = 30) +
  facet_wrap(~group, scales = "free") 

resp_data %>%
  filter(group %in% c("Ground_mammals", "Ground_birds", "Dung_beetles")) %>%
  mutate(
    original   = alpha_q0,
    log_trans  = log(alpha_q0 + 1), # best for dung beetles and worst-case-scenario for ground birds
    sqrt_trans = sqrt(alpha_q0), # best for ground mammals
    cbrt_trans = alpha_q0^(1/3)
  ) %>%
  pivot_longer(cols = c(original, log_trans, sqrt_trans, cbrt_trans),
               names_to = "transformation", values_to = "value") %>%
  ggplot(aes(x = value)) +
  geom_histogram(bins = 20) +
  facet_grid(group ~ transformation, scales = "free")

### Abundance:
resp_data %>%
  mutate(alpha_q0_trans = log(alpha_q0 + 1)) %>%
  ggplot(aes(x = alpha_q0_trans)) +
  geom_histogram(bins = 30) +
  facet_wrap(~group, scales = "free")


resp_data %>%
  ggplot(aes(x = Abundance)) +
  geom_histogram(bins = 30) +
  facet_wrap(~group, scales = "free") 

## Model 1 (all data, regtime not included)

f_abundance <- bf(abundance_trans)
f_diversity <- bf(alpha_q0_trans ~ MeanIndex1 + MeanIndex2 + DeltaIndex1 + abundance_trans)

fit <- brm(
  f_abundance + f_diversity + set_rescor(TRUE),
  data = group_data,
  family = gaussian(),
  chains = 4, cores = 4
)