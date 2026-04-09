###############################
## Explanatory data cleaning ##
###############################

# Get the mean and variance of the explanatory variables
# to run the PCAs

# Raw data:

## Master file from Reassembly:
master <- read.csv("Data/Raw/Explanatory/Ecuador Plots_Master_V2.csv")
str(master)

master <- master %>%
  mutate(RegTime = case_when(
    Treatment == "active cacao" | Treatment == "active pasture" ~ 0,
    Treatment == "old-growth forest" ~ 55,
    TRUE ~ 2023 - Regeneration_year)) %>%
  mutate(Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID))

## Vertical vegetation heterogeneity (Landim et al. 2026)
vvh <- read.csv("Data/Raw/Explanatory/Plot_data_SP4_ARL.csv")[, 1:8]
str(vvh)

## Sub-canopy light derived from Solariscope measurements (Hausmann et al. 2026)
scl <- read.csv2("Data/Raw/Explanatory/rawdata_TreM.csv")
str(scl)

## Vertical stratification (ENL),  vegetation density (MeanFRAC) and canopy height (Ehbrecht et al. 2026)
## took canopy height from Ehbrecht et al. 2026 because this info in Escobar et al. 2025 is used to estimate agb
ehb <- read.csv2("Data/Raw/Explanatory/reassembly_tls_singlescan_data_all.csv")
str(ehb)

## Above-ground biomass (Escobar et al. 2025)
agb <- read.csv("Data/Raw/Explanatory/tree_data_measures (1).csv")
str(agb)
tree <- read.csv("Data/Raw/Explanatory/Trees.csv")
str(tree)

# Extracting/estimating variables

## Vertical vegetation heterogeneity
vvh <- vvh %>%
  mutate(Plot_ID = stringr::str_extract(observation_ID, "(?<=_)[A-Z]{2}[0-9]{2}(?=_)"),
         Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID)) 

vvh %>% # checking if 5 points per plot:
  distinct(Plot_ID, sample) %>%
  count(Plot_ID) # West shows 2 times for CR03 and PR22 is missing Center

vvh <- vvh %>%  
  group_by(Plot_ID, sample, character) %>% # renaming CR03 Wests into West.1 and West.2
  mutate(sample = if_else(row_number() == 2, paste0(sample, ".2"), 
                          if_else(row_number() == 1 & n() > 1, paste0(sample, ".1"), sample))) %>%
  ungroup()

vvh_matrix <- vvh %>%
  filter(!character %in% c("CanopyOpenness", "HighestTree")) %>% # remove unwanted variables to estimate vvh
  select(Plot_ID, sample, character, value) %>%
  spread(key = character, value = value, fill = 0)
head(vvh_matrix)

shannon <- diversity(vvh_matrix[, -(1:2)], index = "shannon")

v_vvh <- data.frame(Plot_ID = vvh_matrix$Plot_ID, sample = vvh_matrix$sample, vvh = shannon)
str(v_vvh)

## Sub-canopy light derived from Solariscope measurements (Hausmann et al. 2026)

## Vertical stratification (ENL),  vegetation density (MeanFRAC) and canopy height
ehb <- ehb %>%
  rename(Plot_ID = plot.id, sample = scan.id) %>%
  mutate(Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID))

ehb %>% # checking if 5 points per plot:
  distinct(Plot_ID, sample) %>%
  count(Plot_ID) # CA63, CA64, PA55, PA57 and PR23 have less than 5, but not apparent mistakes with the data

enl <- ehb %>% select(Plot_ID, sample, enl) %>% mutate(enl = as.numeric(enl))
mfc <- ehb %>% select(Plot_ID, sample, mean.frac) %>% mutate(mean.frac = as.numeric(mean.frac))
cnh <- ehb %>% select(Plot_ID, sample, canopy.height)

## Above-ground biomass
# NOTE: multi-stemmed individuals treated as separate individuals for AGB calculation
agb <- agb %>% 
  rename(Plot_ID = Plot) %>%
  mutate(Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID)) %>%
  mutate(DBH = Circumference / pi)

nrow(agb) # 7972

agb <- agb %>% 
  filter(DBH >= 7.95)

nrow(agb) # 7961

tree <- tree %>%
  rename(Plot_ID = Plot) %>%
  mutate(Plot_ID = if_else(Plot_ID == "PR28", "OG28", Plot_ID)) 

### Issue with left_join tree below. Checking duplicates in tree data frame:

tree %>%
     count(Plot_ID, Number) %>%
     filter(n > 1) # CR06 has three NAs that are not considered in agb df, but OG42 has 2 188 instead of one 189
tree[tree$Plot_ID == "OG42" & tree$Code == "OG42-189", "Number"] <- "189" 

agb <- agb %>%
  mutate(StemID = if_else(Stem == "", 
                          as.character(Number), 
                          paste(Number, Stem, sep = "_"))) %>%
  mutate(Number = as.character(Number)) %>%
  left_join(tree %>% select(Plot_ID, Number, Family, Species), 
            by = c("Plot_ID", "Number"))

wd <- getWoodDensity(
  genus   = word(agb$Species, 1),
  species = word(agb$Species, 2),
  family  = agb$Family,
  stand   = agb$Plot_ID    # used for plot-level mean when no ID available
)

agb$WoodDensity <- wd$meanWD

agb$agb <- computeAGB(
  D  = agb$DBH,
  WD = agb$WoodDensity,
  H  = agb$Height
)
### Warning: some NA values in given heigths.
sum(is.na(agb$Height))
agb %>%
  filter(is.na(Height)) %>%
  count(Plot_ID)

### Since the NAs are spread across many plots, a site-specific model is the best approach:
### Finding the best model:
### (different mathematical functions per model)
methods <- c("log1", "log2", "weibull", "michaelis")
hd_models <- lapply(methods, function(m) {
  modelHD(
    D = agb$DBH[!is.na(agb$Height)],
    H = agb$Height[!is.na(agb$Height)],
    method = m,
    useWeight = TRUE
  )
})

names(hd_models) <- methods

# Compare RSE across models
do.call(rbind, lapply(methods, function(m) {
  data.frame(
    method = m,
    RSE    = hd_models[[m]]$RSE
  )
}))
### Weibull has the lowest Residual Standard Error
### Retrieve missing heights using weibull model:
retrieved_H <- retrieveH(
  D     = agb$DBH,
  model = hd_models[["weibull"]]
)

agb$Height <- if_else(is.na(agb$Height),
                                retrieved_H$H,
                                agb$Height)
sum(is.na(agb$Height))

agb$agb <- computeAGB(
  D  = agb$DBH,
  WD = agb$WoodDensity,
  H  = agb$Height
)

str(agb)
agb <- agb %>% select(Plot_ID, agb)

# Estimating the mean and delta (Pellet and Valbuena 2025) from each variable per plot:

## Variables bounds:

### Lower-bounded variables (variables with minimum value, usually 0, but no maximum): 
    # Lower bound in 0: agb, canopy height  
    # Lower bound in 1: enl (max would be total number of layers, so no true max), 
                      # mean.frac (min: 1 because one-dimensional line has fractal dimension = 1,
                                  # not sure about max, but papers show different upper values)

### Double-bounded variables (variables with both minimum and maximum values): 
                      # vvh (min = 0, max = log(n strata), so log(8) = 2.079442)

## Checking distributions:

### Gamma: lower-bounded at 0 (or any lower bound L), right-skewed
### Beta: double-bounded betwee L and U. Flexible shape. 
          # When the mean is near the centre of the range: more symmetric
          # When the mean is near a boundary: skewed toward that boundary
### Normal: unbounded in theory, but works as approximation for bounded variables when the mean is far from the boundaries
            # symmetric, bell-shaped

hist(v_vvh$vvh) # 0 inflated because of active plots. considering as beta distributed
hist(enl$enl) # normal
hist(mfc$mean.frac) # right-skewed, gamma-like
hist(cnh$canopy.height) # normal
hist(agb$agb) # right-skewed, gamma-like, but very long tail! possible outliers?

## Estimating mean and delta:

v_vvh_summary <- v_vvh %>%
  group_by(Plot_ID) %>%
  summarise(
    mean_vvh  = mean(vvh, na.rm = TRUE),
    var_vvh   = var(vvh, na.rm = TRUE),
    delta_vvh = var_vvh / ((mean_vvh - 0) * (log(8) - mean_vvh))
  )

enl_summary <- enl %>%
  group_by(Plot_ID) %>%
  summarise(
    mean_enl  = mean(enl, na.rm = TRUE),
    var_enl   = var(enl, na.rm = TRUE),
    delta_enl = var_enl / (mean_enl - 1)
  )

mfc_summary <- mfc %>%
  group_by(Plot_ID) %>%
  summarise(
    mean_mfc  = mean(mean.frac, na.rm = TRUE),
    var_mfc   = var(mean.frac, na.rm = TRUE),
    delta_mfc = var_mfc / (mean_mfc - 1)
  )

cnh_summary <- cnh %>%
  group_by(Plot_ID) %>%
  summarise(
    mean_cnh  = mean(canopy.height, na.rm = TRUE),
    var_cnh   = var(canopy.height, na.rm = TRUE),
    delta_cnh = var_cnh / (mean_cnh - 0)
  )

agb_summary <- agb %>%
  group_by(Plot_ID) %>%
  summarise(
    mean_agb  = mean(agb, na.rm = TRUE),
    var_agb   = var(agb, na.rm = TRUE),
    delta_agb = var_agb / (mean_agb - 0)
  )

exp_data <- v_vvh_summary %>%
  left_join(enl_summary, by = "Plot_ID") %>%
  left_join(mfc_summary, by = "Plot_ID") %>%
  left_join(cnh_summary, by = "Plot_ID") %>%
  left_join(agb_summary, by = "Plot_ID")

write.csv(exp_data, file = "Data/Processed/exp_data.csv", row.names = F)
