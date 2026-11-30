#############################################################
## 04_VIFs.R
## Variance inflation factors among the SEM predictors (reported in the Methods)
##
## Input : Data/Processed/{resp_data.RDS, exp_data.csv, pca_indexes.csv, pca_indexes_rec.csv}
## Output: console only
#############################################################

pca_ind_all <- read.csv(here("Data/Processed/pca_indexes.csv"))
pca_ind_rec <- read.csv(here("Data/Processed/pca_indexes_rec.csv"))

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
str(resp_data)
exp_data <- read.csv(here("Data/Processed/exp_data.csv"))
str(exp_data)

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

data_all <- Map(function(taxon_df, taxon_name) {
  taxon_df %>%
    rename(Plot_ID = plot) %>%
    left_join(pca_ind_all, by = "Plot_ID") %>%
    select(Plot_ID, Treatment2, RegTime,
           MeanIndex1, DeltaIndex1,
           abundance, raw_rich, rr_rich_mn, rr_rich_sd) %>%
    filter(!Plot_ID %in% c("PR35", "CR15")) %>%
    mutate(group = taxon_name) %>%
    left_join(global_rank %>% select(Plot_ID, R_RegTime = R_RegTime_global),
              by = "Plot_ID") %>%
    filter(!is.na(MeanIndex1))
}, resp_data, names(resp_data))

nrow(data_rec$sbtl)      
names(data_rec$sbtl)     # should now include R_RegTime

df_sbtl_rec <- data_rec$sbtl 
df_sbtl_rec$log_abund <- log(df_sbtl_rec$abundance + 1)
str(data_rec$sbtl)

cor(data_all$sbtl$MeanIndex1, data_all$sbtl$R_RegTime)
cor(data_rec$sbtl$MeanIndex1, data_rec$sbtl$R_RegTime)

cor(data_all$sbtl$DeltaIndex1, data_all$sbtl$R_RegTime)
cor(data_rec$sbtl$DeltaIndex1, data_rec$sbtl$R_RegTime)

cor(data_all$sbtl$DeltaIndex1, data_all$sbtl$MeanIndex1)
cor(data_rec$sbtl$DeltaIndex1, data_rec$sbtl$MeanIndex1)

# ---- Abundance equation VIF ----
m_abund_vif <- lm(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                  data = df_sbtl_rec)
vif(m_abund_vif)

# ---- Richness equation VIF (includes log_abund) ----
m_rich_vif <- lm(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                   scale(log_abund),
                 data = df_sbtl_rec)
vif(m_rich_vif)

df_sbtl_all <- data_all$sbtl
df_sbtl_all$log_abund <- log(df_sbtl_all$abundance + 1)

m_abund_vif_all <- lm(abundance ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1),
                      data = df_sbtl_all)
vif(m_abund_vif_all)

m_rich_vif_all <- lm(raw_rich ~ scale(R_RegTime) + scale(MeanIndex1) + scale(DeltaIndex1) +
                       scale(log_abund),
                     data = df_sbtl_all)
vif(m_rich_vif_all)
