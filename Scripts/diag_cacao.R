suppressPackageStartupMessages({library(brms); library(dplyr); library(here)})

f1 <- here("Output/Models/noc_insc_c_1.rds")
cat("noc_insc_c_1.rds exists:", file.exists(f1), "\n")
if (file.exists(f1)) {
  m <- readRDS(f1)
  cat("nobs:", nobs(m), "\n")
  cat("family:", m$family$family, "\n")
}

resp_data <- readRDS(here("Data/Processed/resp_data.RDS"))
exp_data  <- read.csv(here("Data/Processed/pca_indexes.csv"))
df <- resp_data[["noc_insc"]] %>%
  rename(Plot_ID = plot) %>%
  left_join(exp_data, by = "Plot_ID") %>%
  filter(!Plot_ID %in% c("PR35","CR15")) %>%
  mutate(RegTime = if_else(RegTime == 55, 120, RegTime))

cat("Total plots for noc_insc:", nrow(df), "\n")
cat("Treatment2 counts:\n")
print(table(df$Treatment2))
cacao_treats <- c("active cacao","cacao regeneration early","cacao regeneration late")
cat("Cacao-filter n:", sum(df$Treatment2 %in% cacao_treats), "\n")
