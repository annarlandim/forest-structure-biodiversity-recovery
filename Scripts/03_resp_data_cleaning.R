############################
## Response data cleaning ##
############################

# Use the abundance and diversity of the different taxa
# Raw and standardized diversity data from Metz et al. 2026, Nature

# Raw data:

ants <- read.table(file = "Data/Raw/Response/Ants_standardized.csv", header = TRUE, sep = "")
str(ants)
ants$group <- "Ants"

bats <- read.table(file = "Data/Raw/Response/Bats_standardized.csv", header = TRUE, sep = "")
str(bats)
bats$group <- "Bats"

## Include bacteria?
  # I would have to re-standardize the data, though, because data in Timo et al. 2026 
  # is separated for 10cm and 50cm, which doesn't make sense for us
bact_10 <- read.csv(file = "Data/Raw/Response/Bacteria_10_cm_depth.csv")
str(bact_10) # community matrix
bact_50 <- read.csv(file = "Data/Raw/Response/Bacteria_50_cm_depth.csv")
str(bact_50) # community matrix
bact <- bind_rows(bact_10, bact_50) %>%
  group_by(Plot) %>%
  summarise(across(everything(), ~ sum(.x, na.rm = TRUE)))
str(bact)

bees <- read.table(file = "Data/Raw/Response/Bees_standardized.csv", header = TRUE, sep = "")
str(bees)
bees$group <- "Bees"

dbtl <- read.table(file = "Data/Raw/Response/Dung_beetles_standardized.csv", header = TRUE, sep = "")
str(dbtl)
dbtl$group <- "Dung_beetles" 

sbtl <- read.table(file = "Data/Raw/Response/Saproxylic_beetles_standardized.csv", header = TRUE, sep = "")
str(sbtl)
sbtl$group <- "Saproxylic_beetles"

frogs <- read.table(file = "Data/Raw/Response/Frogs_standardized.csv", header = TRUE, sep = "")
str(frogs)
frogs$group <- "Frogs"

fbirds <- read.table(file = "Data/Raw/Response/Frugivorous_birds_standardized.csv", header = TRUE, sep = "")
str(fbirds)
fbirds$group <- "Frugivorous_birds"

grnd_birds <- read.csv(file = "Data/Raw/Response/Ground_birds_standardized.csv", header = TRUE, sep = "") # frugivorous birds from the ground - camera traps
str(grnd_birds)  
grnd_birds$group <- "Ground_birds"

grnd_mmls <- read.csv(file = "Data/Raw/Response/Ground_mammals_standardized.csv", header = TRUE, sep = "")
str(grnd_mmls) 
grnd_mmls$group <- "Ground_mammals"

ll_art <- read.csv(file = "Data/Raw/Response/Leaf-litter_arthropods_standardized.csv", header = TRUE, sep = "")
str(ll_art) 
ll_art$group <- "Leaf-litter_arthropods"

moths <- read.csv2(file = "Data/Raw/Response/Moths_standardized.csv", header = TRUE, sep = "")
str(moths) 
moths <- moths %>%
  mutate(across(c(alpha_q0_rar), as.numeric)) 
moths$group <- "Moths"

noc_insc <- read.csv(file = "Data/Raw/Response/Nocturnal_insects_standardized.csv", header = TRUE, sep = "")
str(noc_insc) 
noc_insc$group <- "Nocturnal_insects"
# Cleaning into one data set only with raw abundance and richness and standardized richnesss 

# Save data

resp_data <- ants %>%
  select(Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar) %>%
  bind_rows(select(bats, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(bees, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(dbtl, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(fbirds, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(frogs, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(grnd_birds, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(grnd_mmls, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(ll_art, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(moths, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(noc_insc, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar)) %>%
  bind_rows(select(sbtl, Plot_ID, Treatment2, Legacy, RegTime, group, Abundance, alpha_q0, alpha_q0_rar))

# write.csv(resp_data, file = "Data/Processed/resp_data.csv", row.names = F)
