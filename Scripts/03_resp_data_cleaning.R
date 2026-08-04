############################
## Response data cleaning ##
############################

# Use the abundance and diversity of the different taxa
# Raw and standardized diversity data from Metz et al. 2026, Nature

# Raw data:

bats <- read.csv(file = "Data/Raw/Response/Bats.csv")
str(bats) # community matrix
nrow(bats) # 62 - real nplot
bats[bats$Plot == c("OG28"), "Plot"]

ants <- read.csv2(file = "Data/Raw/Response/raw_ants_termites.csv") %>% filter(Taxon == "Ant")
str(ants) # data frame wide
ants_df <- ants

ants <- ants_df %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = sum(Individuals), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0)
str(ants)
nrow(ants) # 56

ants[ants$Plot == c("OG28", "PR28"), "Plot"]
ants[ants$Plot == c("OG28", "PR28"), "Plot"] <- "OG28"

zeros_ants <- data.frame(
  Plot = setdiff(bats$Plot, ants$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, ants$Plot)),
         ncol  = ncol(ants) - 1,        
         dimnames = list(NULL, names(ants)[-1])),
  check.names = FALSE
)
ants <- bind_rows(ants, zeros_ants)

bees <- read.csv2(file = "Data/Raw/Response/Bees.csv")
str(bees) # data frame long
bees_df <- bees

bees <- bees_df %>%
  filter(!str_detect(Species, regex("NN|NIC", ignore_case = TRUE))) %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = n(), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0) 
str(bees)
nrow(bees) # 62 - real nplots
bees[bees$Plot == c("PR28"), "Plot"]
bees[bees$Plot == c("PR28"), "Plot"] <- "OG28"

dbtl <- read.csv(file = "Data/Raw/Response/Dung_beetles.csv")
str(dbtl) # community matrix
dbtl[dbtl$Plot == c("OG28"), "Plot"]
nrow(dbtl) # 72
dbtl <- dbtl %>% filter(Plot %in% bats$Plot) # 60
zeros_dbtl <- data.frame(
  Plot = setdiff(bats$Plot, dbtl$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, dbtl$Plot)),
         ncol  = ncol(dbtl) - 1,        
         dimnames = list(NULL, names(dbtl)[-1]))
)
dbtl <- bind_rows(dbtl, zeros_dbtl)

sbtl <- read.csv2(file = "Data/Raw/Response/raw_ants_termites.csv") %>% filter(Taxon == "Beetle")
str(sbtl) # data frame wide
sbtl_df <- sbtl

sbtl <- sbtl_df %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = sum(Individuals), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0)
str(sbtl)
nrow(sbtl) # 61

sbtl[sbtl$Plot == c("OG28", "PR28"), "Plot"]
sbtl[sbtl$Plot == c("OG28", "PR28"), "Plot"] <- "OG28"

zeros_sbtl <- data.frame(
  Plot = setdiff(bats$Plot, sbtl$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, sbtl$Plot)),
         ncol  = ncol(sbtl) - 1,        
         dimnames = list(NULL, names(sbtl)[-1])),
  check.names = FALSE
)
sbtl <- bind_rows(sbtl, zeros_sbtl)

frogs <- read.csv(file = "Data/Raw/Response/Frogs.csv")
str(frogs) # community matrix
nrow(frogs) # 38 - real nplot
frogs[frogs$Plot == c("OG28"), "Plot"]

frug_birds <- read.csv(file = "Data/Raw/Response/Frugivorous_birds.csv") # frugivorous birds from canopy and midstory - binoculars
str(frug_birds)
nrow(frug_birds) # 51
frug_birds[frug_birds$Plot == c("OG28"), "Plot"]
zeros_fb <- data.frame(
  Plot = setdiff(bats$Plot, frug_birds$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, frug_birds$Plot)),
         ncol  = ncol(frug_birds) - 1,        
         dimnames = list(NULL, names(frug_birds)[-1]))
)
frug_birds <- bind_rows(frug_birds, zeros_fb)

grnd_birds <- read.csv(file = "Data/Raw/Response/Ground_birds.csv") # frugivorous birds from the ground - camera traps
str(grnd_birds)  
nrow(grnd_birds) # 35
grnd_birds[grnd_birds$Plot == c("PR28"), "Plot"]
zeros_gb <- data.frame(
  Plot = setdiff(bats$Plot, grnd_birds$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, grnd_birds$Plot)),
         ncol  = ncol(grnd_birds) - 1,        
         dimnames = list(NULL, names(grnd_birds)[-1]))
)
grnd_birds <- bind_rows(grnd_birds, zeros_gb)

grnd_mmls <- read.csv(file = "Data/Raw/Response/Ground_mammals.csv")
str(grnd_mmls) # community matrix
nrow(grnd_mmls) # 60
grnd_mmls[grnd_mmls$Plot == c("PR28"), "Plot"] <- "OG28"
grnd_mmls <- grnd_mmls %>% filter(Plot %in% bats$Plot)
zeros_gm <- data.frame(
  Plot = setdiff(bats$Plot, grnd_mmls$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, grnd_mmls$Plot)),
         ncol  = ncol(grnd_mmls) - 1,        
         dimnames = list(NULL, names(grnd_mmls)[-1]))
)
grnd_mmls <- bind_rows(grnd_mmls, zeros_gm)

ll_art <- read.csv(file = "Data/Raw/Response/Leaf-litter_arthropods.csv")
str(ll_art) # community matrix
nrow(ll_art) # 30 - real nplot
ll_art[ll_art$Plot == c("OG28"), "Plot"]

moths <- read.csv2(file = "Data/Raw/Response/Moths.csv")
str(moths) # data frame wide
moths_df <- moths

moths <- moths_df %>%
  filter(!str_detect(Species, regex("NN|NIC", ignore_case = TRUE))) %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  mutate(Plot = str_trim(Plot)) %>% # there is one "PR26 "
  group_by(Plot, Species) %>%
  summarise(abundance = n(), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0) 
str(moths)
nrow(moths) # 61 
moths[moths$Plot == c("PR28"), "Plot"] <- "OG28"
zeros_moths <- data.frame(
  Plot = setdiff(bats$Plot, moths$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, moths$Plot)),
         ncol  = ncol(moths) - 1,        
         dimnames = list(NULL, names(moths)[-1])),
  check.names = FALSE
)
moths <- bind_rows(moths, zeros_moths)


noc_insc <- read.csv(file = "Data/Raw/Response/Nocturnal_insects.csv")
str(noc_insc) # community matrix
nrow(noc_insc) # 66
noc_insc[noc_insc$Plot == c("PR28"), "Plot"] <- "OG28"
noc_insc <- noc_insc %>% filter(Plot %in% bats$Plot) # 59 - three sampled plots are missing
zeros_ni <- data.frame(
  Plot = setdiff(bats$Plot, noc_insc$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, noc_insc$Plot)),
         ncol  = ncol(noc_insc) - 1,        
         dimnames = list(NULL, names(noc_insc)[-1]))
)
noc_insc <- bind_rows(noc_insc, zeros_ni)

sdlngs <- read.csv(file = "Data/Raw/Response/processed_PREX_Seedlings_with_miss_plots.csv")
str(sdlngs) # data frame wide
sdlngs_df <- sdlngs

sdlngs <- sdlngs_df %>%
  mutate(Species = gsub(" ", "_", Species), Plot = Plot_ID) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0)
str(sdlngs)
nrow(sdlngs) # 32 - true nplot
sdlngs[sdlngs$Plot == c("PR28"), "Plot"]

trmt <- read.csv2(file = "Data/Raw/Response/raw_ants_termites.csv") %>% filter(Taxon == "Termite")
str(trmt) # data frame wide
trmt_df <- trmt

trmt <- trmt_df %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = sum(Individuals), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0)
str(trmt)
nrow(trmt) # 29 

zeros_trmt <- data.frame(
  Plot = setdiff(bats$Plot, trmt$Plot),
  matrix(0,
         nrow  = length(setdiff(bats$Plot, trmt$Plot)),
         ncol  = ncol(trmt) - 1,        
         dimnames = list(NULL, names(trmt)[-1]))
)
trmt <- bind_rows(trmt, zeros_trmt)

# Estimating abundance and diversity

# Richness will be estimated both raw and standardizing with minimum sample size = 5

comm_list <- list(
  ants     = as.data.frame(ants),
  bats     = bats,
  bees     = as.data.frame(bees),
  dbtl     = dbtl,
  sbtl     = as.data.frame(sbtl),
  frogs    = frogs,
  f_birds  = frug_birds,
  g_birds  = grnd_birds,
  g_mmls   = grnd_mmls,
  ll_art   = ll_art,
  moths    = as.data.frame(moths),
  noc_insc = noc_insc,
  sdlngs   = as.data.frame(sdlngs),
  trmt     = as.data.frame(trmt)
)

lapply(comm_list, function(cm) {
  if ("Plot" %in% names(cm)) cm <- cm[, names(cm) != "Plot"]
  abund <- rowSums(cm)
  data.frame(
    n_plots       = length(abund),
    below_5       = sum(abund < 5),
    below_10      = sum(abund < 10),
    below_20      = sum(abund < 20),
    min_abund     = min(abund),
    median_abund  = median(abund)
  )
}) |> dplyr::bind_rows(.id = "taxgroup")

lapply(comm_list, function(cm) {
  if ("Plot" %in% names(cm)) cm <- cm[, names(cm) != "Plot"]
  abund <- rowSums(cm)
  nonzero <- abund[abund > 0]
  data.frame(
    n_plots      = length(abund),
    min_abund    = min(abund),
    median_abund = median(abund),
    q10_nonzero  = quantile(nonzero, 0.10),
    q20_nonzero  = quantile(nonzero, 0.20),
    q25_nonzero  = quantile(nonzero, 0.25)
  )
}) |> dplyr::bind_rows(.id = "taxgroup")

lapply(comm_list, function(cm) {
  if ("Plot" %in% names(cm)) cm <- cm[, names(cm) != "Plot"]
  abund <- rowSums(cm)
  nonzero <- abund[abund > 0]
  data.frame(
    n_plots      = length(abund),
    min_abund    = min(abund),
    median_abund = median(abund),
    q10_nonzero  = quantile(nonzero, 0.10),
    raref_n      = max(quantile(nonzero, 0.10), 5)
  )
}) |> dplyr::bind_rows(.id = "taxgroup")

div_list <- lapply(comm_list, boot_rarefy, nboot = 999)
str(div_list)

# Save data

# saveRDS(div_list, file = "Data/Processed/resp_data.RDS")
