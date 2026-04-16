############################
## Response data cleaning ##
############################

# Get the abundance/biomass and diversity of the different taxa

# Raw data:

ants <- read.csv(file = "Data/Raw/Response/Ants.csv")
str(ants) # community matrix

bats <- read.csv(file = "Data/Raw/Response/Bats.csv")
str(bats) # community matrix

bact_10 <- read.csv(file = "Data/Raw/Response/Bacteria_10_cm_depth.csv")
str(bact_10) # community matrix

bact_50 <- read.csv(file = "Data/Raw/Response/Bacteria_50_cm_depth.csv")
str(bact_50) # community matrix

bact <- bind_rows(bact_10, bact_50) %>%
  group_by(Plot) %>%
  summarise(across(everything(), ~ sum(.x, na.rm = TRUE)))
str(bact)

bees <- read.csv2(file = "Data/Raw/Response/Bees.csv")
str(bees) # data frame wide
bees_df <- bees

bees <- bees_df %>%
  filter(!str_detect(Species, regex("NN|NIC", ignore_case = TRUE))) %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = n(), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0) 
str(bees)

dbtl <- read.csv(file = "Data/Raw/Response/Dung_beetles.csv")
str(dbtl) # community matrix

sbtl <- read.csv(file = "Data/Raw/Response/Saproxylic_beetles.csv")
str(sbtl)

frogs <- read.csv(file = "Data/Raw/Response/Frogs.csv")
str(frogs) # community matrix

frug_birds <- read.csv(file = "Data/Raw/Response/Frugivorous_birds.csv") # frugivorous birds from canopy and midstory - binoculars
str(frug_birds)

grnd_birds <- read.csv(file = "Data/Raw/Response/Ground_birds.csv") # frugivorous birds from the ground - camera traps
str(grnd_birds)  

grnd_mmls <- read.csv(file = "Data/Raw/Response/Ground_mammals.csv")
str(grnd_mmls) # community matrix

ll_art <- read.csv(file = "Data/Raw/Response/Leaf-litter_arthropods.csv")
str(ll_art) # community matrix

moths <- read.csv2(file = "Data/Raw/Response/Moths.csv")
str(moths) # data frame wide
moths_df <- moths

moths <- moths_df %>%
  filter(!str_detect(Species, regex("NN|NIC", ignore_case = TRUE))) %>%
  mutate(Species = gsub(" ", "_", Species)) %>%
  group_by(Plot, Species) %>%
  summarise(abundance = n(), .groups = "drop") %>%
  pivot_wider(names_from = Species, values_from = abundance, values_fill = 0) 
str(moths)

noc_insc <- read.csv(file = "Data/Raw/Response/Nocturnal_insects.csv")
str(noc_insc) # community matrix

# Estimating abundance and diversity

# Diversity will be standardized using a sample-size-based rarefaction so that
# possible abundance effects on diversity are not counfounded with sample-size effects

## Converting community matrices to iNEXT input format:

comm_list <- list(
  ants     = ants,
  bats     = bats,
  bact     = as.data.frame(bact),
  bees     = as.data.frame(bees),
  dbtl     = dbtl,
  sbtl     = sbtl,
  frogs    = frogs,
  g_birds  = grnd_birds,
  g_mmls   = grnd_mmls,
  ll_art   = ll_art,
  moths    = as.data.frame(moths),
  noc_insc = noc_insc
)

inext_lists <- lapply(comm_list, comm_to_inext)

lapply(inext_lists, function(taxgroup) {
  names(which(sapply(taxgroup, length) == 1))
})

sapply(inext_lists, function(x) min(sapply(x, sum)))

## Getting sample-size-based rarefaction

div_estimates <- lapply(inext_lists, function(x) {
  estimateD(x, q = 0, datatype = "abundance", base = "size", level = NULL)
})


