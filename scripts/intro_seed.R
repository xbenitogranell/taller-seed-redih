## Taller online base de datos ecológica de diatomeas de Iberoamérica
## December 1st, 2026
## Xavier Benito
## contact: xavier.benito@irta.cat
## https://xbenitogranell.github.io/ 

#------------------------------------------------------------------------------------------------------------------
# This document contains a simple workflow to query and extract data from the Iberoamerican Diatom Database (SeeD)
#------------------------------------------------------------------------------------------------------------------

# Clean workspace first
rm(list = ls())

# Directories (relative paths, respecting architecture of the repository)
scriptpath <- dirname(rstudioapi::getSourceEditorContext()$path) # path of current script file
path_repo_root <- dirname(scriptpath) # path to the cloned repo

# Declare a resultpath where to store any output created
resultpath <- file.path(path_repo_root, "outputs")

# Create the folder "outputs" if it's not found/created
if (!dir.exists(resultpath)){
  dir.create(resultpath)
} else {
  print("resultpath already exists!")
}

# The library pacman loads the necessary packages if they are installed in your R environment. Else pacman() will install and load them
#install.packages("pacman") #install the library
pacman::p_load(readxl, DBI, duckdb, tidyverse, tibble, sf, mapview, geodata, terra, egg, mgcv, gratia)

# source the necessary functions to work with the db
source('scripts/seed_tools.R')

# name the output db and load it into your R environment
# the resulting "db" object does not contain the data. It is indeed a route to the database stored in the internal memory
SEED_XLSX <- "input/seed-database.xlsx"
db <- load_seed_database(SEED_XLSX)
db

# always use that "db" first to extract the data in each function.
# For instance:
south_america <- get_data_by_coordinates(
  db, #db element
  longitude_min = -85, #specific arguments of the function
  longitude_max = -30, #specific arguments of the function
  latitude_min = -25, #specific arguments of the function
  latitude_max = 15 #specific arguments of the function
)

# Let´s inspect the resulting output
names(south_america)

# All SeeD functions return the same type of output: an R list
south_america$metadata #information about the sites and records
south_america$diatoms[2] #this return the second record in the list containing the actual diatom data (abundance or P/A)
south_america$taxonomy # diatom taxon names with out "proposed" harmonization

#-------------------------------------------------------------------------------
# Metadata-based selection
#-------------------------------------------------------------------------------

# This function extract all the metadata from the sites included in the db
seed_meta <- get_seed_metadata(db)
head(seed_meta)

# We can create an spatial object taking the geographical coordinates
seed_meta_for_spatial <- seed_meta %>%
  filter(!is.na(latitude)) #first we filter out for sites without coordinates

# We create a spatial object
seed_map  <- sf::st_as_sf(seed_meta_for_spatial, 
                        coords = c("longitude", "latitude"),
                        crs = "+proj=longlat +datum=WGS84")

# quick view of spatial distribution of sites
mapview(seed_map)

# The main data extraction function: get_data_by_metadata()
my_data <- get_data_by_metadata(db,country=c('Spain','Ecuador'), 
                                habitat=c("cryoconite_hole","salicornia"), 
                                exact=FALSE, #character matching allows for some flexibility (fuzzy matching)
                                include_envir=TRUE) #if environmental variables are present, merge data to the diatom table

# inspect the output
length(my_data$diatoms) #this tell us that there are 63 diatom records: 63 tables, one for each record_id.

# Another interesting function is merge_records() which aggregates all the diatom tables into one 
my_data_merged <- merge_records(my_data)
length(my_data_merged$diatoms) #compare the length of unmerged and merged diatom records

print(my_data_merged)

#-------------------------------------------------------------------------------
# Export the queried database to Excel
#-------------------------------------------------------------------------------

# If you are happy with your data query, you can export the output list into Excel
export_seed_to_xlsx(my_data_merged,
                    path = "outputs/my_data_merged_exported.xlsx")

#-------------------------------------------------------------------------------
# Rename diatom taxa using the harmonization table
#-------------------------------------------------------------------------------
# The SEED database stores taxa using the original names provided in the source datasets. 
# These names are preserved in the taxonomy table to ensure traceability and to avoid altering the original published data.
# However, users may wish to work with an standardized taxonomy. 
# The function rename_diatom_columns() replaces the column names in the diatoms object using one of the desired taxonomy columns from the taxonomy table.

my_data_merged_harm <- rename_diatom_columns(
  my_data_merged,
  taxonomy_col = "accepted_name")

# if multiple original taxa map the same new, harmonized name, their columns (i.e., abundances) are summed
# then we can compare if indeed different diatom taxa have been grouped by comparing the diatom names from the two lists 
length(names(my_data_merged$diatoms))
length(names(my_data_merged_harm$diatoms))

setdiff(names(my_data_merged_harm$diatoms), names(my_data_merged$diatoms)) 

# sometimes we are interested in performing genus-level analyses. The function rename_diatom_columns() can help:
my_data_merged_genus_harm <- rename_diatom_columns(
  my_data_merged,
  taxonomy_col = "accepted_genus") #here is where we specify to map original names to accepted genus

#-------------------------------------------------------------------------------
# Diatom-based selection
#-------------------------------------------------------------------------------

# One may want to select diatom records based on the presence of certain taxa
# Example: get all the records where "Navicula salinicola" is found
nav_sal <- get_data_by_taxa(
  db,
  accepted_name = "Navicula salinicola",
  include_zeros = FALSE, #all samples where the selected taxa have zeros are removed. If TRUE, samples without the taxa are kept. 
  include_envir = TRUE,
  exact = FALSE #allows for fuzzy matching
)

# merge records where Navicula salinicola is found
nav_sal_merged <- merge_records(nav_sal)

# inspect resulting list
unique(nav_sal_merged$metadata$habitat)

# calculate the frequency of samples per site where the taxa is found
nav_sal_sites <- nav_sal_merged$metadata %>% 
  left_join(nav_sal_merged$diatoms, by=c('site_id', 'record_id')) %>% 
  group_by(site_id, latitude, longitude) %>%
  summarise(freq=n()) %>% 
  arrange(desc(freq))

# transform the table into a spatial object
nav_sal_sites_plt  <- sf::st_as_sf(nav_sal_sites, 
                          coords = c("longitude", "latitude"),
                          crs = "+proj=longlat +datum=WGS84")

# quickly plot the distribution
mapview(nav_sal_sites_plt)

## A very similar useful function is get_distribution(): instead of returning the usual SeeD list (metadata, diatoms, taxonomy), it returns a much simpler tibble with only two columns: latitude and longitude
# Each row corresponds to one unique pair of coordinates where the selected taxon was found.
# Run the function for looking where the same species (Navicula salinicola) is found in the db
nav_sal_distr <- get_distribution(
  db,
  original_name = "Navicula salinicola",
  exact = FALSE,
  include_paleo = TRUE
)

# now create an static map using the ggplot2() package
world_map <- ggplot2::map_data("world")
ggplot() +
  geom_polygon(
    data = world_map,
    aes(x = long, y = lat, group = group),
    fill = "grey92",
    colour = "grey70",
    linewidth = 0.2
  ) +
  geom_point(
    data = nav_sal_distr,
    aes(x = long, y = lat),
    colour = "#007C91",
    alpha = 0.9
  ) +
  theme_article()

## another example
# Extract all diatom records where there are taxonomic uncertainties 
records_with_taxonomic_uncertainties <- merge_records(get_data_by_taxa(db, accepted_name=c(" aff. ", " cf. ", ' spp. '), exact=FALSE, include_envir=FALSE))

# Distinct sites only, so repeated records do not overlay when mapping the taxa
sites_plt <- records_with_taxonomic_uncertainties$metadata %>% 
  left_join(records_with_taxonomic_uncertainties$diatoms, by=c('site_id', 'record_id')) %>% 
  group_by(site_id, latitude, longitude) %>%
  summarise(n_taxa=n()) %>% 
  arrange(desc(n_taxa)) %>%
  filter(!is.na(latitude))

ggplot() +
  geom_polygon(
    data = world_map,
    aes(x = long, y = lat, group = group),
    fill = "grey92",
    colour = "grey70",
    linewidth = 0.2
  ) +
  coord_cartesian(xlim = c(-120, 5), ylim = c(-56, 45), expand = FALSE) +
  geom_point(
    data = sites_plt,
    aes(x = longitude, y = latitude),
    colour = "forestgreen",
    alpha = 0.9
  ) +
  theme_article()

#-------------------------------------------------------------------------------
# Fit a regression to model diatom responses to a particular environmental gradient
#-------------------------------------------------------------------------------

# Extract diatom records where the accepted genera Eunotia is found
eun <- get_data_by_taxa(
  db,
  accepted_genus = "Eunotia",
  include_zeros = FALSE, #samples where the selected taxa have zeros are removed. If TRUE, samples without the taxa are kept. 
  include_envir = TRUE,
  exact = TRUE # we don't want a fuzzy matching
)

# Merge records. We create a different output list to allow traceability of records
eun_merged <- merge_records(eun)

# Harmonize counts
eun_genus_harm <- rename_diatom_columns(
  eun_merged,
  taxonomy_col = "accepted_genus") #here is where we specify to map original names to accepted genus

# Inspect the data_type where the taxon is found:
unique(eun_merged$metadata$data_type)

# We want to model counts so we filter data_type by counts and then join with the diatom samples table to obtain metadata
eunotia_counts <- eun_genus_harm$metadata %>%
  dplyr::filter(data_type=="count") %>%
  left_join(eun_genus_harm$diatoms, by=c('site_id', 'record_id')) 

# Here we calculate the total counts for each sample where Eunotia occurs, select variables of interest, and drop samples without pH values as the variable to model the species response
eunotia_ph <- eunotia_counts %>%
  group_by(site_id, sample_id) %>%
  mutate(total_count = sum(c_across(Eunotia:Veigaludwigia))) %>% 
  dplyr::select(site_id,site_name,country,substrate,habitat,total_count,'pH','Eunotia') %>%
  dplyr::filter(!is.na(pH))

# What are the different country and habitats?
unique(eunotia_ph$country)
unique(eunotia_ph$habitat)

# how many samples and sites include the dataset?
nrow(eunotia_ph)
length(unique(eunotia_ph$site_id))

# Can we explore in what habitat type Eunotia is more abundant in our dataset?
ggplot(eunotia_ph, aes(x = habitat, y = Eunotia, colour=country)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 16) +
  geom_jitter(width = 0.1, alpha = 0.3) + # Adds raw data points so you can see the sample size
  labs(
    title = "Abundance of Eunotia across different habitats",
    x = "Habitat Type",
    y = "Eunotia counts"
  ) +
  theme_article() +
  theme(axis.text = element_text(size = 13),
        legend.text = element_text(size = 12),
        legend.position = "bottom")
# there exists a strong signal of the country
ggsave("outputs/eunotia_habitats.png",last_plot(), bg="white", width = 10, height = 8)

# Model abundance of Eunotia against pH. Here we apply a Generalized Additive Model for the probability of occurence of Eunotia as a smooth function of water pH
gam_ph <- gam(cbind(Eunotia, total_count - Eunotia) ~ s(pH, k = 7),
  data = eunotia_ph,
  family = quasibinomial(),
  method = "REML")

# we can check the model diagnostics with the gratia's appraise function
appraise(gam_ph)

# However, these are on the link scale, here the logit scale. To visualise the fitted repsonse curve we need to transform back to the response scale, which we do using `conditional_values()`
plot_predictions(
  m_ph, 
  condition = "pH", 
  type = "response") +
  theme_article() +
  labs(
    title = "Eunotia abundance against pH",
    x = "pH",
    y = "Eunotia response scale"
  ) +
  theme(axis.text = element_text(size = 13))

ggsave("outputs/eunotia_ph_gam.png",last_plot(), bg="white", width = 10, height = 8)
