# load the necessary packages
pacman::p_load(readxl, DBI, duckdb, tidyverse, tibble, sf, mapview, geodata, terra, egg, mgcv, gratia)

# source the necessary functions to work with the db
source('scripts/seed_tools.R')

# name the output db and load it into your R environment
# the resulting "db" object does not contain the data. It is indeed a route to the database stored in the internal memory
SEED_XLSX <- "input/seed-database.xlsx"
db <- load_seed_database(SEED_XLSX)

## 1. Extract all sites where Pinnularia taxa are found, including environmental data
# search by genus name
pinnularia <- get_data_by_taxa(
  db,
  accepted_genus = "Pinnularia",
  include_envir = TRUE,
  include_zeros = FALSE)

# Inspect the output list
pinnularia$metadata
pinnularia$diatoms
pinnularia$taxonomy

# You can inspect how many records and sites contain Pinnularia:
n_distinct(pinnularia$metadata$site_id)
n_distinct(pinnularia$metadata$record_id)

## 2. Merge all records
pinnularia_merged <- merge_records(pinnularia)
diatoms <- pinnularia_merged$diatoms
metadata <- pinnularia_merged$metadata

# alternatively, you can obtain the merged records of Pinnularia in one go:
pinnularia_merged <- merge_records(get_data_by_taxa(db, accepted_genus = "Pinnularia",include_envir = TRUE))

# have a look at the resulting output list:
head(pinnularia_merged$diatoms)

# 3. Plot spatial distribution and look for patterns
# Get coordinates of Pinnularia occurrences
dist <- get_distribution(
  db,
  accepted_genus = "Pinnularia",
  include_paleo = FALSE)

# plot the spatial distribution
world <- map_data("world")
ggplot() +
  geom_polygon(
    data = world,
    aes(long, lat, group = group),
    fill = "grey90",
    colour = "grey60"
  ) +
  geom_point(
    data = dist,
    aes(long, lat),
    colour = "red",
    size = 2
  ) +
  coord_quickmap() +
  theme_bw()

# Where habitat and country cluster in Pinnularia occurrences?
table(pinnularia_merged$metadata$habitat)
table(pinnularia_merged$metadata$country)

# and perhaps examine pH if available:
grep("ph", names(pinnularia_merged$diatoms), ignore.case = TRUE, value = TRUE)

## 4. Habitat type with the highest occurrence of Pinnularia
pinnularia_merged$metadata %>%
  distinct(site_id, habitat) %>%
  count(habitat, sort = TRUE)

# Most frequent habitat:
pinnularia_merged$metadata %>%
  distinct(site_id, habitat) %>%
  count(habitat, sort = TRUE) 

# Most frequent sample type:
pinnularia_merged$metadata %>%
  distinct(site_id, sampletype) %>%
  count(sampletype, sort = TRUE)

## 5. How many different determined Pinnularia species exist in the db?
pinnularia_spp <- get_data_by_taxa(
  db,
  accepted_genus = "Pinnularia")$taxonomy %>%
  dplyr::filter(
    grepl("^Pinnularia\\s+[a-z-]+$", accepted_name)) %>% # filter out spp names with uncertain taxonomic qualifiers
  dplyr::distinct(accepted_name) %>%
  dplyr::arrange(accepted_name) %>%
  pull(accepted_name)

