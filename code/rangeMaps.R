library(data.table)
library(tidyverse)
library(sf)

# Load the taxa 
taxa <- fread('/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/matchedTaxa_WFO_WCVP.csv') %>% 
  arrange(species.cor) %>% 
  select(species.cor, taxon_name, scientificName.WFO, scientificName.WCVP)

# Combine the IUCN range maps
IUCN <- rbind(
  st_read('/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/rawData/rangeMaps/IUCN/PLANTS_PART1.shp'),
  st_read('/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/rawData/rangeMaps/IUCN/PLANTS_PART2.shp')) %>% 
  mutate(id_no = sprintf("%020d", as.integer(id_no)))
st_write(IUCN, "data/rawData/rangeMaps/IUCN_Plants.shp", delete_dsn = TRUE)


# Combine the USGS range maps
Little_database <- fread('/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/rawData/rangeMaps/USA/wpetry-USTreeAtlas-4999258/Little_datatable.csv') %>% 
  rename(SHP = `SHP/*`)
Little_dir <- "/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/rawData/rangeMaps/USA/wpetry-USTreeAtlas-4999258/shp"
Little_shps <- file.path(Little_dir, Little_database$SHP, paste0(Little_database$SHP, ".shp"))
read_and_select <- function(path) {
  sf_obj <- st_read(path) 
  st_crs(sf_obj) <- st_crs("+init=epsg:4267")
  sf_obj_selected <- sf_obj %>% select(CODE, geometry)
  sf_obj_transformed <- st_transform(sf_obj_selected, crs = st_crs("+init=epsg:4326"))
  file_name = sub("\\.shp$", "", basename(path))
  info <- Little_database %>% filter(SHP == file_name)
  sf_obj_mutated <- sf_obj_transformed %>% 
    mutate(Latin_Name = info$`Latin Name`,
           File_Name = file_name,
           Common_Name = info$`Common Name`,
           Reference = info$`Reference`,
           Reference = info$`Reference`,
    )
  return(sf_obj_mutated)
}
USGS <- do.call(rbind, lapply(Little_shps, read_and_select))
st_write(USGS, "data/rawData/rangeMaps/USGS.shp", delete_dsn = TRUE)


# Combine the JRC range maps
JRC_dir <- "/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/rawData/rangeMaps/Europe/chorological_maps_dataset"
JRC_shps <- list.files(JRC_dir, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
JRC_shps <- JRC_shps[!grepl("_syn_|_clip", JRC_shps)]
read_and_select <- function(path, columns) {
  sf_obj <- st_read(path)
  missing_columns <- setdiff(columns, colnames(sf_obj))
  for (col in missing_columns) {
    sf_obj[[col]] <- NA
  }
  sp <- basename(dirname(dirname(path)))
  ssp <- str_replace(basename(path), "(_pnt|_plg)\\.shp$", "")
  ssp <- str_replace_all(ssp, "_", " ")
  sf_obj_mutated <- sf_obj %>% 
    mutate(speciesOriginal = sp,
           species = ssp)
  return(sf_obj_mutated)
}
JRC <- do.call(rbind, lapply(JRC_shps, read_and_select, columns = unique(unlist(lapply(lapply(JRC_shps, st_read), colnames)))))
JRC_points <- JRC %>% filter(st_geometry_type(.) == "POINT")
JRC_polygons <- JRC %>% filter(st_geometry_type(.) == "POLYGON")
st_write(JRC_points, "data/rawData/rangeMaps/JRC_points.shp", delete_dsn = TRUE)
st_write(JRC_polygons, "data/rawData/rangeMaps/JRC_polygons.shp", delete_dsn = TRUE)

