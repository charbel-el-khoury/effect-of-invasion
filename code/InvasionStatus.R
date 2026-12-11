# Install and load packages
# options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages("rWCVPdata",repos = c("https://matildabrown.github.io/drat","https://cloud.r-project.org"), quiet = T)
# install.packages("WorldFlora", quiet = T)
# install.packages("fuzzyjoin")
# install.packages("doSNOW")
# install.packages("rgbif", quiet = T)
# install.packages("countrycode", quiet = T)
devtools::install_github("speckerf/treemendous")
library(rWCVPdata, quietly = T)
# library(rgbif, quietly = T)
# library(countrycode, quietly = T)
# library(parallel, quietly = T)
# library(doParallel, quietly = T)
# library(rlang)
# library(stringr, quietly = T)
# install.packages("tidyverse", quiet = T)
# install.packages("data.table", quiet = T)
install.packages("arrow", repos = "https://cloud.r-project.org")
library('tidyverse', quietly = T)
library('data.table', quietly = T)
library(arrow)
library(treemendous)



#! /usr/bin/Rscript
rm(list=ls())
# setwd('/Users/Thomas/Projects/InvasiveSpeciesInfluence')
setwd("/Users/macstudio/Documents/charbel/WSL/invasion_changes/")

# !! Define python path
python_exe = '/Users/macstudio/Documents/charbel/WSL/invasion_changes/.venv/bin/python'

# load in data with --flags etc. 
dataPath <- 'data/TreeData_Inv.Rdata'
spCol <- 'species.cor'
plotIdCol <- 'tmt.plot.id'
latitudeCol <- 'latitude'
longitudeCol <- 'longitude'

# Create data holding directory
dir.create('data', showWarnings = F)



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### FUNCTIONS

# Define a function to rename data in a .Rdata file 
loadRData <- function(fileName){
  load(fileName)
  get(ls()[ls() != "fileName"])
}

# Loop over the TDWG regions and combine the GRIIS files 
combineDataFromGRIIS <- function(cc){
  filePaths <- GRIIS.keys %>% filter(countryCode == cc) %>% mutate(path = paste0(dest_dir,'/',str_extract(link, "(?<=archive\\.do\\?r=).*"))) %>% select(path)
  GRIIS.distribution <- rbindlist(lapply(paste0(filePaths$path,'/distribution.txt'), fread))
  GRIIS.taxon <- rbindlist(lapply(paste0(filePaths$path,'/taxon.txt'), fread))
  GRIIS.profile <- rbindlist(lapply(paste0(filePaths$path,'/speciesprofile.txt'), fread))
  GRIIS.data <- left_join(
    left_join(
      GRIIS.distribution,
      GRIIS.taxon,
      by = c('id' = 'taxonID')
    ),
    GRIIS.profile,
    by = 'id') %>%
    filter(kingdom == 'Plantae') %>% 
    select(-id.y) %>% 
    mutate(countryCode = cc) %>% 
    mutate_all(as.character)
  return(GRIIS.data)
}

# Function that gets the url links to the GRIIS checklists 
getLinks <- function(key){
  link <- rgbif::datasets(type = 'metadata', uuid = key)$data$endpoints %>% filter(type == 'DWC_ARCHIVE') %>% select(url)
  return(link)
}

# Function to download GRIIS checklists 
downloadGriisChecklists = function(GRIIS.keys, dest_dir){
  if(!dir.exists(dest_dir)){dir.create(dest_dir)}
  for (url in unique(GRIIS.keys$link)){
    fileName <- str_extract(url, "(?<=archive\\.do\\?r=).*")
    download.file(url, destfile = paste0(dest_dir,'/',fileName,'.zip'), mode = "wb")
    unzip(paste0(dest_dir,'/',fileName,'.zip'), exdir = paste0(dest_dir,'/',fileName))
    file.remove(paste0(dest_dir,'/',fileName,'.zip'))
  }
}



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### LOAD DATA AND GET UNIQUE COORDINATES 

# Load the data 
if (tools::file_ext(dataPath) == 'csv'){data <- fread(dataPath)}
if (tools::file_ext(dataPath) == 'Rdata'){data <- loadRData(dataPath)}
if (tools::file_ext(dataPath) == 'RDS'){data <- readRDS(dataPath)}

# Get the unique species names and remove observations containing only Genus information
allSpecies <- data %>% select(eval(spCol)) %>% distinct()
onlyGenus <- allSpecies %>% filter(str_detect(!!sym(spCol), " spec\\b"))
print(paste(nrow(onlyGenus),'taxa cannot be matched because there is only Genius information.'))
uniqueSpecies <- allSpecies %>% filter(!(allSpecies[,1] %in% onlyGenus[,1]))

# Get the unique plot coordinates 
uniqueCoords <- data %>% distinct(get(eval(plotIdCol)), get(eval(latitudeCol)), get(eval(longitudeCol)), .keep_all = TRUE) %>% 
  select(eval(plotIdCol), eval(latitudeCol), eval(longitudeCol)) %>% 
  filter(!is.na(get(eval(latitudeCol)))) %>% 
  filter(!is.na(get(eval(longitudeCol)))) %>% 
  filter(!is.na(get(eval(plotIdCol)))) %>% 
  mutate(geo_long = get(eval(longitudeCol))) %>% 
  mutate(geo_lat = get(eval(latitudeCol))) %>% 
  mutate(uid = row_number()) %>% 
  rename_with(~ gsub(".", "_", .x, fixed = TRUE))
print(paste(nrow(uniqueCoords),'unique coordinates were found.'))
fwrite(uniqueCoords, paste0(dirname(dataPath),'/uniqueCoords.csv'))



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### STANDARDIZE SPECIES NAMES

### Treemendous
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Check the species names against multiple backbones 
split_names <- strsplit(uniqueSpecies[[spCol]], " ")
species <- tibble(
  Genus = sapply(split_names, `[`, 1),
  Species = sapply(split_names, function(x) paste(x[-1], collapse = " "))) %>% 
  distinct()
speciesMatched <- species %>% 
  matching() %>% 
  resolve_synonyms()
# Investigate matching
speciesMatched %>% highlight_flags()

# Translate into all the different backbones 
translateNames <- function(tibbleToTranslate, backbone){
  scientificName_col <- sym(paste0("scientificName.", backbone))
  df <- tibbleToTranslate %>% 
    matching(backbone) %>% 
    rename(Genus = Matched.Genus, Species = Matched.Species) %>% 
    mutate(!!scientificName_col := paste(Genus, Species)) %>% 
    select(Genus, Species, !!scientificName_col) %>% 
    distinct()
  return(df)
}
sciName.BGCI <- translateNames(species, 'BGCI')
sciName.WFO <- translateNames(species, 'WFO')
sciName.WCVP <- translateNames(species, 'WCVP')
sciName.GBIF <- translateNames(species, 'GBIF')

# Combine all the names to a master file
matchedTaxa = speciesMatched %>% 
  mutate(species.cor = paste(Orig.Genus, Orig.Species)) %>% 
  mutate(speciesAccepted = paste(Accepted.Genus, Accepted.Species)) %>% 
  left_join(., sciName.BGCI, by = c("Orig.Genus" = "Genus", "Orig.Species" = "Species")) %>% 
  left_join(., sciName.WFO, by = c("Orig.Genus" = "Genus", "Orig.Species" = "Species")) %>% 
  left_join(., sciName.WCVP, by = c("Orig.Genus" = "Genus", "Orig.Species" = "Species")) %>% 
  left_join(., sciName.GBIF, by = c("Orig.Genus" = "Genus", "Orig.Species" = "Species")) %>% 
  select(species.cor, speciesAccepted, scientificName.BGCI, scientificName.WFO, scientificName.WCVP, scientificName.GBIF, everything())

# Separate the impossible matches
impossibleMatches <- matchedTaxa %>% filter(is.na(Accepted.Backbone))
NAMES <- matchedTaxa %>% filter(!is.na(Accepted.Backbone))

fwrite(impossibleMatches, paste0(dirname(dataPath),'/unmatchedTaxaNames.csv'))
fwrite(NAMES, paste0(dirname(dataPath),'/allTaxaNames.csv'))

# Add the uid to the data and then add the sampled data to the plot data and add the matched names 
data_wUID <- left_join(data, uniqueCoords %>% rename_with(~ gsub("_", ".", .x, fixed = TRUE)), by = c(eval(plotIdCol), eval(latitudeCol), eval(longitudeCol)))
NAMES <- fread(paste0(dirname(dataPath),'/allTaxaNames.csv'))
MASTER <- left_join(data_wUID, NAMES, by = eval(spCol)) %>% 
  select(uid, eval(plotIdCol), eval(latitudeCol), eval(longitudeCol), eval(spCol), speciesAccepted, scientificName.BGCI, scientificName.WFO, scientificName.WCVP, scientificName.GBIF) %>% 
  distinct()


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### SPATIALLY SAMPLE INVASION DATABASES

# Spatially sample databases (GADM country codes, GloNAF polygons and TDWG polygons)
if(!file.exists("data/Invasion_KeyTable.csv")){
  print('Spatially sampling the GloNAF, TDWG and GRIIS polygons.')
  system(paste(python_exe, 'code/sampleInvasionStatus.py Checklists'))
}

# Spatially sample range maps (IUCN, USGS and JRC polygons)
if(!file.exists("data/Invasion_SpeciesList.csv")){
  print('Spatially sampling the GloNAF, TDWG and GRIIS polygons.')
  system(paste(python_exe, 'code/sampleInvasionStatus.py RangeMaps'))
}



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### ASSIGN INVASION STATUS

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### RANGE MAPS 
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
NativeSpecies = fread('data/Invasion_SpeciesList.csv')

# Rename synonyms to the accepted names
get_accepted_species <- function(row) {
  if (all(is.na(row[-1]))) {
    return(row[1])
  } else {
    return(na.omit(row[-1])[1])
  }
}
NAMES_short <- NAMES %>%
  select(eval(spCol), speciesAccepted, scientificName.BGCI, scientificName.WFO, scientificName.WCVP, scientificName.GBIF)
NativeSpecies.allNames = names(NativeSpecies) %>%
  as.data.frame() %>% 
  rename('species' = '.') %>% 
  left_join(., NAMES_short %>% select(all_of(spCol), speciesAccepted) %>% rename(speciesAccepted.org = speciesAccepted), by = c('species' = eval(spCol))) %>% 
  left_join(., NAMES_short %>% select(scientificName.BGCI, speciesAccepted) %>% rename(speciesAccepted.BGCI = speciesAccepted), by = c('species' = 'scientificName.BGCI')) %>% 
  left_join(., NAMES_short %>% select(scientificName.WFO, speciesAccepted) %>% rename(speciesAccepted.WFO = speciesAccepted), by = c('species' = 'scientificName.WFO')) %>% 
  left_join(., NAMES_short %>% select(scientificName.WCVP, speciesAccepted) %>% rename(speciesAccepted.WCVP = speciesAccepted), by = c('species' = 'scientificName.WCVP')) %>% 
  left_join(., NAMES_short %>% select(scientificName.GBIF, speciesAccepted) %>% rename(speciesAccepted.GBIF = speciesAccepted), by = c('species' = 'scientificName.GBIF'))
NativeSpecies.newNames <- apply(NativeSpecies.allNames, 1, get_accepted_species)
names(NativeSpecies) <- NativeSpecies.newNames

# In case there are multiple columns of the same species due to duplicates, 
# add the values together 
duplicated_species <- names(NativeSpecies)[duplicated(names(NativeSpecies))]
for (col in unique(duplicated_species)) {
  col_indices <- which(names(NativeSpecies) == col)
  merged_col <- rowSums(NativeSpecies[, ..col_indices], na.rm = TRUE)
  merged_col[merged_col > 1] <- 1
  NativeSpecies[, (col) := merged_col]
  NativeSpecies[, (col_indices[-1]) := NULL]
}

# Add the native information from the range maps to the MASTER file 
MASTER <- NativeSpecies %>% 
  mutate_all(~ ifelse(is.na(.), 0, .)) %>% 
  select(names(NativeSpecies)[names(NativeSpecies) %in% NAMES$speciesAccepted], uid) %>% 
  gather(., key = "speciesAccepted", value = "native", -uid, na.rm = TRUE) %>% 
  merge(MASTER, ., by = c("uid", "speciesAccepted"), all.x = TRUE)


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### DATASETS
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #

# Define column names new, in case GEE changed them (GEE cannot handle "." in names)
keys_plotIdCol <- str_replace_all(plotIdCol,"\\.","_")
keys_latitudeCol <- str_replace_all(latitudeCol,"\\.","_")
keys_longitudeCol <- str_replace_all(longitudeCol,"\\.","_")
     
# Read sampled data 
keys = fread('data/Invasion_KeyTable.csv') %>% 
  arrange(uid) %>% 
  mutate(GloNAF_OBJIDsic = case_when(GloNAF_OBJIDsic == 0 ~ NA,
                                     TRUE ~ GloNAF_OBJIDsic)) %>% 
  rename(GLONAF.OBJIDsic = GloNAF_OBJIDsic) %>% 
  mutate(TDWG.LEVEL2 = case_when(TDWG_LEVEL2_COD == '' ~ NA,
                                     TRUE ~ TDWG_LEVEL2_COD)) %>% 
  mutate(TDWG.LEVEL3 = case_when(TDWG_LEVEL3_COD == '' ~ NA,
                                    TRUE ~ TDWG_LEVEL3_COD)) %>% 
  mutate(TDWG.LEVEL4 = case_when(TDWG_LEVEL4_COD == '' ~ NA,
                                 TRUE ~ TDWG_LEVEL4_COD)) %>% 
  mutate(GRIIS.CountryCode = case_when(griisCountryCode == '' ~ NA,
                                 TRUE ~ griisCountryCode)) %>% 
  select(uid, GLONAF.OBJIDsic, TDWG.LEVEL2, TDWG.LEVEL3, TDWG.LEVEL4, GRIIS.CountryCode)

# Print summary statistics 
n = sum(is.na(keys$GLONAF.OBJIDsic))
f = round(100 * (sum(is.na(keys$GLONAF.OBJIDsic)) / nrow(uniqueCoords)), 2)
print(paste0(n,' (',f,'%) plots could not be assigned to a GloNAF polygon.')) 
n = sum(is.na(keys$TDWG.LEVEL3))
f = round(100 * (sum(is.na(keys$TDWG.LEVEL3)) / nrow(uniqueCoords)), 2)
print(paste0(n,' (',f,'%) plots could not be assigned to a TDWG polygon.')) 
n = sum(is.na(keys$GRIIS.CountryCode))
f = round(100 * (sum(is.na(keys$GRIIS.CountryCode)) / nrow(uniqueCoords)), 2)
print(paste0(n,' (',f,'%) plots could not be assigned to a GRIIS polygon.')) 
n = nrow(keys %>% filter(is.na(GLONAF.OBJIDsic)) %>% filter(is.na(TDWG.LEVEL3)) %>% filter(is.na(TDWG.LEVEL4)) %>% filter(is.na(GRIIS.CountryCode)))
f = round(100 * (n / nrow(uniqueCoords)), 2)
print(paste0(n,' (',f,'%) plots could not be matched to neither GloNAF, KEW, nor GRIIS polygons.'))

# Add the uid to the data
data_wUID <- left_join(data, uniqueCoords %>% rename_with(~ gsub("_", ".", .x, fixed = TRUE)), by = c(eval(plotIdCol), eval(latitudeCol), eval(longitudeCol)))

# Add the sampled data to the plot data and add the matched names 
NAMES <- fread(paste0(dirname(dataPath),'/allTaxaNames.csv'))
MASTER <- left_join(MASTER, keys, by = 'uid') %>% 
  select(uid, eval(plotIdCol), eval(latitudeCol), eval(longitudeCol), eval(spCol), native, GLONAF.OBJIDsic, TDWG.LEVEL2, TDWG.LEVEL3, TDWG.LEVEL4, GRIIS.CountryCode, speciesAccepted, scientificName.BGCI, scientificName.WFO, scientificName.WCVP, scientificName.GBIF) %>% 
  distinct()

### GloNAF
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
GLONAF.data <- readRDS(file = url("https://github.com/thomaslauber/GloNAF/raw/main/GLONAF_taxa.rds"))
GLONAF.region <- readRDS(file = url("https://github.com/thomaslauber/GloNAF/raw/main/GLONAF_regions.rds"))
GLONAF <- left_join(GLONAF.data, GLONAF.region, by = 'region_id') %>% distinct(taxon_orig, tpl_input, standardized_name, region_id, status, OBJIDsic) %>% 
  rename(
    GLONAF.taxon_orig = taxon_orig,
    GLONAF.tpl_input = tpl_input,
    GLONAF.standardized_name = standardized_name,
    GLONAF.region_id = region_id,
    GLONAF.invasion_status = status,
    GLONAF.OBJIDsic = OBJIDsic
  )
# We filter based on the invasion status; 
# Naturalized = taxa has established self-sustaining populations in the wild
# Alien == it is not clear whether taxa are naturalized
# --> therefore, if one entry is both alien & naturalized, only keep naturalized as information
GLONAF.keys <- GLONAF %>% 
  group_by(GLONAF.standardized_name) %>% 
  arrange(GLONAF.invasion_status) %>% 
  distinct(GLONAF.standardized_name, GLONAF.region_id, GLONAF.OBJIDsic, .keep_all = T) %>%
  arrange(GLONAF.region_id) %>% 
  select(GLONAF.standardized_name, GLONAF.region_id, GLONAF.OBJIDsic, GLONAF.invasion_status)

# Add the invasion status from GloNAF to the data 
key.master.glonaf <- left_join(MASTER, GLONAF.keys, 
                                join_by(GLONAF.OBJIDsic, 
                                        'scientificName.WFO' == 'GLONAF.standardized_name')) %>% 
                      mutate(GLONAF.invasion_status = case_when(is.na(GLONAF.invasion_status) ~ 'native',
                                                                GLONAF.invasion_status == 'alien' ~ 'introduced',
                                                                TRUE ~ 'introduced'))

### KEW (POWO)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
KEW.data <- rWCVPdata::wcvp_names
KEW.region <- rWCVPdata::wcvp_distributions
KEW <- left_join(KEW.data, KEW.region, by = 'plant_name_id') %>% filter(taxon_status == 'Accepted')

# Add the invasion status from KEW to the data 
key.master.kew <- left_join(MASTER, KEW, 
                             join_by('TDWG.LEVEL3' == 'area_code_l3', 
                                    'scientificName.WCVP' == 'taxon_name')) %>% 
                    mutate(KEW.invasion_status = case_when(introduced == 0 ~ 'native',
                                                           introduced == 1 ~ 'introduced'))

### GRIIS
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Load the GRIIS loopkup file that contains the TDWG regions and the DOIs to the GRIIS datasets 
GRIIS.lookup <- read.csv(url("https://github.com/thomaslauber/geoGRIIS/raw/main/griis_regions_lookup.csv")) %>% 
  filter(countryCode != '')

# Check which regions can be matched
GRIIS.lookup_matched <- GRIIS.lookup %>% filter(countryCode %in% keys$GRIIS.CountryCode)

# Get the links to the datasets from GBIF
GRIIS.keys <- GRIIS.lookup_matched %>% mutate(link = unlist(unlist(lapply(GRIIS.lookup_matched$dataset_key, getLinks))))

# Download the files 
print('Downloading GRIIS checklists for the regions of interest.')
dest_dir <- "data/GRIIS"
downloadGriisChecklists(GRIIS.keys, dest_dir)

# Combine the GRIIS checklists 
print('Combining different GRIIS checklists.')
# Get all invasion statuses for the TDWG regions and
# create new invasion columns based on degreeOfEstablishment and isInvasive
GRIIS.data <- bind_rows(lapply(unique(GRIIS.keys$countryCode), combineDataFromGRIIS)) %>% 
  mutate(GRIIS.invasion_status = 'introduced') %>% 
  mutate(GRIIS.invasion_degree = case_when(degreeOfEstablishment == "invasive (category D2)" ~ 'invasive',
                                           degreeOfEstablishment == "widespread invasive (category E)" ~ 'invasive',
                                           isInvasive == "Invasive" ~ 'invasive',
                                           isInvasive == "invasive" ~ 'invasive',
                                           isInvasive == "Yes" ~ 'invasive',
                                           TRUE ~ NA_character_)) %>% 
  mutate(GRIIS.invasion_degree_num = case_when(GRIIS.invasion_degree == 'invasive' ~ 1,
                                               TRUE ~ 0)) %>% 
  arrange(desc(GRIIS.invasion_degree_num)) %>% 
  distinct(countryCode, scientificName, acceptedNameUsage, .keep_all = T) %>% 
  rename(scientificName.GRIIS = scientificName) %>% 
  arrange(scientificName.GRIIS)

# Check names against GBIF backbone
print('Checking GRIIS names against GBIF backbone. This can take a while...')
GRIIS.names.gbif <- GRIIS.data %>% distinct(scientificName.GRIIS) %>% rgbif::name_backbone_checklist() %>% 
  select(usageKey, acceptedUsageKey, scientificName, canonicalName, confidence, matchType, verbatim_name)
GRIIS.names <- left_join(GRIIS.data, 
              GRIIS.names.gbif, 
              by = c('scientificName.GRIIS' = 'verbatim_name'))

# Add the invasion status from GRIIS to the data 
key.master.griis <- left_join(
  MASTER, 
  GRIIS.names %>% filter(!is.na(usageKey)),
  join_by('GRIIS.CountryCode' == 'countryCode', 
          'scientificName.GBIF' == 'canonicalName')) %>% 
  mutate(usageKey.GBIF = usageKey)

### Combine the invasion datasets 
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
key.master <- plyr::join_all(list(
  key.master.glonaf,
  key.master.kew,
  key.master.griis), type='left') %>% 
  select(uid,
         tmt.plot.id,
         latitude,
         longitude,
         GLONAF.OBJIDsic,
         TDWG.LEVEL3,
         TDWG.LEVEL4,
         GRIIS.CountryCode,
         species.cor,
         scientificName.WFO,
         scientificName.WCVP,
         scientificName.GRIIS,
         scientificName.GBIF,
         usageKey.GBIF,
         confidence,
         matchType,
         native,
         GLONAF.invasion_status,
         KEW.invasion_status,
         GRIIS.invasion_status,
         GRIIS.invasion_degree,
         GRIIS.invasion_degree_num
  )

# Add the taxa data to the original dataset 
DATA <- left_join(data,key.master) %>%
  mutate(GLONAF.invasion_status = case_when(GLONAF.invasion_status == "native" ~ NA_character_,
                                            TRUE ~ GLONAF.invasion_status))
saveRDS(DATA, file = "data/TreeData_inclInvasionStatus.rds")



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
### GET THE REFERENCES FOR ALL DATASETS  
DOIs <- data.frame(
  title = c("The Global Naturalized Alien Flora (GloNAF) database",
            "The World Checklist of Vascular Plants, a continuously updated resource for exploring global plant diversity",
            "IUCN 2024. The IUCN Red List of Threatened Species. Version 2024-01. https://www.iucnredlist.org. Downloaded on 25 June", 
            "Caudullo, Giovanni; Welk, Erik; San-Miguel-Ayanz, Jesús (2024), “Chorological data for the main European woody species”, Mendeley Data, V18",
            "Will Petry, & Shawn Taylor. (2022). wpetry/USTreeAtlas: Initial release (v1.0). Zenodo"),
  doi = c("10.1002/ecy.2542",
          "10.1038/s41597-021-00997-6",
          "https://www.iucnredlist.org",
          "10.17632/hr5h2hcgg4.18",
          "10.5281/zenodo.7445016"))

# Citations from GBIF
DOIS.GRIIS <- GRIIS.keys %>% select(title, doi) %>% distinct()

# Combine the dataset citations 
DOIs <- rbind(DOIs, DOIS.GRIIS)

### R packages 
SI <- sessionInfo()
DOIS.rPckgs <- data.frame(
  title = c(#"rWCVP: a companion R package for the World Checklist of Vascular Plants",
            # "WorldFlora: An R package for exact and fuzzy matching of plant names against the World Flora Online taxonomic backbone data",
            "Treemendous: an R package for integrating taxonomic information across backbones",
            "R Python, and Ruby clients for GBIF species occurrence data"
            # "countrycode: An R package to convert country names and country codes"
            ),
  doi = c(#"10.1111/nph.18919",
          # "10.1002/aps3.11388",
          "10.7717/peerj.16896",
          "10.7287/peerj.preprints.3304v1"
          # "10.21105/joss.00848"
          ),
  version = c(#SI$otherPkgs[grep('rWCVPdata', SI$otherPkgs)]$rWCVPdata$Version,
              # SI$otherPkgs[grep('WorldFlora', SI$otherPkgs)]$WorldFlora$Version,
              SI$otherPkgs[grep('treemendous', SI$otherPkgs)]$treemendous$Version,
              SI$otherPkgs[grep('rgbif', SI$otherPkgs)]$rgbif$Version
              # SI$otherPkgs[grep('countrycode', SI$otherPkgs)]$countrycode$Version
              ))

### Combine all citations and export 
citations <- rbind(DOIs %>% mutate(version = ''), DOIS.rPckgs)
fwrite(citations, 'references.csv')



################################################################################
## community analysis. below is the aggregation to the community-level. saved at end. can skip to line 704
################################################################################
rm(list=ls(all=TRUE))
# setwd("~/Desktop/ETH_projects/Paper 5_InvasiveSpecies/Data")
dat_inv <- readRDS('data/TreeData_inclInvasionStatus.rds') ## total number of obs.= 6592045  
##add census information - needed to get forest age
# CensusData_Invasion <- read.csv("~/Desktop/ETH_projects/Paper 5_InvasiveSpecies/Data/CensusData_Invasion.csv")
# CensusData_Invasion <- subset(CensusData_Invasion, select = -X)
# CensusData_Invasion <- subset(CensusData_Invasion, select = -tmt.plot.id)

# length(unique(dat_inv$tmt.census.id[!dat_inv$tmt.census.id %in% CensusData_Invasion$tmt.census.id]))
# length(unique(dat_inv$tmt.plot.id[!dat_inv$tmt.plot.id %in% CensusData_Invasion$tmt.plot.id])) 
# length(unique(CensusData_Invasion$tmt.census.id[!CensusData_Invasion$tmt.census.id %in% dat_inv$tmt.census.id])) 
# length(unique(CensusData_Invasion$tmt.plot.id[!CensusData_Invasion$tmt.plot.id %in% dat_inv$tmt.plot.id])) 

#missing <- dat_inv[is.na(dat_inv$native),] ## unknown native dist. or missing expert range mao
#unique(missing$scientificName.WFO)

dat_inv$scientificName.WCVP <- as.factor(dat_inv$scientificName.WCVP)
levels <- levels(dat_inv$scientificName.WCVP) #
levels[length(levels) + 1] <- "None"
dat_inv$scientificName.WCVP <- factor(dat_inv$scientificName.WCVP, levels = levels)
dat_inv$scientificName.WCVP[is.na(dat_inv$scientificName.WCVP)] <- "None" # - indicates the species is not classified as a tree - based on WCVP
dat_inv <- subset(dat_inv,!scientificName.WCVP=="None") ##dropped to 6,344,347, the are not on the WCVP page and not considered a tree
# dat_inv <- merge(dat_inv, CensusData_Invasion, by = c("tmt.census.id"), all=FALSE);names(dat_inv) ## check - dropped to 6,344,347. this is due to stacking of the tree data. the last time interval is not included because it is the last census (i.e., there is not a t+1)

#### these comparisons deal with mismatches between KEW and glonaf
dat_inv$inv_stat <- "NA"
dat_inv$inv_stat[dat_inv$KEW.invasion_status=='native'] = 'native' ## alone =  5848458; summary(as.factor(dat_inv$inv_stat))## 5848458 native
dat_inv$inv_stat[dat_inv$native=='0'] = 'native'; summary(as.factor(dat_inv$inv_stat))## 5942939 native ## alone 539892 | with above 5942939 
dat_inv$inv_stat[dat_inv$GLONAF.invasion_status=='introduced'] = 'naturalized' # including this decreases the # of native species by 69850 observations. this makes sense based on the spatial resolution of the datasests  
dat_inv$inv_stat[dat_inv$GRIIS.invasion_status=='introduced'] = 'invasive';summary(as.factor(dat_inv$inv_stat)) ## double check with T3 if this is correct. new column
dat_inv$inv_stat[dat_inv$GRIIS.invasion_degree_num=='0'] = 'invasive';summary(as.factor(dat_inv$inv_stat))## 5848458 native


dat_inv$inv_stat[dat_inv$inv_stat=='NA'] = 'naturalized' ## based on the fact that KEW lists all native species, NA indicates its outside of its natural range but not considered invasive because it has not been obs. at the specific locaiton
dat_inv <- droplevels(dat_inv)
levels(as.factor(dat_inv$scientificName.WCVP)) ##584 
dat_inv_cleaned <- dat_inv
save(dat_inv_cleaned,file='data/dat_inv_cleaned.Rdata')
arrow::write_parquet(dat_inv_cleaned, "data/dat_inv_cleaned.parquet")

# ananymized data to share 
needed <- c(
  "species.cor", "tmt.plot.id", "latitude", "longitude",
  "country", "plot.area", "year", "interval", "tree.status2",
  "biomass", "biomass2", "biomass.ha", "biomass.ha2"
)

dat_inv_cleaned_to_share <- dat_inv_cleaned[, needed, drop = FALSE]
save(dat_inv_cleaned_to_share,file='data/to_share/dat_inv_cleaned.Rdata')
arrow::write_parquet(dat_inv_cleaned_to_share, "data/to_share/dat_inv_cleaned.parquet")


################################################################################
## aggregate stem level data for plot level (community-level) analyses.
## using dat_inv_cleaned dataset. can start script from here
################################################################################
rm(list=ls(all=TRUE)) 

load('data/dat_inv_cleaned.Rdata')
dat_inv <- dat_inv_cleaned
levels(as.factor(dat_inv$country))
plot <- levels(as.factor(dat_inv$tmt.plot.id)); length(plot) ##188176
sp <- levels(as.factor(dat_inv$scientificName.WCV)); length(sp) ##584
dat_inv$country[dat_inv$country=='US'] = "United States"
dat_inv <- droplevels(subset(subset(dat_inv, !interval=="0"))) 
summary(as.factor(dat_inv$interval))
dat_inv$tmt.plot.id <- as.factor(dat_inv$tmt.plot.id)
dat_inv$species.cor <- as.factor(dat_inv$scientificName.WCV) ## change name, based on WCV

str(dat_inv)
library(tidyverse)
sp_richness <-
  dat_inv %>%
  group_by(tmt.plot.id,year) %>%
  summarize(species.cor = n_distinct(species.cor),.groups = 'drop')

colnames(sp_richness)[colnames(sp_richness) == "species.cor"] <- "sp_richness"
dat <- merge(dat_inv, sp_richness, by = c('tmt.plot.id','year'))
dat$stems_total <- 1 ## create column for stem count. used to calc % non-native
dat$stems_invasive <- 0
dat$stems_invasive[dat$inv_stat=='invasive'] = 1
dat$stems_non_native  <- 0
dat$stems_non_native[dat$inv_stat=='invasive' | dat$inv_stat=='naturalized'] = 1
dat$stems_native[dat$inv_stat=='native'] = 1

colnames(dat)[colnames(dat) == "census.n"] <- "census"
dat$tree.status2 <- as.factor(dat$tree.status2)

dat$loss_mort <- dat$biomass ## loss at plot level
dat$loss_mort.ha <- dat$biomass.ha
dat <- within(dat,loss_mort[tree.status2=="0"] <- 0) ## total tree mortality is 1,098,696
dat <- within(dat,loss_mort.ha[tree.status2=="0"] <- 0) 

cols_remove <- c("biomass.ha","biomass.ha2","biomass","biomass2","stems_total","stems_invasive","stems_non_native",
           "stems_native","loss_mort.ha","loss_mort","tmt.plot.id","year","latitude", "longitude","interval",
           "sp_richness","country", "plot.area")
dat_1 <- dat[, (colnames(dat) %in% cols_remove)]; names(dat_1)
dat_1$plot.area[dat_1$country == "Germany"] <- 0 # germany has no plot.area data. fill with 0s to prevent dropping all germany data
# dat_1$stand.age[is.na(dat_1$stand.age)] <-"None"

dat_2 <- aggregate(list(biomass.ha=dat_1$biomass.ha,
                        biomass.ha2=dat_1$biomass.ha2,
                        biomass=dat_1$biomass,
                        biomass2=dat_1$biomass2,
                       # biomass1=dat_1$biomass1,
                        total_stems=dat_1$stems_total,
                        total_inv=dat_1$stems_invasive,
                        total_non_native=dat_1$stems_non_native,
                        total_native=dat_1$stems_native,
                        loss_mort.ha = dat_1$loss_mort.ha,
                        loss_mort = dat_1$loss_mort),
                   by=list(plot=dat_1$tmt.plot.id,year=dat_1$year, plot.area=dat_1$plot.area,
                   latitude=dat_1$latitude, longitude=dat_1$longitude,interval=dat_1$interval,
                   sp_richness=dat_1$sp_richness, country=dat_1$country #, stand.age=dat_1$stand.age
                   ), FUN=sum,na.rm=TRUE, na.action=NULL)

dat_2$year <- as.factor(dat_2$year)
dat_2$plot <- as.factor(dat_2$plot)
dat_2$interval <- as.numeric((dat_2$interval))
dat_2$per_inv <- dat_2$total_inv/dat_2$total_stems
dat_2$per_non_native <- dat_2$total_non_native/dat_2$total_stems
dat_2$productivity <- ((dat_2$biomass2-dat_2$biomass) + dat_2$loss_mort)/dat_2$interval
dat_2$productivity.ha <- ((dat_2$biomass.ha2-dat_2$biomass.ha) + dat_2$loss_mort.ha)/dat_2$interval ## total of 114731
length(levels(as.factor(dat_1$tmt.plot.id))) ## 188131

plot_level_invasive <- dat_2
#plot_level_invasive <- subset(plot_level_invasive[,c(1:11,14:22)])
plot_level_InvSp <- subset(plot_level_invasive, !biomass2==0 & productivity>0) ## there is some shrinkage and total biomass loss per plot, which are excluded. total of 107872 from 114731
plot_level_InvSp <- subset(plot_level_InvSp, !biomass.ha2==0 & productivity.ha>0) ## there is some shrinkage and total biomass loss per plot, which are excluded. total of 107872 from 114731

str(plot_level_InvSp) ## 261861 (including same plot in different years i.e. repeated obs. from same plot)
length(levels(as.factor(plot_level_InvSp$plot)))  ## 188131 plots 
#save(plot_level_InvSp,file='plot_level_InvSp_7_2024.Rdata') ## old version - 
save(plot_level_InvSp,file='data/plot_level_InvSp_07.2025.Rdata')

write.csv(plot_level_InvSp, 'data/plot_level_InvSp_7_2025.csv', row.names = FALSE)
