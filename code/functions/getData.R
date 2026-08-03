#! /usr/bin/Rscript
rm(list=ls())

GFBI <- load('data/GFBI.Rdata')
GFBI.species <- TreeData_Invasion %>% select(species) %>% distinct()
TreeData_Invasion %>% select(species)



# Install and load packages
if(!require(rWCVPdata)){install.packages("rWCVPdata",repos = c("https://matildabrown.github.io/drat","https://cloud.r-project.org"), quiet = TRUE)}
library(rWCVPdata, quietly = T)
library('tidyverse', quietly = T)
library('data.table', quietly = T)

# Make holding folders 
dir.create('data/rawData', showWarnings = F)
dir.create('data/rawData/BCGI', showWarnings = F)

# Get Global Tree Species
###################################
# Load the list of tree species from the GlobalTreeSearch from BCGI
GTS <- fread('https://tools.bgci.org/global_tree_search_trees_1_6.csv', header = TRUE) %>% select(c(TaxonName, Author))
fwrite(GTS, 'data/rawData/BCGI/GlobalTreeSearch.csv')

# Get GloNAF
###################################
# Download the files 
browseURL("https://idata.idiv.de/MMM/ShowMultimediaData/getFile?path=Datasets%255c257%255c257_2_GLONAF.zip", browser = getOption("browser"),
          encodeIfNeeded = FALSE)
browseURL("https://idata.idiv.de/MMM/ShowMultimediaData/getFile?path=Datasets%255c257%255c257_2_GloNAF_Shapefile.zip", browser = getOption("browser"),
          encodeIfNeeded = FALSE)
file.rename("~/Downloads/257_9_257_2_GLONAF.zip", "data/rawData/GloNAF.zip"); file.rename("~/Downloads/257_9_257_2_GloNAF_Shapefile.zip", "data/rawData/GloNAF_Shapefile.zip")
unzip("data/rawData/GloNAF.zip"); unzip("data/rawData/GloNAF_Shapefile.zip"); 
file.rename("data/rawData/GLONAF", "data/rawData/GloNAF"); file.rename("data/rawData/GloNAF_Shapefile", "data/rawData/GloNAF/GloNAF_Shapefile")
file.remove("data/rawData/GloNAF.zip"); file.remove("data/rawData/GloNAF_Shapefile.zip")

# Get KEW's World Checklist of Vascular Plants
###################################
# Load Plants of the World data
names <- rWCVPdata::wcvp_names
distributions <- rWCVPdata::wcvp_distributions

# Get the unique taxa
WCVP.data <- names %>% 
  mutate(across('taxon_name', str_replace, '×', '×'))

























# Install and load packages
if(!require(rWCVPdata)){install.packages("rWCVPdata",repos = c("https://matildabrown.github.io/drat","https://cloud.r-project.org"), quiet = TRUE)}
library(rWCVPdata, quietly = T)
install.packages("WorldFlora")
library(WorldFlora, quietly = T)
library(stringr, quietly = T)
library(fuzzyjoin, quietly = T)
library(parallel, quietly = T)
install.packages("doSNOW")
library(doSNOW, quietly = T)
library('dplyr', quietly = T)
library('data.table', quietly = T)
install.packages("fuzzyjoin")

# Make holding folders 
dir.create('data/WFO', showWarnings = F)
dir.create('data/KEW', showWarnings = F)

# Define a function to check for acceptable fuzzy matches 
acceptable.match <- function(x, no.vowels=FALSE) {
  x$submitted <- x$TaxonName
  x$matched <- x$scientificName
  x[x$New.accepted == TRUE, "matched"] <- x[x$New.accepted == TRUE, "Old.name"]
  
  x$submitted <- str_replace(x$submitted, pattern="um$", replacement="a")
  x$matched <- str_replace(x$matched, pattern="um$", replacement="a")
  
  x$submitted <- str_replace(x$submitted, pattern="us$", replacement="a")
  x$matched <- str_replace(x$matched, pattern="us$", replacement="a")
  
  x$submitted <- str_replace(x$submitted, pattern="-", replacement="")
  x$matched <- str_replace(x$matched, pattern="-", replacement="")
  
  x$submitted <- str_replace_all(x$submitted, pattern="ii", replacement="i")
  x$matched <- str_replace_all(x$matched, pattern="ii", replacement="i")
  
  if (no.vowels == TRUE) {
    x$submitted <- str_replace_all(x$submitted, pattern="[aeiouy]", replacement="")
    x$matched <- str_replace_all(x$matched, pattern="[aeiouy]", replacement="")
  }
  
  return(x$submitted == x$matched)
  
}



# Get Global Tree Species
###################################
# Load the list of tree species from the GlobalTreeSearch from BCGI
GTS <- fread('https://tools.bgci.org/global_tree_search_trees_1_6.csv', header = TRUE) %>% select(c(TaxonName, Author))

# Get Backbones to match against
##################################
# KEW
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Load Plants of the World data
names <- rWCVPdata::wcvp_names
distributions <- rWCVPdata::wcvp_distributions

# Get the unique taxa
WCVP.data <- names %>% 
  mutate(across('taxon_name', str_replace, '×', '×'))

# Make it a backbone 
WCVP.data <- new.backbone(WCVP.data, 
                          taxonID="plant_name_id",
                          scientificName="taxon_name",
                          scientificNameAuthorship="taxon_authors",
                          acceptedNameUsageID = "accepted_plant_name_id",
                          taxonomicStatus = "taxon_status")


# Match taxon names 
##################################
# Cut the data into pieces to better match
nrOfCuts <- 100
cuts <- cut(c(1:nrow(GTS)), breaks=nrOfCuts, labels=FALSE)
cut.i <- sort(unique(cuts))

# Match
cl <- makeCluster(detectCores()-1)
registerDoSNOW(cl)
iterations <- nrOfCuts
pb <- txtProgressBar(max = 2, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
result <- foreach(i = 1:2, .combine = rbind, .packages=c('WorldFlora','fuzzyjoin'), .options.snow = opts) %do% {
  GTS.WFO <- WFO.one(WFO.match.fuzzyjoin(spec.data=GTS[cuts==cut.i[i], ],
                                       WFO.data=WCVP.data,
                                       spec.name="TaxonName",
                                       Authorship="Author",
                                       fuzzydist.max=3),
                   verbose=FALSE)
  return(GTS.WFO)
}
close(pb)
stopCluster(cl) 

# Check the fuzzy matches
GTS.fuzzy <- GTS.WFO[GTS.WFO$Fuzzy == TRUE, ]
GTS.acceptable <- acceptable.match(GTS.fuzzy)
GTS.acceptable2 <- acceptable.match(GTS.fuzzy, no.vowels=TRUE)

# Check species that still couldnt be matched 
GTS.fuzzy.remain <- GTS.fuzzy[GTS.acceptable2 == FALSE, ]



GTS.WFO



# WFO
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
# Load the World Flora Online data to later match names 
WFO.download(WFO.url = "http://104.198.143.165/files/WFO_Backbone/_WFOCompleteBackbone/WFO_Backbone.zip",
             save.dir = 'data/WFO', WFO.remember = TRUE)
WFO.remember()







# Cut the GTS data into pieces to make it run quicker 
cuts <- cut(c(1:nrow(GTS)), breaks=10, labels=FALSE)




head(names)
WFO.match(names, WFO.data=WFO.data)




# Load Plants of the World data
names <- rWCVPdata::wcvp_names
distributions <- rWCVPdata::wcvp_distributions

# Get the unique taxa and remove hybrids
kew_data <- names %>% 
  filter(genus_hybrid == '') %>% filter(species_hybrid == '') %>% 
  distinct() %>% select(taxon_name) %>% arrange(taxon_name)

# Get the taxa information from The Plant List 
listOfTaxaInfo <- list()
batches <- c(seq(1,nrow(kew_data),1000), nrow(kew_data))
# end <- length(batches)
end <- 10
for (i in 2:end){
  listOfTaxaInfo[[i-1]] <- tpl.get(kew_data$taxon_name[batches[i-1]:(batches[i]-1)])[,c('original.search', 'name', 'genus', 'species', 'taxonomic.status.in.tpl', 'note')]
  setTxtProgressBar(txtProgressBar(min = 0, max = end, style = 3), i)
}
close(txtProgressBar(min = 0, max = end, style = 3))

# Combine the info and save as a new file 
taxaInfo <- rbindlist(listOfTaxaInfo)

# Combine the taxa info with the distribution information 
distribution <- 


colnames(taxaInfo) <- c('tpl.original.search', 'tpl.name', 'tpl.genus', 'tpl.species', 'tpl.taxonomic.status', 'tpl.note')
write.csv(taxaInfo, 'data/KEW/KEW_checked_names.csv', row.names=FALSE)

a <- sessionInfo()$otherPkgs
a[1]

cat('Cite the following: \n'
    ,'- Govaerts, R., Nic Lughadha, E., Black, N. et al. The World Checklist of Vascular Plants, a continuously updated resource for exploring global plant diversity. Sci Data 8, 215 (2021). https://doi.org/10.1038/s41597-021-00997-6 \n'
    ,'- Brown M.J.M., Walker B.E., Black N., Govaerts R., Ondo I., Turner R., Nic Lughadha E. (2023). rWCVP: A companion R package to the World Checklist of Vascular Plants. New Phytologist. version 1.0.3. \n'
    ,'- Carvalho G. (2023). rWCVP: A companion R package to the World Checklist of Vascular Plants. New Phytologist. version 1.0.3. \n'
)
    



# install.packages("devtools", repos = "http://cran.us.r-project.org")
# install.packages("shiny", repos = "http://cran.us.r-project.org")
# library('devtools', quietly = T)
# install_github("gustavobio/tpldata", quiet = T)
# install_github("gustavobio/tpl", quiet = T)
# library('tpl', quietly = T)