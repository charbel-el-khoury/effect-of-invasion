####################################################################
# Map coords to Glonaf, Kew and GRIIS regions or sample range maps #
####################################################################

## Load packages
import sys
import pandas as pd
import numpy as np
import subprocess
import os
import os.path
from os import path
import time
from datetime import date
import datetime
import sys
from geopandas import GeoDataFrame, points_from_xy
from mapping.utils.sampling import sampleData, sampleGeometries
import ee
ee.Initialize()

def sampleChecklists(df):

    # Load the datasets
    Glonaf_polygons = ee.FeatureCollection('users/crowtherlab/GloNAF/GloNAF_original_region2')
    tdwg_level4 = ee.FeatureCollection('users/crowtherlab/TDWG/level4')
    griis_polygons = ee.FeatureCollection('users/crowtherlab/GRIIS/GRIIS_geometries').sort('level', False)

    # Create string to numeric conversion tables
    tdwg_keys_level3 = ee.List(['']).cat(tdwg_level4.aggregate_array('Level3_cod').distinct().sort())
    tdwg_keys_level4 = ee.List(['']).cat(tdwg_level4.aggregate_array('Level4_cod').distinct().sort())
    tdwg_values_level3 = ee.List.sequence(0, tdwg_level4.aggregate_array('Level3_cod').distinct().size())
    tdwg_values_level4 = ee.List.sequence(0, tdwg_level4.aggregate_array('Level4_cod').distinct().size())
    tdwg_polygons_level3 = tdwg_level4.remap(tdwg_keys_level3,tdwg_values_level3,'Level3_cod')
    tdwg_polygons_level4 = tdwg_level4.remap(tdwg_keys_level4,tdwg_values_level4,'Level4_cod')
    griis_keys = ee.List(['']).cat(griis_polygons.aggregate_array('griisCountryCode').distinct().sort())
    griis_values = ee.List.sequence(0, griis_polygons.aggregate_array('griisCountryCode').distinct().size())
    griis_polygons = griis_polygons.remap(griis_keys,griis_values,'griisCountryCode')

    # Sampling
    # buffer by 5km
    print('Buffering polygons by 5km')
    GloNAF_img = Glonaf_polygons.reduceToImage(
        properties=['OBJIDsic'],
        reducer=ee.Reducer.first()).int().rename('GloNAF_OBJIDsic').focalMode(5000,'circle','meters')
    TDWG2_img = tdwg_level4.reduceToImage(
        properties=['Level2_cod'],
        reducer=ee.Reducer.first()).int().rename('TDWG_LEVEL2_COD').focalMode(5000,'circle','meters')
    TDWG3_img = tdwg_polygons_level3.reduceToImage(
        properties=['Level3_cod'],
        reducer=ee.Reducer.first()).int().rename('TDWG_LEVEL3_COD_NUM').focalMode(5000,'circle','meters')
    TDWG4_img = tdwg_polygons_level4.reduceToImage(
        properties=['Level4_cod'],
        reducer=ee.Reducer.first()).int().rename('TDWG_LEVEL4_COD_NUM').focalMode(5000,'circle','meters')
    GRIIS_img = griis_polygons.reduceToImage(
        properties=['griisCountryCode'],
        reducer=ee.Reducer.first()).int().rename('griisCountryCode_NUM')
    GRIIS_img_buffered = GRIIS_img.focalMode(5000,'circle','meters')
    GRIIS_img = GRIIS_img.unmask(0).add(GRIIS_img_buffered.updateMask(GRIIS_img.mask().Not()).unmask(0)).selfMask()

    # Get the remap dictionaries
    tdwg_dict_level3 = ee.Dictionary.fromLists(tdwg_values_level3.map(lambda item: ee.String.encodeJSON(ee.Number(item).int())), tdwg_keys_level3).getInfo()
    tdwg_dict_level4 = ee.Dictionary.fromLists(tdwg_values_level4.map(lambda item: ee.String.encodeJSON(ee.Number(item).int())), tdwg_keys_level4).getInfo()
    griis_dict = ee.Dictionary.fromLists(griis_values.map(lambda item: ee.String.encodeJSON(ee.Number(item).int())), griis_keys).getInfo()

    # Combine the images to sample
    imageToSample = ee.Image.cat([GloNAF_img,
                                TDWG2_img,
                                TDWG3_img,
                                TDWG4_img,
                                GRIIS_img
                              ]).unmask(0)

    # Convert the unique coordinates into a GeoDataFrame
    data = GeoDataFrame(df, geometry=points_from_xy(uniqueCoords['longitude'], uniqueCoords['latitude']), crs='EPSG:4326')

    # Sample the imageToSample and remap the values
    keyTable = sampleData(imageToSample, data, subset_size=1000, scale=1000, crs='EPSG:4326', n_jobs=8)
    keyTable['TDWG_LEVEL3_COD'] = keyTable['TDWG_LEVEL3_COD_NUM'].astype(str).map(tdwg_dict_level3).fillna(keyTable['TDWG_LEVEL3_COD_NUM'])
    keyTable['TDWG_LEVEL4_COD'] = keyTable['TDWG_LEVEL4_COD_NUM'].astype(str).map(tdwg_dict_level4).fillna(keyTable['TDWG_LEVEL4_COD_NUM'])
    keyTable['griisCountryCode'] = keyTable['griisCountryCode_NUM'].astype(str).map(griis_dict).fillna(keyTable['griisCountryCode_NUM'])
    keyTable.to_csv('data/Invasion_KeyTable.csv', index=False)
    

def sampleRangeMaps(df, taxa):

    # Load the taxa of interest
    taxaOI = taxa
    taxaOI = pd.Series(taxaOI.values.flatten()).dropna().unique()
    print(taxaOI.shape)

    # Convert the unique coordinates into a GeoDataFrame
    data = GeoDataFrame(df, geometry=points_from_xy(df['longitude'], df['latitude']), crs='EPSG:4326')

    # For IUCN layers, define "native" similarly to the Global Standard for the Identification of
    # Key Biodiversity Areas Guidelines:
    # KBA Standards and Appeals Committee. Guidelines for using a Global Standard for the Identification of Key Biodiversity Areas. Version 1.0. Prepared by the KBA Standards and Appeals Committee of the IUCN Species Survival Commission and IUCN World Commission on Protected Areas. (2019).
    nonNativeLegendIUCN = ["Presence Uncertain",
                           "Presence Uncertain & Introduced",
                           "Presence Uncertain & Origin Uncertain",
                           "Possibly Extant & Origin Uncertain (resident)",
                           "Extant & Introduced (resident)",
                           "Extant & Origin Uncertain (resident)",
                           "Extant & Assisted Colonisation (resident)",
                           "Possibly Extinct & Introduced"]
    # Load and combine the range maps
    rangeMaps = (ee.FeatureCollection('projects/crowtherlab/t3/EffectsOfInvasion/rangeMaps/IUCN_Plants').filter(ee.Filter.inList('legend', nonNativeLegendIUCN).Not())
        .merge(ee.FeatureCollection('projects/crowtherlab/t3/EffectsOfInvasion/rangeMaps/JRC_points').map(lambda f: f.buffer(2000).bounds().set('sci_name', f.getString('species'))))
        .merge(ee.FeatureCollection('projects/crowtherlab/t3/EffectsOfInvasion/rangeMaps/JRC_polygons').map(lambda f: f.set('sci_name', f.getString('species'))))
        .merge(ee.FeatureCollection('projects/crowtherlab/t3/EffectsOfInvasion/rangeMaps/USGS').map(lambda f: f.set('sci_name', f.getString('Latn_Nm'))))
        .map(lambda f: f.set('bool',1)))

    # Filter the range maps to only include the taxa of interest
    rangeMaps = rangeMaps.filter(ee.Filter.inList('sci_name', taxaOI.tolist()))

    # For each species, generate a range map using the polygons from IUCN, USGS and JRC
    speciesList = rangeMaps.aggregate_array('sci_name').distinct().sort()
    imageToSample = ee.ImageCollection(speciesList.map(lambda sp: ee.Image(rangeMaps.filter(ee.Filter.eq('sci_name',sp)).reduceToImage(['bool'], ee.Reducer.first())).rename([sp]))).toBands().int().regexpRename("^[^_]*_", "")

    # Sample the range maps and add them to the keyTable
    # speciesList = sampleGeometries(rangeMaps, data, 'sci_name', subset_size=1000, n_jobs=8)
    speciesList = sampleData(imageToSample, data, subset_size=1000, scale=1000, crs='EPSG:4326', n_jobs=8)
    speciesList.to_csv('data/Invasion_SpeciesList.csv', index=False)


if __name__ == '__main__':
    uniqueCoords = pd.read_csv('data/uniqueCoords.csv')
    taxa = pd.read_csv('data/allTaxaNames.csv')[['species.cor', 'speciesAccepted', 'scientificName.BGCI', 'scientificName.WFO', 'scientificName.WCVP', 'scientificName.GBIF']]
    toSample = sys.argv[1]
    if toSample == 'Checklists':
        sampleChecklists(uniqueCoords)
    if toSample == 'RangeMaps':
        sampleRangeMaps(uniqueCoords, taxa)
