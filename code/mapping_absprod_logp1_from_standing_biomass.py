import glob
import os
import pickle
import subprocess
from pathlib import Path

import ee
import fasttreeshap
import matplotlib
from mapping.utils.export import wait_ee
from mapping.utils.ingest import ingest_gdf_to_gee_table_asset

matplotlib.use("Agg")  # must come before importing pyplot

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from geopandas import GeoDataFrame, points_from_xy
from tqdm import tqdm

ee.Authenticate(auth_mode="localhost", quiet=True)

service_account = "crowther-gee@gem-eth-analysis.iam.gserviceaccount.com"
credentials = ee.ServiceAccountCredentials(
    service_account,
    "gem-eth-analysis-96ea9ecb2158.json",
)
ee.Initialize(credentials, opt_url="https://earthengine-highvolume.googleapis.com")

# ee.Initialize(project="gem-eth-analysis")

print(credentials)
from mapping.metrics import ObsVsPredDisplay, OutlierDisplay
from mapping.model_selection import *
from mapping.model_translation import *
from mapping.utils.sampling import bootstrap, sampleData, stratificationDict
from mapping.utils.utils import (
    createFolder,
    geePlot,
    loadGDF,
    loadModels,
    treatNaNs,
    uploadFiles,
)

########################################################################################################################
# ~~~ SETUP ~~~ #
# This includes the general setup of the project, the covariates and the prediction area.
########################################################################################################################

### !! Define if you wanna redo analysis or not (incl. exports etc.)
REDO = True

### ~~~ Project setup ~~~ ###
# Define the working directory in GEE and a Google Cloud Bucket
base_path = (
    "projects/gem-eth-analysis/assets/charbel/EffectOfInvasion_test_001"  #### AAAA
)
gcb = "charbelkhoury"

# Projection
crs = "EPSG:4326"
crsTransform = [0.008333333333333333, 0, -180, 0, -0.008333333333333333, 90]
projection = ee.Projection(crs, crsTransform)

ecoregions = ee.FeatureCollection("RESOLVE/ECOREGIONS/2017")
biomes = (
    ecoregions.reduceToImage(["BIOME_NUM"], ee.Reducer.first())
    .rename("Resolve_Biome")
    .toByte()
)

# ingest and read the following datasets:
# the datasets are not provided and should be downloaded and ingested into earthengine by the user before running this script
# replace paths with user ingested datasets
forest_age = (
    ee.Image(
        "projects/gem-eth-analysis/assets/crowtherlab/Composite/BesnardEtAl_ForestAge"
    )
    .select("forest_age_TC000")
    .rename("BesnardEtAl_ForestAge_TC000")
)
annual_mean_temperature = ee.Image(
    "projects/gem-eth-analysis/assets/crowtherlab/Composite/ChelsaV2_BioClim/CHELSA_bio01"
).rename("CHELSA_BIO_Annual_Mean_Temperature")
annual_mean_temperature = annual_mean_temperature.divide(10).subtract(
    273.15
)  # convert to degrees Celsius if needed
annual_precipitation = ee.Image(
    "projects/gem-eth-analysis/assets/crowtherlab/Composite/ChelsaV2_BioClim/CHELSA_bio12"
).rename("CHELSA_BIO_Annual_Precipitation")
annual_precipitation = annual_precipitation.divide(10)  # convert to mm if needed

forest_canopy_height = (
    ee.Image("NASA/JPL/global_forest_canopy_height_2005")
    .reduceResolution(reducer=ee.Reducer.mean(), maxPixels=65536)
    .rename("NASA_ForestCanopyHeight")
)
esa_cci_agb = (
    ee.ImageCollection("users/crowtherlab/Composite/ESA_CCI_Biomass")
    .filterMetadata("system:index", "not_contains", "SD")
    .mosaic()
    .rename("EsaCci_AboveGroundBiomass")
    # .reduceResolution({reducer: ee.Reducer.mean(), maxPixels:65536})
)

### ~~~ Define the covariates ~~~ ###
# listOfCovariates = [
#     "BesnardEtAl_ForestAge_TC000",
#     "CHELSA_BIO_Annual_Mean_Temperature",
#     "CHELSA_BIO_Annual_Precipitation",
#     "NASA_ForestCanopyHeight",
# ]
soilCovariates = ee.Image.cat(
    [
        ee.Image("projects/soilgrids-isric/nitrogen_mean")
        .select("nitrogen_0-5cm_mean")
        .divide(100)
        .rename("SoilGrids2_Nitrogen"),
        ee.Image("projects/soilgrids-isric/ocs_mean")
        .select("ocs_0-30cm_mean")
        .divide(10)
        .rename("SoilGrids2_OrganicCarbonStock"),
    ]
)
treeRichness = ee.Image(
    "users/crowtherlab/Composite/LiangEtAl_RichnessEvenness/SpeciesRichness_mean"
).rename("LiangEtAl_Richness")
# CrowtherLabComposite = ee.Image(
#     "projects/crowtherlab/Composite/CrowtherLab_Composite_30ArcSec"
# )
# terrestrialMask = CrowtherLabComposite.select("Abs_Lat").gt(-999)
terrestrialMask = ee.Image("projects/soilgrids-isric/nitrogen_mean").select(0).mask()

### Potential Biomass
# potential_biomass = ee.Image(
#     "projects/earthengine-legacy/assets/projects/crowtherlab/johan/mo_forest_c/Predicted_SD2_Potential_density_Ensambled_Mean"
# ).rename("potential_biomass")
composite = (
    ee.Image.cat(
        [
            # CrowtherLabComposite.select(listOfCovariates),
            annual_mean_temperature,
            annual_precipitation,
            forest_canopy_height,
            forest_age,
            treeRichness,
            soilCovariates,
            # potential_biomass,
        ]
    )
    .unmask(0)
    .updateMask(terrestrialMask)
)
bands = composite.bandNames().sort().getInfo()
composite = composite.select(bands).addBands(biomes.select("Resolve_Biome"))
# Add the projection info to the image
composite = composite.setDefaultProjection(projection)


### ~~~ Setup the prediction area ~~~ ###
# Define a region of interest
countriesOI = ee.FeatureCollection("USDOS/LSIB_SIMPLE/2017").filter(
    ee.Filter.Or(
        ee.Filter.And(
            ee.Filter.inList("wld_rgn", ["Europe", "North America"]),
            ee.Filter.inList(
                "country_na",
                [
                    "Russia",
                    "Svalbard",
                    "Jan Mayen",
                    "Portugal (Azores)",
                    "Greenland",
                    "Mexico",
                    "Bermuda",
                    "Bahamas, The",
                    "Turks & Caicos Is",
                ],
            ).Not(),
        ),
        ee.Filter.inList("country_na", ["Spain (Canary Is)", "Puerto Rico"]),
    )
)
countriesOI = countriesOI.map(lambda f: f.set("bool", 1))
predictionArea = countriesOI.reduceToImage(["bool"], ee.Reducer.first()).reproject(
    projection
)
# Restrict this area to only forests in these countries
predictionArea = predictionArea.updateMask(forest_age.mask())

# Bounding box geometries of North America and Europe
EU = ee.Geometry.Polygon([[-30, 72], [-30, 24], [45, 24], [45, 72]], None, False)
NA = ee.Geometry.Polygon([[-170, 75], [-170, 14], [-40, 14], [-40, 75]], None, False)

########################################################################################################################
# ~~~ DATA PREPROCESSING ~~~ #
# This includes transforming the data and explaining the outliers, sampling the covariates and
# creating the bootstrapped samples and the cross-validation folds.
########################################################################################################################

### ~~~ Load the original data ~~~ ###
print(os.getcwd())
data = pd.read_csv("data/to_share/plot_level_InvSp_07_2025.csv")  #### AAAA
data.columns = data.columns.str.replace(".", "_")
data = GeoDataFrame(
    data, geometry=points_from_xy(data["longitude"], data["latitude"]), crs=crs
)


### ~~~ Calculate features from the data ~~~ ###
data["year_avg"] = data["year"] + (data["interval"] / 2)  # the average observation year
data["plot_age"] = data.groupby("plot")["year"].transform(
    lambda x: x - x.min()
)  # the age of the plot
data["prod_abs"] = data["productivity_ha"]  # the absolute productivity
data["prod_rel"] = (
    data["productivity_ha"] / data["biomass_ha"]
)  # the relative productivity
data["prod_increase"] = data["prod_rel"] + 1  # the productivity increase


### ~~~ Transform the data ~~~ ###
data["prod_rel_logp1"] = np.log(data["prod_increase"])
data["prod_abs_logp1"] = np.log(data["prod_abs"] + 1)

# data["biomass_ha_log"] = np.log(data["biomass_ha"])
### ~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
### Define the classProperty
### ~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
prod = "prod_abs_logp1"
cP = (
    prod + "_test_001"
)  # "_from_plot_and_esa_biomass"  # "prod_increase_log" or "prod_abs_log"
project = base_path + "/" + cP
createFolder(project)
createFolder(project + "/bootstrappedSamples")
os.makedirs("data/" + cP, exist_ok=True)
os.makedirs("figures/" + cP, exist_ok=True)
os.makedirs("output/" + cP, exist_ok=True)


### ~~~ Define outlier cuts ~~~ ###
q99_9, q99, q97_5 = (
    data[prod].quantile(0.999),
    data[prod].quantile(0.99),
    data[prod].quantile(0.975),
)
data["outlier_99_9"] = data[prod].apply(lambda x: 1 if x > q99_9 else 0)
data["outlier_99"] = data[prod].apply(lambda x: 1 if x > q99 else 0)
data["outlier_97_5"] = data[prod].apply(lambda x: 1 if x > q97_5 else 0)


### ~~~ Explain the outliers and remove them ~~~ ###
outlierColumn = "outlier_99_9"
columnsToPlot = ["biomass_ha", "sp_richness", "plot_age", "per_non_native"]
if REDO:
    print("outliers")
    OutlierDisplay(
        data, outlierColumn, columnsToPlot, p=0.999, savePlots="figures/" + cP
    )
data.to_parquet("output/" + cP + "/data_with_outliers.parquet", index=False)
print("Outlier counts:")
print(data[outlierColumn].value_counts())
data = data[data[outlierColumn] == 0]

### ~~~ Sample the covariates for the original data ~~~ ###
# Get the unique locations
uniqueLocations = data[["latitude", "longitude", "geometry"]].drop_duplicates()
uniqueLocations["locationID"] = range(1, len(uniqueLocations) + 1)
# Sample the covariates for all the unique locations
if REDO:
    sampled_data = sampleData(composite, uniqueLocations)
    sampled_data.to_csv("data/sampled_data.csv", index=False)
sampled_data = loadGDF("data/sampled_data.csv", crs=crs)

# Combine the covariate data with the original data
data = GeoDataFrame(
    sampled_data.merge(data, on=["geometry", "longitude", "latitude"], how="left"),
    crs=crs,
).drop(columns="first")
if REDO:
    data.reset_index(names="uid", inplace=True)
    data.to_csv("output/" + cP + "/data.csv", index=False)

    try:
        ee.data.deleteAsset(project + "/data")
    except Exception:
        pass

    result = ingest_gdf_to_gee_table_asset(
        gdf=data,
        bucket_name="charbelkhoury",
        gcs_prefix="WSL/invasion_paper/data_ingest/" + cP,
        asset_name=project + "/data",
        geom_col="geometry",
        poll_s=5,
        local_workdir="scratch",
    )

# Add the stratification variable to the data and make a unique location ID
uniqueLocations = pd.merge(
    uniqueLocations, data["Resolve_Biome"], left_index=True, right_index=True
)


### ~~~ Set up the bootstrapped samples ~~~ ###
# Generate a stratification dictionary
listOfKeys = ee.List.sequence(1, 14)
if REDO:
    stratDict = stratificationDict(
        composite.select("Resolve_Biome").updateMask(predictionArea),
        listOfKeys,
        folder=project,
    )
    stratDictFc = ee.FeatureCollection(f"{project}/stratificationDict")
    stratDict = dict(
        zip(listOfKeys.getInfo(), stratDictFc.aggregate_array("fraction").getInfo())
    )
# Generate the bootstrapped samples
size = int(
    round(len(uniqueLocations) * 0.05, -3)
)  # 10% of the unique locations, rounded to the nearest 1000
if REDO:
    bootstrappedSamples = bootstrap(
        df=uniqueLocations,
        n=100,
        size=size,
        strata="Resolve_Biome",
        strata_dict=stratDict,
        replacement=True,
    )

    # Add the covariates to the bootstrapped samples
    bootstrappedSamples = [
        data[data["locationID"].isin(bootstrappedSample["locationID"])]
        for bootstrappedSample in bootstrappedSamples
    ]

    ### ~~~ Generate the cross-validation fold assignments ~~~ ###
    # Generate the cross-validation folds for each bootstrapped sample
    for n, bootstrappedSample in enumerate(bootstrappedSamples):
        foldAssignment, WassersteinDistance = kNNDM(
            tpoints=bootstrappedSample,
            mask=predictionArea,
            k=5,
            sampling="random",
            samplesize=1000,
            clustering="hierarchical",
            maxp=0.333,
            seed=42,
            savePlots="figures/" + cP,
            saveFolds="data/" + cP + "/bootstrappedSamples",
            i=str(n + 1).zfill(len(str(len(bootstrappedSamples)))),
        )

    ### ~~~ Upload all the files ~~~ ###
    # Upload the files
    uploadFiles(
        files="data/" + cP + "/bootstrappedSamples",
        folder=project + "/bootstrappedSamples",
        googleCloudStorageBucket=gcb,
        # propertyDict={'Date': '20240726'},
        n_jobs=4,
        overwrite=True,
    )

# raise SystemExit("Stopping execution for debugging purposes.")
########################################################################################################################
# ~~~ MODELLING ~~~ #
# This includes the grid search, retraining the best classifiers and making the predictions.
########################################################################################################################

### ~~~ Grid search ~~~ ###
# Define a hyper-parameter dictionary
features = bands + ["per_non_native", "biomass_ha", "year_avg"]
nrOfFeatures = len(features)
parameterDict = {
    "variablesPerSplit": [int(np.sqrt(nrOfFeatures)), nrOfFeatures],
    "bagFraction": [0.5, 0.632, 0.8],
    "minLeafPopulation": [1, 3, 5, 10, 20],
}

# Define the base estimator
estimator = ee.Classifier.smileRandomForest(numberOfTrees=50, seed=42).setOutputMode(
    "REGRESSION"
)

# Define the training data, fill NaNs
listOfFCs = [
    treatNaNs(ee.FeatureCollection(asset["id"]), features)
    for asset in ee.data.listAssets(project + "/bootstrappedSamples/")["assets"]
]

# Run the grid search procedure
service_account = "crowther-gee@gem-eth-analysis.iam.gserviceaccount.com"
credentials = ee.ServiceAccountCredentials(
    service_account,
    "gem-eth-analysis-96ea9ecb2158.json",
)
ee.Initialize(credentials, opt_url="https://earthengine-highvolume.googleapis.com")
gridSearch = eeGridSearchCV(estimator, parameterDict)
if REDO:
    progress_bar = tqdm(total=len(listOfFCs), desc="Submit grid search")
    for n, fc in enumerate(listOfFCs):
        gridSearch.fit(fc, prod, features)
        gridSearch.export(
            description="gridSearch_bootstrap_"
            + str(n + 1).zfill(len(str(len(listOfFCs)))),
            assetId=project
            + "/GridSearchResults/gridSearch_bootstrap_"
            + str(n + 1).zfill(len(str(len(listOfFCs)))),
        )
        progress_bar.update(1)
# Get the grid search results
gridSearch.gatherAssetIds(project + "/GridSearchResults/")
gridSearchResults = gridSearch.cv_results_
# Get the best three fits per bootstrapped sample
bestFits = (
    gridSearchResults.sort_values(
        ["index", "R2prediction_foldID"], ascending=[True, False]
    )
    .groupby(["index"])
    .head(3)
)
print(
    "The mean R2 is {0} (SE: {1}).".format(
        round(bestFits["R2prediction_foldID"].mean(), 2),
        round(bestFits["R2prediction_foldID"].sem(), 4),
    )
)
print(
    "The mean MAE is {0} (SE: {1}).".format(
        round(bestFits["MAEprediction_foldID"].mean(), 2),
        round(bestFits["MAEprediction_foldID"].sem(), 4),
    )
)

### ~~~ Predict ~~~ ###
# Create images that will be used for prediction
listOfImagesToPredict = []
inv_probs = np.arange(0, 1 + 0.1, 0.1)
for inv_prob in inv_probs:
    # Define the prediction image
    imageToPredict = composite.addBands(
        [
            ee.Image.constant(ee.Number(inv_prob)).rename("per_non_native"),
            esa_cci_agb.rename("biomass_ha"),
            ee.Image.constant(2010).rename("year_avg"),
        ]
    ).updateMask(predictionArea)
    listOfImagesToPredict.append(imageToPredict)

# Fit an ensemble of classifiers
listOfTrainedClfs = []
if REDO:
    for n in np.unique(bestFits.index):
        df = bestFits.loc[n]
        sublist = []
        for idx, row in df.iterrows():
            parameters, type, mode = row["parameters"], row["type"], row["mode"]
            clf = ee.Classifier.smileRandomForest(**parameters).setOutputMode(mode)
            clf_trained = clf.train(listOfFCs[n], prod, features)
            sublist.append(clf_trained)
        listOfTrainedClfs.append(sublist)

# Make the predictions
createFolder(project + "/Predictions")
for inv_prob, imageToPredict in zip(inv_probs, listOfImagesToPredict):
    listOfPredictions = []
    for n in np.unique(bestFits.index):
        listOfSubPreds = []
        for clf in listOfTrainedClfs[n]:
            listOfSubPreds.append(imageToPredict.classify(clf, outputName=cP + "_pred"))
        subPred = ee.ImageCollection(listOfSubPreds).mean()
        listOfPredictions.append(subPred)
    predictions = ee.ImageCollection(listOfPredictions)
    imageToExport = ee.Image.cat(
        [
            predictions.mean().rename(cP + "_mean"),
            predictions.reduce(ee.Reducer.stdDev()).rename(cP + "_stdDev"),
            predictions.reduce(
                ee.Reducer.percentile([2.5, 97.5], [cP + "_lowerCI", cP + "_upperCI"])
            ),
        ]
    )
    # Export the predictions
    if REDO:
        ee.batch.Export.image.toAsset(
            image=imageToExport,
            description=cP + "_" + str(int(inv_prob * 100)).zfill(3),
            assetId=project
            + "/Predictions/"
            + cP
            + "_"
            + str(int(inv_prob * 100)).zfill(3),
            crs=crs,
            crsTransform=crsTransform,
            region=ee.Geometry.Polygon(
                [[[-180, 88], [180, 88], [180, -88], [-180, -88]]], None, False
            ),
            maxPixels=1e13,
        ).start()

########################################################################################################################
# ~~~ MODEL VALIDATION ~~~ #
# This includes displaying the observed vs predicted values, checking the bootstrap convergence and
# computing the area of applicability.
########################################################################################################################

### ~~~ Plot validation statistics ~~~ ###
original_data_fc = treatNaNs(ee.FeatureCollection(project + "/data"), features)
# Make the predictions
print(project + "/data")
createFolder(project + "/PredVsObserved")
if REDO:
    data_fc, properties = original_data_fc, original_data_fc.first().propertyNames()
    tasks = []
    for n in np.unique(bestFits.index):
        outputNames = []
        for _, clf in enumerate(listOfTrainedClfs[n]):
            outputName = (
                prod
                + "_pred_"
                + str(n + 1).zfill(len(str(len(listOfFCs))))
                + "_"
                + str(_)
            )
            outputNames.append(outputName)
            data_fc = data_fc.classify(clf, outputName=outputName)
        data_fc = data_fc.makeArray(outputNames, "predictions")
        data_fc = data_fc.map(
            lambda f: f.set(
                prod + "_pred",
                ee.Number(
                    f.getArray("predictions").reduce(ee.Reducer.mean(), [0]).get([0])
                ),
            )
        )
        predictions = data_fc.select(properties.cat([prod + "_pred"]))
        task = ee.batch.Export.table.toAsset(
            collection=predictions,
            description="predVsObserved_" + str(n + 1).zfill(len(str(len(listOfFCs)))),
            assetId=project
            + "/PredVsObserved/predVsObserved_"
            + str(n + 1).zfill(len(str(len(listOfFCs)))),
        )
        task.start()
        tasks.append(task)
    wait_ee(tasks)
    # Download the predicted FeatureCollections
    pred_vs_obs_task_list = []
    for n, asset in enumerate(
        ee.data.listAssets(project + "/PredVsObserved/")["assets"]
    ):
        task = ee.batch.Export.table.toCloudStorage(
            collection=ee.FeatureCollection(asset["id"]),
            description="predVsObserved_" + str(n + 1).zfill(len(str(len(listOfFCs)))),
            bucket=gcb,
            fileNamePrefix="WSL/invasion_paper/predVsObs/predVsObserved_"
            + str(n + 1).zfill(len(str(len(listOfFCs)))),
            fileFormat="CSV",
        )
        task.start()
        pred_vs_obs_task_list.append(task)

    out_dir_predVsObs = "output/" + cP + "/predVsObs"
    Path(out_dir_predVsObs).mkdir(parents=True, exist_ok=True)
    wait_ee(pred_vs_obs_task_list)
    subprocess.run(
        [
            "gcloud",
            "storage",
            "cp",
            "--recursive",
            "gs://charbelkhoury/WSL/invasion_paper/predVsObs/**",
            out_dir_predVsObs,
        ]
    )
    subprocess.run(
        [
            "gcloud",
            "storage",
            "rm",
            "--recursive",
            "gs://charbelkhoury/WSL/invasion_paper/predVsObs/",
        ]
    )

# Calculate mean over all samples
running_sum, count = None, 0
for f in sorted(glob.glob("output/" + cP + "/predVsObs/*.csv")):
    df = pd.read_csv(f)
    numeric_df = df.select_dtypes(include="number")
    if running_sum is None:
        running_sum = numeric_df.copy()
    else:
        running_sum += numeric_df
    count += 1
predVsObs = running_sum / count
predVsObs.to_csv("output/" + cP + "/predVsObs_mean.csv", index=False)
ObsVsPredDisplay(
    predVsObs[prod],
    predVsObs[prod + "_pred"],
    p=0.999,
    cmap="cool",
    norm=True,
    savePlots="figures/" + cP,
)
from sklearn.metrics import r2_score

print("R2 of predicted data:", r2_score(predVsObs[prod], predVsObs[prod + "_pred"]))


### ~~~ Check bootstrap convergence ~~~ ###
# Define the image to across which to predict
imageToPredict = (
    composite.addBands(
        [
            ee.Image.random()
            .multiply(100)
            .round()
            .divide(100)
            .rename("per_non_native"),
            esa_cci_agb.rename("biomass_ha"),
            ee.Image.constant(2010).rename("year_avg"),
        ]
    )
    .select(features)
    .updateMask(predictionArea)
)
# Plot the convergence
# ee.Initialize(credentials, opt_url='https://earthengine-highvolume.googleapis.com')
# BootstrapConvergenceDisplay(clfs = listOfTrainedClfs,
#                          imageToClassify = imageToPredict,
#                          mask = predictionArea,
#                          backtransform = 'exp(x) - 1',
#                          seed = 42,
#                          savePlots="../figures/" + cP)


### ~~~ Compute Area of Applicability ~~~ ###
from mapping.metrics import AreaOfApplicability

listOfAOAs = []
for n, fc in enumerate(listOfFCs):
    fc = fc.select(features + ["foldID"])
    clfs = listOfTrainedClfs[n]
    for clf in clfs:
        aoa = AreaOfApplicability(
            X=listOfImagesToPredict[1], fc=fc, clf=clf, method="waywiser"
        )
        listOfAOAs.append(aoa)
AOA_mean = ee.ImageCollection(listOfAOAs).mean()
# Export the image

if REDO:
    ee.batch.Export.image.toAsset(
        image=AOA_mean,
        description="AOA_ww",
        assetId=project + "/Predictions/AOA_ww",
        crs=crs,
        crsTransform=crsTransform,
        region=ee.Geometry.Polygon(
            [[[-180, 88], [180, 88], [180, -88], [-180, -88]]], None, False
        ),
        maxPixels=1e13,
    ).start()

########################################################################################################################
# ~~~ ANALYSIS ~~~ #
########################################################################################################################

### ~~~ Map the effect of invasion ~~~ ###
predictions = [
    ee.Image(
        project + "/Predictions/" + cP + "_" + str(int(inv_prob * 100)).zfill(3)
    ).exp()
    for inv_prob in inv_probs
]
diffBtwScenarios = [
    predictions[i].subtract(predictions[0]) for i in range(1, len(predictions))
]
# Export for the first lowest scenario
s = 1  # the scenario to check (1: first scenario -> 10% - 0%)
if REDO:
    ee.Initialize()
    ee.batch.Export.image.toDrive(
        image=diffBtwScenarios[s - 1].select(0),
        description="diffBtwScenarios_"
        + cP
        + "_000_"
        + str(int(inv_probs[s] * 100)).zfill(3),
        folder="InvasiveSpecies",
        fileNamePrefix="diffBtwScenarios_"
        + cP
        + "_000_"
        + str(int(inv_probs[s] * 100)).zfill(3),
        region=ee.Geometry.BBox(-180, -90, 180, 90),
        maxPixels=1e13,
        crs=crs,
        crsTransform=crsTransform,
    ).start()

### ~~~ Aggregate effect of invasion per biome ~~~ ###
# Generate 5,000 random points per biome
# biomes = CrowtherLabComposite.select("Resolve_Biome")
biomass = esa_cci_agb.rename("biomass_ha")
diffInProd = (
    diffBtwScenarios[s - 1]
    if "prod_abs" in cP
    else diffBtwScenarios[s - 1].multiply(biomass)
)
stratSample = diffInProd.addBands(biomes).stratifiedSample(
    numPoints=5000,
    classBand="Resolve_Biome",
    projection=projection,
    region=countriesOI.bounds(),
    geometries=True,
    seed=42,
)
stratSample_df = ee.data.computeFeatures(
    {"expression": stratSample, "fileFormat": "PANDAS_DATAFRAME"}
)
stratSample_df.to_csv(
    "output/"
    + cP
    + "/biomassLoss_samples_000_"
    + str(int(inv_probs[1] * 100)).zfill(3)
    + ".csv",
    index=False,
)

# Aggregate the all pixel values
lossOfBiomass = diffInProd.multiply(
    ee.Image.pixelArea().divide(1e4).rename("pixelArea")
).addBands(biomes)
for geo in ["NA", "EU"]:
    listOfFeatures = []
    for biomeNr in list(listOfKeys.getInfo()):
        mask = (
            lossOfBiomass.select("Resolve_Biome")
            .eq(ee.Number(biomeNr).int())
            .selfMask()
        )
        feature = ee.Feature(ee.Geometry.Point([0, 0])).set("BiomeNr", biomeNr)
        diffInBiomass = (
            lossOfBiomass.select(0)
            .updateMask(mask)
            .reduceRegion(
                reducer=ee.Reducer.sum(),
                geometry=eval(geo),
                crs=crs,
                crsTransform=crsTransform,
                maxPixels=1e13,
                tileScale=2,
            )
            .get(lossOfBiomass.select(0).bandNames().get(0))
        )
        areaBiome = (
            ee.Image.pixelArea()
            .divide(1e4)
            .rename("pixelArea")
            .updateMask(lossOfBiomass.select(0).mask())
            .updateMask(mask)
            .reduceRegion(
                reducer=ee.Reducer.sum(),
                geometry=eval(geo),
                crs=crs,
                crsTransform=crsTransform,
                maxPixels=1e13,
                tileScale=2,
            )
            .get("pixelArea")
        )
        feature = feature.set("area_inHa", areaBiome).set(
            "biomassChange_inMgC_perYr", diffInBiomass
        )
        listOfFeatures.append(feature)
    fc = ee.FeatureCollection(listOfFeatures)
    lossAcrossBiomes = ee.data.computeFeatures(
        {"expression": fc, "fileFormat": "PANDAS_DATAFRAME"}
    )
    lossAcrossBiomes.to_csv(
        "output/"
        + cP
        + "/biomassChange_perBiome_000_"
        + str(int(inv_probs[s] * 100)).zfill(3)
        + "_"
        + geo
        + ".csv",
        index=False,
    )

raise SystemExit("Stop here")
# Plot
top = "20"
stratSample_df = pd.read_csv(
    "/Users/Thomas/Desktop/Rasters/biomeSamples_000_0" + top + ".csv"
)
biome_dict = {
    1: "Tropical & Subtropical Moist Broadleaf Forests",
    2: "Tropical & Subtropical Dry Broadleaf Forests",
    3: "Tropical & Subtropical Coniferous Forests",
    4: "Temperate Broadleaf & Mixed Forests",
    5: "Temperate Conifer Forests",
    6: "Boreal Forests/Taiga",
    7: "Tropical & Subtropical Grasslands, Savannas & Shrublands",
    8: "Temperate Grasslands, Savannas & Shrublands",
    9: "Flooded Grasslands & Savannas",
    10: "Montane Grasslands & Shrublands",
    11: "Tundra",
    12: "Mediterranean Forests, Woodlands & Scrub",
    13: "Deserts & Xeric Shrublands",
    14: "Mangroves",
}
biomes_to_keep = [4, 5, 6, 8, 11, 12]
biome_colors = {
    4: "#00734C",  # Temperate Broadleaf & Mixed Forests
    5: "#458970",  # Temperate Conifer Forests
    6: "#7AB6F5",  # Boreal Forests/Taiga
    8: "#FEFF73",  # Temperate Grasslands, Savannas & Shrublands
    11: "#9ED7C2",  # Tundra
    12: "#FE0000",  # Mediterranean Forests, Woodlands & Scrub
}
biome_palette = {biome_dict[k]: v for k, v in biome_colors.items()}
toplot_df = stratSample_df[stratSample_df["Resolve_Biome"].isin(biomes_to_keep)]
toplot_df["Biome_Name"] = toplot_df["Resolve_Biome"].map(biome_dict)

import seaborn as sns

plt.figure(figsize=(6, 10))  # wider and taller
sns.violinplot(
    data=toplot_df, x="Biome_Name", y="prod_increase_log_mean", palette=biome_palette
)
plt.xticks(rotation=60, ha="right")  # or rotation=90 for vertical
plt.subplots_adjust(bottom=0.3)  # give more space for x-axis labels
plt.axhline(0, color="gray", linestyle="--", linewidth=1)
plt.title(
    "Relative Productivity Change under "
    + top
    + "% invasion scenario \nacross 5,000 random points per biome"
)
plt.xlabel("Resolve Biome")
plt.ylabel("Change in Relative Productivity")
plt.tight_layout()
plt.show()

# Define an Equal Area projection
# Produce an equal area projection from a WKT string
# https://epsg.io/6933#
wkt = 'PROJCS["unnamed", \
    GEOGCS["WGS 84", \
        DATUM["WGS_1984", \
            SPHEROID["WGS 84",6378137,298.257223563, \
                AUTHORITY["EPSG","7030"]], \
            TOWGS84[0,0,0,0,0,0,0], \
            AUTHORITY["EPSG","6326"]], \
        PRIMEM["Greenwich",0, \
            AUTHORITY["EPSG","8901"]], \
        UNIT["degree",0.0174532925199433, \
            AUTHORITY["EPSG","9108"]], \
        AUTHORITY["EPSG","4326"]], \
    PROJECTION["Cylindrical_Equal_Area"], \
    PARAMETER["standard_parallel_1",30], \
    PARAMETER["central_meridian",0], \
    PARAMETER["false_easting",0], \
    PARAMETER["false_northing",0], \
    UNIT["Meter",1], \
    AUTHORITY["epsg","6933"]]'
equalAreaProjGlobe = ee.Projection(wkt).atScale(1000)


# Make a mask of significant changes (meaning confidence intervals are always above or below 0)
def maskToSignificance(image):
    lowerCI, upperCI = (
        image.select("classification_mean_" + cP + "_lowerCI"),
        image.select("classification_mean_" + cP + "_upperCI"),
    )
    return lowerCI.gte(0).And(upperCI.gte(0)).Or(lowerCI.lte(0).And(upperCI.lte(0)))


significantChange = [maskToSignificance(diff) for diff in diffInProductivity]

# Plot the effect of invasion
vizDic = {"min": -0.02, "max": 0.02, "palette": ["#FF0000", "#FFFFFF", "#0000FF"]}
backgroundImg = (
    terrestrialMask.unmask(0)
    .rename("b1")
    .visualize(bands="b1", min=0, max=1, palette=["D4EEFD", "FFFFE9"])
)
image = (
    diffInProductivity[0]
    .updateMask(significantChange[0])
    .visualize(
        bands=cP + "_mean",
        min=vizDic["min"],
        max=vizDic["max"],
        palette=vizDic["palette"],
    )
)
Map = geePlot(
    [backgroundImg, image],
    # region=ee.Geometry.Polygon([[-30, 72],[-30, 24],[45, 24],[45, 72]], None, False),
    #   region=ee.Geometry.Polygon([[-170, 75],[-170, 14],[-40, 14],[-40, 75]], None, False),
    region=ee.Geometry.Polygon(
        [[-180, 75], [50, 75], [50, 14], [-180, 14]], None, False
    ),
    crs=crs,
    dimensions=1000,
)
ax = Map.axes[0]
im = ax.images[0]
import matplotlib.colors as mcolors

cmap = mcolors.LinearSegmentedColormap.from_list("custom_cmap", vizDic["palette"])
im.set_cmap(cmap)
im.set_clim(0, 1)
cbar = Map.colorbar(im, ax=ax, location="bottom", fraction=0.05, pad=0.1)
cbar.ax.tick_params(labelsize=10)
cbar.set_ticks([0.0, 0.5, 1.0])
cbar.set_ticklabels(
    ["{}%".format(vizDic["min"] * 100), "0%", "{}%".format(vizDic["max"] * 100)]
)
cbar.set_label(
    "Reduction in Productivity due to 10% Invasion"
)  # Add a label to the colorbar
Map.show()

### ~~~ Calculate the effect of invasion for countries and biomes ~~~ ###
bandNames = [
    "diffInProd_" + str(np.round(inv_prob, 2)).replace(".", "_")
    for inv_prob in inv_probs[1:]
]
diffInProdImage = (
    ee.ImageCollection(diffInProductivity).select(0).toBands().rename(bandNames)
)
diffInBiomassImage = diffInProdImage.multiply(
    CrowtherLabComposite.select("EsaCci_AboveGroundBiomass")
    .rename("biomass_ha")
    .multiply(ee.Image.pixelArea().divide(1e4))
    .rename("biomass")
).regexpRename("diffInProd", "diffInBiomass")


def sumDiffInBiomass(biomeNr):
    mask = (
        CrowtherLabComposite.select("Resolve_Biome")
        .eq(ee.Number(biomeNr).int())
        .selfMask()
    )
    feature = ee.Feature(ee.Geometry.Point([0, 0])).set("BiomeNr", biomeNr)
    diffInBiomass = diffInBiomassImage.updateMask(mask).reduceRegion(
        reducer=ee.Reducer.sum(),
        geometry=ee.Geometry.Polygon(
            [[-180, 75], [50, 75], [50, 14], [-180, 14]], None, False
        ),
        crs=crs,
        crsTransform=crsTransform,
        maxPixels=1e13,
        tileScale=2,
    )
    feature = feature.set(diffInBiomass)
    areaBiome = (
        ee.Image.pixelArea()
        .divide(1e4)
        .updateMask(diffInBiomassImage.select(0).mask())
        .updateMask(mask)
        .reduceRegion(
            reducer=ee.Reducer.sum(),
            geometry=ee.Geometry.Polygon(
                [[-180, 75], [50, 75], [50, 14], [-180, 14]], None, False
            ),
            crs=crs,
            crsTransform=crsTransform,
            maxPixels=1e13,
            tileScale=2,
        )
        .get("area")
    )
    feature = feature.set("area_inHa", areaBiome)
    return feature


biomesList = ee.List.sequence(1, 14)
diffInBiomass_Biomes = ee.FeatureCollection(biomesList.map(sumDiffInBiomass))
diffInBiomass_BiomesDF = ee.data.computeFeatures(
    {"expression": diffInBiomass_Biomes, "fileFormat": "PANDAS_DATAFRAME"}
)
diffInBiomass_BiomesDF.set_index("BiomeNr", inplace=True)
diffInBiomass_BiomesDF["diffInBiomass_0_1"] / diffInBiomass_BiomesDF["area_inHa"]

clf = ee.Classifier.smileRandomForest(**bestFits.iloc[0]["parameters"]).setOutputMode(
    "REGRESSION"
)
listOfFCs
log = ee_cross_val_predict(clf, listOfFCs[0], cP, features)
normal = ee_cross_val_predict(clf, listOfFCs[0], "prod_increase", features)

log["_foldID"]
log["prod_increase_log"]

test = listOfFCs[0].download()
test.sort_values("foldID")

from sklearn.metrics import r2_score

# r2_score(log['prod_increase_log'], log['_foldID'])
r2_score(np.exp(log["prod_increase_log"]) - 1, np.exp(log["_foldID"]) - 1)
r2_score(normal["prod_increase"], normal["_foldID"])


plt.scatter(test["prod_increase"], np.exp(log["prod_increase_log"]))
plt.show()

# ee.batch.Export.table.toAsset(
#     collection = ee.FeatureCollection(diffInBiomass_Biomes),
#     description = 'diffInBiomass_Biomes',
#     assetId = project + '/diffInBiomass_Biomes'
# ).start()


########################################################################################################################
# ~~~ INSPECTION ~~~ #
# This includes downloading the classifiers, calculating SHAP values and visualising them.
########################################################################################################################

### ~~~ Download the best classifiers ~~~ ###
# Get the models locally
t_start = time.time()
listOfLocalClfs = []
progress_bar = tqdm(total=len(listOfLocalClfs), desc="Download the classifiers")
for bootstrappedClf in listOfTrainedClfs:
    listOfLocalClfs.append(eeToSklearn(bootstrappedClf))
    progress_bar.update(1)
t_end = time.time()
print(f"The conversion took {round(t_end - t_start, 2)} seconds.")


# saveModels(listOfLocalClfs, "../output/models")
localModels = loadModels("../output/models")
model = localModels[0][0]

# with Kernel SHAP
shapExplainer = shap.Explainer(rf_exp, X_test)
shapObject = shapExplainer(X_test)
shap.summary_plot(
    shapObject.values, shapObject.data, features, show=True, plot_size=[15, 6]
)
shap.dependence_plot(
    "per_non_native", shapObject.values, X_test, interaction_index=1, show=True
)


base_value_log = shapObject_log.base_values
original_base_value = np.exp(base_value_log)
approx_shap_values = shapObject_log.values * original_base_value

np.sum(approx_shap_values, axis=1) + original_base_value[0]
np.exp(model.predict(X_test))

shap.dependence_plot(
    "per_non_native", approx_shap_values, X_test, interaction_index=1, show=True
)
shap.dependence_plot(
    "per_non_native", shapObject.values, X_test, interaction_index=1, show=True
)


shap.summary_plot(
    shapObject.values, shapObject.data, features, show=True, plot_size=[15, 6]
)
shap.dependence_plot(
    "per_non_native", shapObject.values, X_test, interaction_index=1, show=True
)

np.sum(shapObject.values, axis=1) + shapObject.base_values


# ### ~~~ Calculate the SHAP values ~~~ ###
X_test = data[data["outlier_99_9"] == 0][features]
listOfSHAPs = []
for ensemble in localModels:
    # Calculate the SHAP values for each model in the ensemble
    listOfShapExplainers = [
        fasttreeshap.TreeExplainer(model, algorithm="auto", n_jobs=-1)
        for model in ensemble
    ]
    listOfShapValues = [
        shap_explainer(X_test) for shap_explainer in listOfShapExplainers
    ]
    # Get the mean of the SHAP values for each ensemble model
    listOfValues = [shap_values.values for shap_values in listOfShapValues]
    listOfBaseValues = [shap_values.base_values for shap_values in listOfShapValues]
    shap_values_mean = sum(listOfValues) / len(listOfValues)
    shap_base_values_mean = sum(listOfBaseValues) / len(listOfBaseValues)
    shapObject = listOfShapValues[0]
    shapObject.values = shap_values_mean
    shapObject.base_values = shap_base_values_mean
    shapObject.columns = features
    listOfSHAPs.append(shapObject)

# Save to local file
with open("../output/listOfShapValues.pkl", "wb") as f:
    pickle.dump(listOfSHAPs, f)

# Compute the mean and std error across all the bootstrapped samples
listOfValues = [shap_values.values for shap_values in listOfSHAPs]
listOfBaseValues = [shap_values.base_values for shap_values in listOfSHAPs]
shap_values_mean = sum(listOfValues) / len(listOfValues)
shap_values_stdError = np.std(listOfValues, axis=0, ddof=1) / np.sqrt(len(listOfValues))
shap_base_values_mean = sum(listOfBaseValues) / len(listOfBaseValues)
shap_base_values_stdError = np.std(listOfBaseValues, axis=0, ddof=1) / np.sqrt(
    len(listOfBaseValues)
)
shapObject = listOfSHAPs[0]
shapObject.values, shapObject.values_stdError = shap_values_mean, shap_values_stdError
shapObject.base_values, shapObject.base_values_stdError = (
    shap_base_values_mean,
    shap_base_values_stdError,
)
shapObject.columns = features

with open("../output/shapObject.pkl", "wb") as f:
    pickle.dump(shapObject, f)


with open("../output/shapObject.pkl", "rb") as f:
    shapObject = pickle.load(f)

# Make plots
import statsmodels.api as sm

biomes = list(
    [
        "Tropical and subtropical moist broadleaf forests",
        "Tropical and subtropical dry broadleaf forests",
        "Tropical and subtropical coniferous forests",
        "Temperate broadleaf and mixed forests",
        "Temperate conifer forests",
        "Boreal forests or taiga",
        "Tropical and subtropical grasslands, savannas, and shrublands",
        "Temperate grasslands, savannas, and shrublands",
        "Flooded Grasslands and Savannas",
        "Montane grasslands and shrublands",
        "Tundra",
        "Mediterranean forests, woodlands, and scrub",
        "Deserts and xeric shrublands",
        "Mangroves",
    ]
)
for b in [1, 4, 5, 6, 8, 11, 12]:
    X_test = data[data["outlier_99_9"] == 0][features + ["Resolve_Biome"]]
    X_test.reset_index(inplace=True, drop=True)
    X_test.fillna(0, inplace=True)
    biome = b
    indices = X_test[X_test["Resolve_Biome"] == biome].index
    shap_values_exteded = np.hstack(
        [shapObject.values, np.zeros((shapObject.values.shape[0], 1))]
    )

    # Take out 0 and 1 per_non_native
    # q20 = X_test.loc[indices]['biomass_ha'].quantile(0.2)
    # X_test['lowestBiomass'] = data['biomass_ha'].apply(lambda x: 1 if x < q20 else 0)
    X_test["lowestBiomass"] = data["biomass_ha"].apply(lambda x: 1 if x < 100 else 0)
    # Remove 0 and 1 invasion
    indices = np.setdiff1d(
        indices,
        X_test[(X_test["per_non_native"] == 0) | (X_test["per_non_native"] == 1)].index,
    )
    # Remove smallest 20% of biomass
    indices = np.setdiff1d(indices, X_test[X_test["lowestBiomass"] == 1].index)
    X_test.drop(columns=["lowestBiomass"], inplace=True)

    # shapObject_new = shapObject
    # shapObject_new.base_values = shapObject.base_values[:,0]
    # objshap_new = shapObject_new
    #
    # # Plot shap values of per_non_native vs biomass and color by per_non_native
    # plt.scatter(X_test.loc[indices]['biomass_ha'], np.exp(shap_values_exteded[indices])[:,7], c=X_test.loc[indices]['per_non_native'], cmap='viridis', alpha=0.6, s=5)
    # plt.xlim(0, 400)
    # plt.colorbar()
    # plt.axline((1, 1), slope=0, ls="--", c=".3")
    # plt.show()
    #

    shap.dependence_plot(
        "per_non_native",
        np.exp(shap_values_exteded[indices]),
        X_test.loc[indices],
        interaction_index=0,
        show=False,
    )
    plt.axline((1, 1), slope=0, ls="--", c=".3")
    plt.title("Biome " + str(biome) + " - " + biomes[b - 1])

    y = np.exp(shap_values_exteded[indices][:, 7])
    x = X_test.loc[indices]["per_non_native"].values
    frac = 0.2  # Fraction of data used for local smoothing (0.2 means 20% of data used for each local regression)
    y_loess = sm.nonparametric.lowess(y, x, frac=frac, it=3)  # `it=3` for robustness
    x_sorted = np.sort(y_loess[:, 0])
    y_smoothed = y_loess[:, 1][np.argsort(y_loess[:, 0])]
    plt.plot(x_sorted, y_smoothed, "b-", label="LOESS Smoothed Line")
    plt.show()


shap.summary_plot(
    shapObject.values, shapObject.data, shapObject.columns, show=True, plot_size=[15, 6]
)


X_test = data[data["outlier_99_9"] == 0][features + ["Resolve_Biome"]]
X_test.drop(columns=["BesnardEtAl_ForestAge_TC000"], inplace=True)

test = shapObject
test.values[:, features.index("per_non_native")] = (
    np.exp(test.values[:, features.index("per_non_native")]) - 1
)
shap.dependence_plot(
    "per_non_native", test.values, X_test, interaction_index=1, show=False
)
x = X_test["per_non_native"].values
y = test.values[:, features.index("per_non_native")]
import statsmodels.api as sm

frac = 0.2  # Fraction of data used for local smoothing (0.2 means 20% of data used for each local regression)
y_loess = sm.nonparametric.lowess(y, x, frac=frac, it=3)  # `it=3` for robustness
# Extract smoothed x and y values
x_sorted = np.sort(y_loess[:, 0])
y_smoothed = y_loess[:, 1][np.argsort(y_loess[:, 0])]

# Plot LOESS curve
plt.plot(x_sorted, y_smoothed, "b-", label="LOESS Smoothed Line")
plt.axline((0, 0), slope=0, ls="--", c=".3")
plt.show()


degree = 3
z = np.polyfit(x, y, degree)
p = np.poly1d(z)
x_sorted = np.sort(x)
y_trend = p(x_sorted)
num_bootstrap = 1000
y_preds = np.zeros((num_bootstrap, len(x_sorted)))
for i in range(num_bootstrap):
    sample_idx = np.random.choice(
        len(x), len(x), replace=True
    )  # Resampling with replacement
    x_sampled, y_sampled = x[sample_idx], y[sample_idx]
    z_sampled = np.polyfit(x_sampled, y_sampled, degree)
    p_sampled = np.poly1d(z_sampled)
    y_preds[i, :] = p_sampled(x_sorted)
lower_bound = np.percentile(y_preds, 2.5, axis=0)
upper_bound = np.percentile(y_preds, 97.5, axis=0)
plt.plot(x_sorted, y_trend, "b--", label="Polynomial Trendline")
plt.fill_between(
    x_sorted, lower_bound, upper_bound, color="blue", alpha=0.2, label="95% CI"
)
plt.axline((0, 0), slope=0, ls="--", c=".3")
plt.show()

from sklearn.metrics import r2_score


def adjusted_r2(y_true, y_pred, p):
    """Calculate Adjusted R²: p is the degree of the polynomial"""
    n = len(y_true)
    r2 = r2_score(y_true, y_pred)
    return 1 - ((1 - r2) * (n - 1) / (n - p - 1))


degree_2 = 2
degree_3 = 3
degree_4 = 4

z2 = np.polyfit(x, y, degree_2)
p2 = np.poly1d(z2)
y_pred_2 = p2(x)

z3 = np.polyfit(x, y, degree_3)
p3 = np.poly1d(z3)
y_pred_3 = p3(x)

z4 = np.polyfit(x, y, degree_4)
p4 = np.poly1d(z4)
y_pred_4 = p4(x)

# Compute Adjusted R²
adj_r2_2 = adjusted_r2(y, y_pred_2, degree_2)
adj_r2_3 = adjusted_r2(y, y_pred_3, degree_3)
adj_r2_4 = adjusted_r2(y, y_pred_4, degree_4)

print(f"Adjusted R² for Poly 2: {adj_r2_2:.4f}")
print(f"Adjusted R² for Poly 3: {adj_r2_3:.4f}")
print(f"Adjusted R² for Poly 3: {adj_r2_4:.4f}")


### test
mask = shapObject.values[:, features.index("per_non_native")] < -0.005
indices = np.where(mask)[0]

a = data.iloc[indices]["plot"]
a.to_clipboard(index=False)


### ~~~ Map the invasion severity ~~~ ###


### ~~~ Get which species is invasive per grid cell ~~~ ###


# need to save the explain tree directly on the object

# listOfTrainedClfs[7].classifiers_[2][0].explain().getInfo()
# listOfTrainedClfs[1].classifiers_[0][0].explain().getInfo()
#
#
# with open('parrot.pkl', 'rb') as f:
#     listOfTrainedClfs = pickle.load(f)


# # listOfLocalClfs = eeToSklearn(trainedClf.classifiers_) #900 seconds


# # Save and reload the models
# saveModels(listOfLocalClfs, "../output/models")
# localModels = loadModels("../output/models")

# ### ~~~ Calculate the SHAP values ~~~ ###
# listOfShapExplainers = [fasttreeshap.TreeExplainer(model, algorithm="auto", n_jobs=-1) for ensembles in localModels for model in ensembles]
# X_test = data[data['outlier_99_9'] == 0][features].sample(10000)
# listOfShapValues = [shap_explainer(X_test) for shap_explainer in listOfShapExplainers]
# # Need to combine the SHAP values from the different bootstrapped samples
# with open('listOfShapValues.pkl', 'wb') as f:
#     pickle.dump(listOfShapValues, f)

# # Group ensemble members
# n = len(localModels[0])
# def group_elements(lst, n=n):
#     return [lst[i:i+n] for i in range(0, len(lst), n)]
# listOfShapValues_grouped = group_elements(listOfShapValues)

# # Combine the SHAP values for each ensemble model
# listOfShaps = []
# for ensembleModel in listOfShapValues_grouped:
#     listOfValues = [shap_values.values for shap_values in ensembleModel]
#     listOfBaseValues = [shap_values.base_values for shap_values in ensembleModel]
#     shap_values_mean = sum(listOfValues) / len(listOfValues)
#     shap_base_values_mean = sum(listOfBaseValues) / len(listOfBaseValues)
#     shapObject = ensembleModel[0]
#     shapObject.values = shap_values_mean
#     shapObject.base_values = shap_base_values_mean
#     shapObject.columns = features
#     listOfShaps.append(shapObject)

# # Compute the mean and std error across all the bootstrapped samples
# listOfValues = [shap_values.values for shap_values in listOfShaps]
# listOfBaseValues = [shap_values.base_values for shap_values in listOfShaps]
# shap_values_mean = sum(listOfValues) / len(listOfValues)
# shap_values_stdError = np.std(listOfValues, axis=0, ddof=1) / np.sqrt(len(listOfValues))
# shap_base_values_mean = sum(listOfBaseValues) / len(listOfBaseValues)
# shap_base_values_stdError = np.std(listOfBaseValues, axis=0, ddof=1) / np.sqrt(len(listOfBaseValues))
# shapObject = listOfShaps[0]
# shapObject.values = shap_values_mean
# shapObject.base_values = shap_base_values_mean
# shapObject.columns = features
# shap.summary_plot(shapObject.values, shapObject.data, shapObject.columns, show = True, plot_size=[15,6])

# shap.dependence_plot('per_non_native', shapObject.values, X_test, interaction_index=1, show=False)
# plt.axline((0, 0), slope=0, ls="--", c=".3")
# plt.show()


# ########################################################################################################################
# # ~~~ Causal Effects ~~~ #
# ########################################################################################################################

# from econml.solutions.causal_analysis import CausalAnalysis
# ca = CausalAnalysis(
#     feature_inds=features,
#     categorical=[],
#     heterogeneity_inds=None,
#     classification=False,
#     nuisance_models="automl",
#     heterogeneity_model="forest",
#     n_jobs=-1,
#     random_state=123,
# )

# d = pd.read_csv(a[0])
# d = d[features + [cP]].dropna()
# X, y = d[features], d[cP]
# ca.fit(X, y)
# global_sum = ca.global_causal_effect(alpha=0.05)
# global_sum
# local_sum = ca.local_causal_effect(X)
# local_sum[local_sum['p_value'] < 0.05]

# import matplotlib.pyplot as plt
# ca.plot_heterogeneity_tree(
#     X, 'per_non_native', max_depth=3, min_impurity_decrease=1e-7
# )
# plt.savefig('/Users/Thomas/Desktop/heterogeneity_tree.png', dpi=600)
# plt.show()


# data = pd.read_csv('/Users/Thomas/Desktop/data.csv')
# dat = data.sample(10000)
# features = [
#     'BesnardEtAl_ForestAge_TC000',
#     'CHELSA_BIO_Annual_Mean_Temperature',
#     'CHELSA_BIO_Annual_Precipitation',
#     'LiangEtAl_Richness',
#     'NASA_ForestCanopyHeight',
#     'SoilGrids2_Nitrogen',
#     'SoilGrids2_OrganicCarbonStock',
#     'per_non_native',
#     'biomass_ha',
#     'year_avg']

# x_train = dat[features]
# y_train = dat[cP]
# ca.fit(x_train, y_train)
# global_sum = ca.global_causal_effect(alpha=0.05)
# global_sum

# # check for differences in the local effect based on temperature
# hot = dat[dat['CHELSA_BIO_Annual_Mean_Temperature'] > 150][features]
# cold = dat[dat['CHELSA_BIO_Annual_Mean_Temperature'] < 150][features]
# hot_effect = ca.local_causal_effect(hot)
# cold_effect = ca.local_causal_effect(cold)

# hot_effect[hot_effect.index.get_level_values('feature') == 'per_non_native'].mean()
# cold_effect[cold_effect.index.get_level_values('feature') == 'per_non_native'].mean()


# # Use a DMLOrthoForest to estimate the heterogeneous treatment effect
# y = dat[cP]
# T = dat['per_non_native']
# X = dat['CHELSA_BIO_Annual_Mean_Temperature']
# W = dat[features].drop(columns=['CHELSA_BIO_Annual_Mean_Temperature','per_non_native'])
# from econml.orf import DMLOrthoForest
# from sklearn.ensemble import RandomForestRegressor
# est = DMLOrthoForest(model_T=RandomForestRegressor(),model_Y=RandomForestRegressor())
# est.fit(y.values.ravel(), T=T.values.ravel(), X=X.to_frame(), W=W)
# min_temp = -33
# max_temp = 260
# delta = (max_temp - min_temp) / 100
# X_test = np.arange(min_temp, max_temp + delta - 0.001, delta).reshape(-1, 1)
# treatment_effects = est.const_marginal_effect(X_test)
# te_upper, te_lower = est.const_marginal_effect_interval(X_test)

# plt.figure(figsize=(15, 5))
# plt.plot(X_test.flatten(), treatment_effects, label="Productivity Elasticity")
# plt.fill_between(X_test.flatten(), te_lower, te_upper, label="95% BLB CI", alpha=0.3)
# plt.xlabel('Temperature')
# plt.ylabel('Productivity Elasticity')
# plt.legend()
# plt.title("Productivity Elasticity vs Temperature")
# plt.show()


# dat_test = data[~data.index.isin(dat.index)].sample(10000)[features]

# import matplotlib.pyplot as plt
# ca.plot_heterogeneity_tree(
#     dat_test, 'per_non_native', max_depth=2, min_impurity_decrease=1e-7
# )
# plt.savefig('/Users/Thomas/Desktop/heterogeneity_tree.png', dpi=300)

# from econml.dml import LinearDML
# from econml.orf import DMLOrthoForest
# est = DMLOrthoForest()
# dat = data.sample(1000)
# est.fit(Y=dat[cP], T=dat['per_non_native'], X=dat[features])
# est.effect()
# est.effect_interval()
# X_test = np.array(list(product(np.arange(0, 1, 0.01))))
# plt.scatter(dat['per_non_native'], est.effect_inference(dat[features]), label='ForestDML')
# plt.show()

# est.effect_inference()


# clust = shap.utils.hclust(data[features], data[cP], linkage="single")
# fig = shap.plots.bar(s, clustering=clust, clustering_cutoff=0.8, show=False)
# _, h = plt.gcf().get_size_inches()
# plt.gcf().set_size_inches(h*5, h)
# plt.show()

# e = shap.Explainer(localModels[0], X_test.iloc[0:35,:])
# s = e(X_test.iloc[0:35,:])
# shap.plots.bar(s, clustering=clust, clustering_cutoff=0.2)


# shap.dependence_plot('per_non_native', shap_values.values, X_test, interaction_index=1, show=False)
# plt.axline((0, 0), slope=0, ls="--", c=".3")
# plt.show()


# # ended here
# dat = data
# dat = dat[dat['relProd_log1p'] < dat['relProd'].quantile(0.999)]
# X_fit = dat[features]
# y_fit = dat['relProd_log1p']
# clf = RandomForestRegressor(n_estimators=50, min_samples_leaf=5, n_jobs=-1, max_features='sqrt').fit(X_fit, y_fit)
# from sklearn.model_selection import cross_val_predict
# y_pred = cross_val_predict(clf, X_fit, y_fit)
# r2_score(y_fit, y_pred)
# ObsVsPredDisplay(pd.Series(y_fit), pd.Series(y_pred), norm=True)
# ResidualsDisplay(pd.Series(y_fit), pd.Series(y_pred), norm=True)

# ResidualsDisplay(df['obs'], df['pred'], norm=True)

# d = data
# d = d[d['outlier_99_9'] == 0]
# X = d[features + ['plot_age']]
# y = d[cP]
# clf = RandomForestRegressor(n_estimators=50, min_samples_leaf=5, n_jobs=-1, max_features='sqrt').fit(X, y)
# from sklearn.model_selection import cross_val_predict
# y_pred = cross_val_predict(clf, X, y)
# from sklearn.metrics import r2_score
# r2_score(y, y_pred)

# exp = fasttreeshap.TreeExplainer(clf, algorithm="auto", n_jobs=-1)
# explainer = shap.Explainer(clf)
# shap_values = explainer(X)


# X_test = X.sample(1000)
# shapValues = exp(X_test)
# shapValues.columns = features + ['plot_age']
# shap_values = shapValues
# clust = shap.utils.hclust(X, y, linkage="single")
# shap.plots.bar(shapValues, clustering=clust, clustering_cutoff=1)


# b.hist(bins=80)
# plt.show()
# a = df['obs'] - df['pred']
# a.hist(bins=500)
# plt.xlim(-0.2,0.2)
# plt.show()

# dat.relProd_log1p.hist(bins=30)
# dat.relProd.hist(bins=30)
# plt.show()

# shap_values = combineShapValues(listOfShapValues, listOfColNames)

# def combineShapValues(listOfShapValues, listOfColNames):
#     # Save the SHAP object structure
#     shap_values = listOfShapValues[0]

#     # Extracting relevant information from each Explanation object
#     values_list = [shap_values.values for shap_values in listOfShapValues]
#     base_values_list = [shap_values.base_values for shap_values in listOfShapValues]
#     data_list = [shap_values.data for shap_values in listOfShapValues]

#     # Concatenate information into each one np.array
#     values = np.concatenate(values_list, axis=0)
#     base_values = np.concatenate(base_values_list, axis=0)
#     data = np.concatenate(data_list, axis=0)

#     # Add the information to the SHAP object
#     shap_values.values = values
#     shap_values.base_values = base_values
#     shap_values.data = data
#     shap_values.columns = listOfColNames[0]

#     return shap_values


# # Check the shap dependence plot for non_native
# shap.summary_plot(shap_values.values, shap_values.data, shap_values.columns, show = True, plot_size=[15,6])
# shap.dependence_plot('per_non_native', shap_values.values, X_test, interaction_index=0, show=False)
# plt.axline((0, 0), slope=0, ls="--", c=".3")
# plt.show()


# ########################################################################################################################
# # ~~~ MODEL VALIDATION ~~~ #
# # This includes displaying the observed vs predicted values, checking the bootstrap convergence and
# # computing the area of applicability.
# ########################################################################################################################

# ### ~~~ Plot validation statistics ~~~ ###
# listOfCVPredictions = [ee_cross_val_predict(clf, fc, 'log_relProd', features) for clf, fc in zip(listOfClfs, listOfFCs)]
# listOfCVPreds = []
# for cvPred in listOfCVPredictions:
#     cvPred['obs'] = np.exp(cvPred['log_relProd']) - 1
#     cvPred['pred'] = np.exp(cvPred['_foldID']) - 1
#     listOfCVPreds.append(cvPred)
# # Plot the validation statistics
# for _, df in enumerate(listOfCVPreds):
#     ObsVsPredDisplay(df['obs'], df['pred'], p = 0.999, norm=True, savePlots="../figures", i=str(_+1).zfill(len(str(len(listOfCVPreds)))))


# df['obs'] = np.exp(df['relProd_log1p']) - 1
# df['pred'] = np.exp(df['_foldID']) - 1

# # calculate r2
# from sklearn.metrics import r2_score
# r2_score(df['obs'], df['pred'])
# r2_score(df['relProd_log1p'], df['_foldID'])
# ObsVsPredDisplay(df['obs'], df['pred'], p = 0.999, norm=True)
# ObsVsPredDisplay(df['relProd_log1p'], df['_foldID'], p = 0.999, norm=True)

# ResidualsDisplay(df['obs'], df['pred'], norm=True)


# ### ~~~ Check bootstrap convergence ~~~ ###
# # Define the image to across which to predict
# imageToPredict = composite.addBands([
#     ee.Image.random().multiply(100).round().divide(100).rename('per_non_native'),
#     CrowtherLabComposite.select('EsaCci_AboveGroundBiomass').rename('biomassha'),
#     ee.Image.constant(2010).rename('year_avg')
# ]).select(features).updateMask(predictionArea)
# # Plot the convergence
# BootstrapConvergenceDisplay(clfs = localModels,
#                          imageToPredict = imageToPredict,
#                          mask = predictionArea,
#                          backtransform = 'exp(x)',
#                          seed = 42,
#                          savePlots="../figures")


# ### ~~~ Compute Area of Applicability ~~~ ###
# aoa = AreaOfApplicability(
#     X=,
#     fc=listOfFCs[0].select(features + ['foldID']))
#     # clf=listOfTrainedClfs[0],
#     # method='waywiser')
# aoa.getInfo()

# # Export the image
# ee.batch.Export.image.toAsset(
#     image=image,
#     description='AOA_ww',
#     assetId=project + '/AOA_ww',
#     crs=crs,
#     crsTransform=crsTransform,
#     region=ee.Geometry.Polygon([[[-180, 88], [180, 88], [180, -88], [-180, -88]]], None, False),
#     maxPixels=1e13
# ).start()


# # Sample the image at a location at -92.91, 37.08
# point = ee.Geometry.Point(-92.91, 37.08)
# feature = ee.FeatureCollection(ee.Feature(point))
# image.reduceRegions(feature, ee.Reducer.first(), 1000).getInfo()


# # Area of applicability per non_inv
# # How much biomass loss / gain for 20% inv
# # + by sampled countries and biome type
# # Calculate all shap values + colour by biome
# # Have more than one point per plot in the data


# sampled_data = pd.read_csv('/Users/Thomas/Projects/InvasiveSpeciesInfluence/data/bootstrappedSamples/foldAssignment_001.csv')

# sampled_data = sampled_data.sample(frac=1, random_state=42)
# sampled_data['relProd'] = sampled_data['productivity.ha'] / sampled_data['biomass.ha']
# sampled_data = sampled_data[sampled_data['relProd'] < sampled_data['relProd'].quantile(0.999)]
# sampled_data['relProd'] = np.log(sampled_data['relProd'])
# # ind = sampled_data.groupby('plot')['year'].idxmax()
# # sampled_data = sampled_data.loc[ind]

# # sampled_data = sampled_data[sampled_data['per_non_native'] == 0]

# # Remove outliers (>99.9%) in productivity
# # sampled_data = sampled_data[sampled_data['relProd'] < sampled_data['relProd'].quantile(0.975)]


# X = sampled_data[bands + ['per_non_native', 'biomass.ha', 'year']]#, 'sp_richness', 'biomass.ha']]
# # y = sampled_data['productivity.ha'] / sampled_data['biomass.ha']
# y = sampled_data['relProd']

# from sklearn.ensemble import RandomForestRegressor
# from sklearn.model_selection import cross_validate
# from sklearn.model_selection import LeaveOneGroupOut
# from sklearn.metrics import r2_score

# # a = cross_val_score(RandomForestRegressor(n_estimators=10, n_jobs=-1), X, y, scoring='r2')
# c = cross_validate(RandomForestRegressor(n_estimators=100, min_samples_leaf=5, n_jobs=-1, max_features='sqrt'), X, y, cv=LeaveOneGroupOut().split(X, y, groups=sampled_data['foldID']), scoring='r2', return_estimator=True, return_indices=True)
# # c = cross_validate(RandomForestRegressor(n_estimators=100, n_jobs=-1), X, y, scoring='r2', return_estimator=True, return_indices=True)
# preds, obs, idx = [], [], []
# for _, ce in enumerate(c['estimator']):
#     preds.append(ce.predict(X.iloc[c['indices']['test'][_]]))
#     obs.append(y.iloc[c['indices']['test'][_]])
#     idx.append(c['indices']['test'][_])
# preds = [item for sublist in preds for item in sublist]
# obs = [item for sublist in obs for item in sublist]
# # preds = [10**(item) for sublist in preds for item in sublist]
# # obs = [10**(item) for sublist in obs for item in sublist]
# idx = [item for sublist in idx for item in sublist]
# r2_score(obs, preds)
# # 0.288 just bands
# # 0.34 with species richness
# # 0.45 with biomass

# # 0.05 with 99.9% quantile
# # 0.09 with 99% quantile
# # 0.14 with 97.5% quantile
# # 0.185 with 97.5% quantile and biomass data from df
# # 0.182 with 97.5% quantile and biomass and species richness data from df
# # 0.166 with 97.5% quantile and only inside forests as prediction mask
# # 0.164 with 97.5% quantile and only inside forests as prediction mask with max 0.2 per fold
# # 0.17 with only unique plots, 97.5% quantile, whole prediction plane

# # within sampled_data count the number of times a plot is sampled, add this as a new column so that
# # every plot has the number of times the plot is in the df
# # then use this as a weight in the random forest regressor
# sampled_data['weight'] = sampled_data.groupby('plot')['plot'].transform('count')
# sampled_data['multiplePlots'] = 0
# sampled_data.loc[sampled_data['weight'] > 1, 'multiplePlots'] = 1


# X.rename(columns={'biomass.ha':'biomass'}, inplace=True)
# clf = RandomForestRegressor(n_estimators=100, min_samples_leaf=5, n_jobs=-1, max_features='sqrt').fit(X,y)
# r2_score(clf.predict(X), y)
# # from scipy.stats import gaussian_kde
# # xy = np.vstack([clf.predict(X), y])
# # z = gaussian_kde(xy)(xy)
# # idx = z.argsort()
# # plt.scatter(clf.predict(X), y, color='black')
# # plt.scatter(preds, obs, color='black')
# a = plt.scatter(preds, obs, c=sampled_data['year'], s=5)
# plt.axline((0, 0), slope=1, ls="--", c=".3")
# # plt.legend(handles=a.legend_elements()[0], labels=['Single plot', 'Multiple plots'])
# # ax = plt.gca()
# # ax.set_xlim([0, 0.6])
# # ax.set_ylim([0, 0.6])
# plt.show()


# plt.scatter(sampled_data['year'], y, color='black')

# sampled_data.columns

# fc = ee.FeatureCollection('projects/crowtherlab/t3/EffectsOfInvasion/bootstrappedSamples/foldAssignment_001').map(lambda f: f.set('relProd', f.getNumber('productivityha').divide(f.getNumber('biomassha'))))

# b = ['BesnardEtAl_ForestAge_TC000',
#  'CHELSA_BIO_Annual_Mean_Temperature',
#  'CHELSA_BIO_Annual_Precipitation',
#  'LiangEtAl_Richness',
#  'NASA_ForestCanopyHeight',
#  'SoilGrids2_OrganicCarbonStock',
#  'SoilGrids2_CationExchangeCapacity',
#  'per_non_native',
#  'biomassha',
#  'year']
# eeClf = ee.Classifier.smileRandomForest(numberOfTrees=100, seed=42, minLeafPopulation=5, bagFraction=1).setOutputMode('REGRESSION').train(fc, 'relProd', b)
# ee.batch.Export.classifier.toAsset(eeClf, 'Lalasia_Clf', 'users/laubert/Lalasia_Clf').start()


# import fasttreeshap
# import shap
# shap_explainer = fasttreeshap.TreeExplainer(clf, algorithm="auto", n_jobs=-1)
# X_test = X.sample(500)
# shap_values = shap_explainer(X_test)
# shap.summary_plot(shap_values.values, shap_values.data, X.columns, show = True, plot_size=[15,6])
# # Check the shap dependence plot for non_native
# shap.dependence_plot('per_non_native', shap_values.values, X_test, interaction_index=None, show=True)
# # plt.axline((0, 0), slope=0, ls="--", c=".3")
# plt.show()


# shap_values.values[0].sum() + shap_values.base_values[0], np.exp(shap_values.values)[0].prod() * np.exp(shap_values.base_values)[0]
# clf.predict(X_test)[0], np.exp(clf.predict(X_test)[0])


# # Check the shap dependence plot for non_native
# shap.dependence_plot('per_non_native', shap_values.values, X_test, interaction_index=None, show=True)
# # plt.axline((0, 0), slope=0, ls="--", c=".3")
# plt.show()

# # Calculate the mean of the shap values for per_non_native for ever 0.1 steps of per_non_native
# shap_values = pd.DataFrame(shap_values.values, columns=X.columns)
# shap_values['per_non_native'] = X['per_non_native']
# shap_values['per_non_native'] = np.round(shap_values['per_non_native'],1)
# shap_values.groupby('per_non_native').mean()


# first = np.array([ 0.08065482,  0.0180626 , -0.42749253, -0.30081868, -0.22224896])
# wRichnessAndBiomass = np.array([0.52373591, 0.85351912, 0.82878766, 0.71750026, 0.49718515])
# wBiomass = np.array([0.52217048, 0.85278333, 0.84204737, 0.75193997, 0.5019134 ])
# wRichness = np.array([ 0.15151503,  0.01180959, -0.3332025 , -0.68741946, -0.14162492])
# predictingRelativeProdChange = np.array([-1.61144419, -0.76932931, -1.08649883,  0.0385673 , -2.19370879])
# predictingRelativeProdChangeWRichness = np.array([-1.8392191 , -0.56724292, -0.3240892 ,  0.02875737, -0.27415158])

# # Make a scatter plot of y against per_non_native
# # plt.scatter(sampled_data['per_non_native'], sampled_data['productivity.ha'],  color='black')
# plt.scatter(sampled_data['per_non_native'], y,  color='black')
# plt.show()

# i = any(sampled_data['per_non_native'] > 0.5) and (sampled_data['per_non_native'] < 1)

# sampled_data['per_non_native'].loc[i].mean()

# ee.data.listAssets(project + '/gridSearchResults/')['assets']


# regr = linear_model.LinearRegression()
# regr.fit(x, y)

# # plot it as in the example at http://scikit-learn.org/
# plt.scatter(x, y,  color='black')
# plt.plot(x, regr.predict(x), color='blue', linewidth=3)
# plt.xticks(())
# plt.yticks(())
# plt.show()


#     #
#     #
#     # # Ingest into Google Earth Engine
#     # fc = geemap.geopandas_to_ee(listOfBootstrappedSamples[0])
#     # exportAsset(fc, 'Lalasia_BootstrappedSample_1', project)
#     #
#     # stratSamples = []
#     #
#     #
#     # # Separate the variables
#     # y = sampled_data['productivity']
#     # X = sampled_data[bands + ['per_non_native']].fillna(0)
#     #
#     # # Grid search over the hyperparameters
#     # hyperParameterGrid = {'max_features': [0.333, None],
#     #                       'max_samples': [0.5, 0.632, 0.8],
#     #                       'min_samples_leaf': [1, 5],
#     #                       'max_depth': [20, None]}
#     # clf = RandomForestRegressor(max_features='sqrt', max_samples=0.5, n_jobs=-1, random_state=42)
#     # clf.fit(X,y)
#     #
#     # g = GridSearchCV(clf, param_grid={'min_samples_leaf': [1, 5]}, scoring=rmse_scorer).fit(X,y)
#     # g.cv_results_
#     #
#     #
#     #
#     #
#     # # Get shap values
#     # predictionPoints = generate_ppoints(n=1000, type='random', mask=mask, crs=crs)
#     # predictionPoints_gdf = geopandas.GeoDataFrame(predictionPoints, geometry=geopandas.points_from_xy(predictionPoints[:,0], predictionPoints[:,1]), crs=crs).rename(columns = {0:'longitude', 1:'latitude'})
#     # sampled_pp = sampleData(composite, predictionPoints_gdf)
#     # sampled_pp['per_non_native'] = np.random.uniform(0,1,1000)
#     # sampled_pp = sampled_pp[bands + ['per_non_native']].fillna(0)
#     #
#     # shap_explainer = fasttreeshap.TreeExplainer(clf, algorithm="auto", n_jobs=-1)
#     # shap_values = shap_explainer(sampled_pp.sample(10))
#     # shap.summary_plot(shap_values.values, shap_values.data, X.columns, show = True, plot_size=[15,6])
#     #
#     #
#     #
#     #
#     #
#     # # gridSearch = GridSearchCV(clf, hyperParameterGrid, scoring='neg_mean_squared_error', cv=cv, n_jobs=-1, verbose=1).fit(X,y)
#     #
#     #
#     #
#     #     # a = geopandas.GeoDataFrame(predictionPoints, geometry=geopandas.points_from_xy(predictionPoints[:,0], predictionPoints[:,1]), crs=crs)
#     #     # # visualise the prediction points on a map
#     #     # map = sns.scatterplot(data=a, x=0, y=1, s=5)
#     #     # map.set(xlabel='Longitude', ylabel='Latitude')
#     #     # plt.figure(figsize=(8,4))
#     #     # figure = map.get_figure()
#     #     # figure.tight_layout()
#     #     # figure.show()
#     #
#     #
#     #
#     #
#     # # Get the decision trees, cast them to a GEE classifier
#     # from geemap import ml
#     # trees = ml.rf_to_strings(clf, X.columns, output_mode='REGRESSION', processes=os.cpu_count())
#     # ee_classifier = ml.strings_to_classifier(trees)
#     #
#     # classified = composite.addBands(ee.Image.constant(0.5).rename('per_non_native')).select(bands + ['per_non_native']).classify(ee_classifier)
#     # Map = geemap.Map(center=(37.75, -122.25), zoom=11)
#     # Map.addLayer(classified, {"min": 0, "max": 2, "palette": ['red', 'green', 'blue']})
#     # Map.save('/Users/Thomas/Desktop/folium.html')
#     #
#     #
#     # # Save the classifier
#     # saveClf = ee.batch.Export.classifier.toAsset(classifier=ee_classifier,
#     #                                    description='Lalasia_Clf_local2',
#     #                                    assetId='users/laubert/Lalasia_Clf_local2')
#     # saveClf.start()
#     #
#     #
#     #
#     #
#     #
#     #
#     #
#     # # Define data from GEE for now
#     # fc = ee.FeatureCollection('users/laubert/Lalasia_plot_level_invasive').sort('random').limit(1e4)
#     # sample = composite.select(bands).sampleRegions(collection=fc,
#     #                                                projection=CrowtherLabComposite.projection(),
#     #                                                tileScale=1,
#     #                                                geometries=True)
#     # sample = sample.map(lambda f: f.set('productivity/biomass',f.getNumber('productivity').divide(f.getNumber('biomass'))))
#     # # # Save the sample
#     # # exportSample = ee.batch.Export.table.toAsset(collection=sample,
#     # #                                      description='Lalasia_Sample',
#     # #                                      assetId='users/laubert/Lalasia_Sample')
#     # # exportSample.start()
#     #
#     # # Train a classifier
#     # # sample = ee.FeatureCollection('users/laubert/Lalasia_Sample')
#     # clf = ee.Classifier.smileRandomForest(numberOfTrees=100).setOutputMode('REGRESSION')\
#     #         .train(sample, 'productivity/biomass', bands + ['per_non_native'])
#     # # Save the classifier
#     # saveClf = ee.batch.Export.classifier.toAsset(classifier=clf,
#     #                                    description='Lalasia_Clf',
#     #                                    assetId='users/laubert/Lalasia_Clf')
#     # saveClf.start()
#     #
#     # # Get the decision trees
#     # ee.Classifier.load('users/laubert/Lalasia_Clf').explain().getInfo()
#     # ee.List(clf.explain().get('trees')).size().getInfo()
#     # clf_decisionTrees = list(ee.List(clf.explain().get('trees')).slice(51,70).getInfo())
#     #
#     # # Make local classifiers
#     # clf = RandomForestRegressor(n_estimators=len(clf_decisionTrees))
#     # estimators = []
#     # for tree_string in tree_strings:
#     #     tree = Tree(n_features, np.array([1], dtype=np.intp), 1)
#     #     tree.__setstate__(deserialize_tree_string(tree_string, feature_names_in_))
#     #     decisionTree = DecisionTreeRegressor()
#     #     decisionTree.tree_ = tree
#     #     decisionTree.n_outputs_ = n_outputs
#     #     estimators.append(decisionTree)
#     # clf.estimators_ = estimators
#     # clf.n_outputs_ = n_outputs
#     # clf.feature_names_in_ = feature_names_in_
#     # return clf
#     #
#     #
#     #
#     #
#     # listOfDecisionTrees = []
#     # for tree in clf_decisionTrees:
#     #     listOfDecisionTrees.append(ee.Feature(ee.Geometry.Point([0,0])).set('treeString',tree).set('nrOfClasses',1).set('nrOfOutputs',1))
#     # clf_fc = ee.FeatureCollection(listOfDecisionTrees)
#     # exportModel = ee.batch.Export.table.toAsset(collection=clf_fc,
#     #                                      description='Lalasia_Model',
#     #                                      assetId='users/laubert/Lalasia_Model')
#     # exportModel.start()
#     #
#     #


# # CrowtherLabComposite = ee.Image('projects/crowtherlab/Composite/CrowtherLab_Composite_30ArcSec')
# CrowtherLabComposite = ee.Image('users/crowtherlab/NutrientCyclingCourse/20220912_teachingComposite_10km')
# crs = 'EPSG:4326'
# # inoculation = pd.read_csv('/Users/Thomas/Desktop/Leland.csv')
# # inoculation = pd.read_csv('/Users/Thomas/GoogleDrive/CrowtherLab/Teaching/NutrientCycling/2024/Datasets/?CrowtherEtAl2019_NutrientEnrichment/NutrientEnrichment.csv')
# # inoculation = pd.read_csv('/Users/Thomas/GoogleDrive/CrowtherLab/Teaching/NutrientCycling/2024/Datasets/TerrerEtAl2021_eCO2inSoil/SoilCO2.csv')
# inoculation = pd.read_csv('/Users/Thomas/GoogleDrive/CrowtherLab/Teaching/NutrientCycling/2024/Datasets/AverillEtAl2022_MicrobiomeInoculation/MicrobialInoculation_new.csv')
# # inoculation = pd.read_csv('/Users/Thomas/GoogleDrive/CrowtherLab/Teaching/NutrientCycling/2024/Datasets/Leland_ForestRestoration/AssistedRegeneration.csv')

# inoculation = GeoDataFrame(inoculation, geometry=points_from_xy(inoculation['longitude'], inoculation['latitude']), crs=crs)
# ul = inoculation[['latitude', 'longitude','geometry']].drop_duplicates()

# # Get the data
# sd = sampleData(CrowtherLabComposite, ul)
# dat = GeoDataFrame(sd.merge(inoculation, on='geometry', how='left'), crs=crs)

# bands = [
#   'CHELSA_BIO_Annual_Mean_Temperature',
#   'CHELSA_BIO_Annual_Precipitation',
#   'CMS_SoilRespiration_mean',
#   'EarthEnvTopoMed_Elevation',
#   'GlobBiomass_AboveGroundBiomass',
#   'MODIS_EVI',
#   'MODIS_NDVI',
#   'CrowtherLab_Mycorrhizal_EM_Proportion_downsampled100km',
#   'CrowtherLab_RootMassFraction',
#   'CSP_Global_Human_Modification',
#   'EarthEnvTexture_Shannon_Index',
#   'EarthEnvTopoMed_Slope',
#   'GFAD_FractionOfRegrowthForest_downsampled50km',
#   'SG_Clay_Content_015cm',
#   'SG_Soil_pH_H2O_000cm',
#     'PFT',
#     'disturbanceLevel',
# ]

# dat = dat.replace([np.nan, -np.inf], np.nan).dropna(subset=bands, how="all")
# # dat['log_mean_rate_Mg_C_ha_a'] = np.log(dat['mean_rate_Mg_C_ha_a'] + 1)

# # dat = dat[dat['carbon_sequenstration_Mg_C_ha_a'] < 5]
# dat.dropna(subset=bands, how="any", inplace=True)


# # dat = dat[dat['carbon_sequestration_Mg_C_ha_a'] < 12]
# X = dat[bands]
# y = dat['RR']


# from sklearn.ensemble import RandomForestRegressor
# c = RandomForestRegressor(n_estimators=1000)
# from sklearn.model_selection import GridSearchCV
# g = GridSearchCV(c, cv=10, param_grid={'min_samples_leaf': [1, 3],
#                             'max_features': ['sqrt', 'log2']
#                             }, scoring='r2').fit(X,y)
# g.cv_results_
# # Get the feature importances
# importances = g.best_estimator_.feature_importances_
# indices = np.argsort(importances)[::-1]
# feature_list = [X.columns[indices[f]] for f in range(X.shape[1])]  #names of features.

# from sklearn.model_selection import cross_val_predict
# dat['pred'] = cross_val_predict(g.best_estimator_, X, y, cv=10)
# from sklearn.metrics import r2_score
# r2_score(dat['carbon_sequestration_Mg_C_ha_a'], dat['pred'])


# import geopandas
# world = geopandas.read_file('/Users/Thomas/Downloads/ne_110m_admin_0_countries/ne_110m_admin_0_countries.shp')
# fig, ax = plt.subplots(figsize=(10, 5))  # Adjust the figure size as needed
# world.plot(ax=ax, color='lightgrey', edgecolor='black')
# dat.plot(ax=ax, column='carbon_sequestration_Mg_C_ha_a', cmap='viridis', legend=True)  # Plot your data with mean_rate_Mg_C_ha_a
# plt.show()

# plt.scatter(dat['pred'], dat['carbon_sequestration_Mg_C_ha_a'], c=dat['CHELSA_BIO_Annual_Precipitation'])
# plt.axline((0.5, 0.5), slope=1, ls="--", c=".3")
# plt.show()


# plt.scatter(dat['CHELSA_BIO_Annual_Precipitation'], dat['yi'])
# plt.show()


#
# ### ~~~ Calculate fraction of plots that are invaded ~~~ ###
# # Calculate the mean invasion per plot
# invasionPerPlot = data.groupby(data['plot'])['per_non_native'].mean()
# invasionPerPlot.hist()
# plt.show()
# # Get the distribution of the invasion per plot
# invasionPerPlot.quantile(np.linspace(0.75, 1, 5)) * 100
#
# # Get how many plots are invaded at least 20%
# invasionPerPlot[invasionPerPlot > 0.2].count() / invasionPerPlot.count() #11%
#
# invasionPerPlot_NA = data[data['longitude'] < -35].groupby(data['plot'])['per_non_native'].mean()
# invasionPerPlot_NA[invasionPerPlot_NA > 0.2].count() / invasionPerPlot_NA.count() #11%
#
#
# d = ee.FeatureCollection("projects/crowtherlab/t3/InvasiveSpecies/InvasionMapping/finalCorrMatrix")
# ddf = d.randomColumn().sort('random').limit(100)#.sort('instat_class', False)
# data_local = geemap.ee_to_df(ddf)
# bands = [
#           "SG_Absolute_depth_to_bedrock",
#           "Resolve_Biome",
#           "GHS_Population_Density"]
# cP = "instat_class"
# data_local = data_local[bands + [cP]]
#
# # gbmlocal = GradientBoostingClassifier(n_estimators=2, max_depth=1)
# # gbmlocal.fit(data_local[bands], data_local[cP])
# # t1 = gbmlocal.estimators_[0][0]
# # plot_tree(t1)
# # plt.show()
# # t2 = gbmlocal.estimators_[1][0]
# # plot_tree(t2)
# # plt.show()
#
#
# a = data_local.iloc[0,:]
# x = a[bands]
# x_df = pd.DataFrame(x.to_numpy().reshape(1, -1), columns=bands)
# # y = gbmlocal.predict_proba(x_df)
# # print(test.estimators_)
# # print(gbmlocal.estimators_)
#
#
# # y = gbmlocal.predict(x_df)
# # get results from generator object
# # results = [result for result in a]
#
# # df[cP].mean() + (0.1*-0.009) + (0.1*-0.033)
# # y
# # np.median(df[cP]) + (0.1*t1.tree_.value[2][0][0]) + (0.1*t2.tree_.value[2][0][0])
#
#
#
# gbm = ee.Classifier.smileGradientTreeBoost(
#   numberOfTrees=10,
#   maxNodes= 3,
#   shrinkage= 0.2,
#   samplingRate= 0.6,
#   seed= 0,
#   # loss= 'LeastAbsoluteDeviation'
# ).setOutputMode('PROBABILITY').train(ddf, cP, bands)
# # rf = ee.Classifier.smileRandomForest(numberOfTrees=20).setOutputMode('RAW_REGRESSION').train(ddf, cP, bN)
#
# shouldBe = ddf.classify(gbm).first().get('classification').getInfo()
# ######## test_stored = test
# test = eeToSklearn(gbm)
# test.predict_proba(x_df)
# t1 = test.estimators_[0][0]
#
# print(gbm.explain().getInfo().get('trees')[0])
#
# # firstTree = test.estimators_[0][0]
# # firstTree_stored = test_stored.estimators_[0][0]
# # plot_tree(t1)
# # plt.show()
# #
# # firstTree = test.estimators_[0][0].tree_
# # firstTree_gbmlocal = gbmlocal.estimators_[0][0].tree_
# # test.predict_proba(x_df) # should be 0.1332839351420262
# # test.predict(x_df) # should be 0.1332839351420262
# #
# # gbmlocal = GradientBoostingClassifier().fit(data_local[bands], data_local[cP])
# # a = gbmlocal.estimators_[0][0].tree_
# # node_sample_weight
#
#
# import fasttreeshap
# import shap
# shap_explainer = fasttreeshap.TreeExplainer(test)
# # shap_explainer = fasttreeshap.TreeExplainer(test, feature_perturbation="interventional", check_additivity=False)
# shap_values = shap_explainer(data_local[bands])
# shap.summary_plot(shap_values.values, shap_values.data, x_df.columns, show = True, plot_size=[15,6])
# test
#
# t1 = test.estimators_[0][0]
# plot_tree(b)
# plt.show()
# t2 = test.estimators_[1][0]
# plot_tree(c)
# plt.show()
#
# test = eeToSklearn(gbm)
# test.predict_proba(x_df) # should be 0.1332839351420262
# test.predict(x_df)
# b = test.estimators_[0][0]
# c = test.estimators_[1][0]
# c.n_outputs_ = 1
# 0.1 * (-0.54 - 0.55)
#
# pred_gee = testFC.classify(gbm).first().getNumber('classification').getInfo()
# pred0_gee = 1-pred_gee
# pred0_gee_raw = 0.5 * np.log((1 - pred0_gee) / pred0_gee)
# pred_local_raw = smile._raw_predict(testDF)[0]
# b = pred0_gee_raw - pred_local_raw
#
# smile.init_ = b
# smile.predict_proba(x_df)
#
#
# pred_gee = b + lambda * sum_i tree_i with b=0
# pred_local = lambda * sum_i tree_i
#
# # pred_gee = b + lambda * sum_i tree_i with b=0
# # pred0_gee = 1.0 / (1.0 + np.exp(2 * h))
# # h = -0.5 * np.log((1 - pred0_gee) / pred0_gee)
#
# # smile.predict_proba(testDF)
#
# diff = pred_gee - pred_local
# -0.5 * np.log((1 - p0) / p0)
#
# p0 = 1.0 / (1.0 + np.exp(2 * h))
#
# # Get diff in log odd space
#
#
#
# a = gbmlocal.estimators_.ravel()[0]
# b = smile.estimators_.ravel()[0]
#
# gbmlocal.estimators_.ravel()[0].predict(x_df)
# # gbmlocal.estimators_.ravel()[0].predict(x_df)
#
# # pred_gee = testFC.classify(gbm).first().getNumber('classification').getInfo()
# testDF = pd.DataFrame(np.zeros((1, len(feature_names_in_))), columns=feature_names_in_)
# testFC = ee.FeatureCollection([ee.Feature(None, testDf.iloc[0].to_dict())])
# testFC.classify(gbm).first().getNumber('classification').getInfo()
#
# test = eeToSklearn(gbm)
# test.init_ = test2.init_
# test.predict_proba(testDF)
#
# gbmlocal.init_.predict(testDF)
# #DummyClassifier?
# # make a different .init_
#
# test.predict_proba(testDF)
# test3 = test.init_
#
# from sklearn.dummy import DummyRegressor, DummyClassifier
# base = DummyRegressor(strategy='constant', constant=12.420)
# X_dummy = np.zeros((1, testDF.shape[1]))
# y_dummy = [0]
# base.fit(X_dummy, y_dummy)
# base.predict(testDF)
# base.predict_proba(testDF)
#
# base = DummyClassifier(strategy='constant', constant=0)
# X_dummy = np.zeros((2, testDF.shape[1]))
# y_dummy = [0,1]
# base.fit(X_dummy, y_dummy)
# base.predict_proba(testDF)
# test.init_ = baseModel2
#
# test.predict_proba(testDF)
#
#
# hybrid = gbmlocal
# hybrid.estimators_[1] = test.estimators_[1]
# hybrid.predict_proba(x_df)
# hybrid.init_.predict_proba(x_df)
#
# BaseModel(-2.181).predict_proba(x_df)
#
# # test.predict(testDF)
# # y = test.predict(testDF)
# y # result of the gradient
#
# # test.estimators_[0][0].predict(testDF)
# # test.estimators_[0][1].predict(testDF)
# # test.init_ = BaseModel(0).predict(testDF)
#
# BaseModel(0).predict_proba(x_df)
#
# test.predict(x_df)
# test.init_.predict(x_df)
#   + 0.2 * (test.estimators_[0][0].predict(x_df) + test.estimators_[1][0].predict(x_df))
#
# test.estimators_.reshape(-1, 1).shape  # should be (n_estimators, 1)
#
# a = test.estimators_[0][0]
