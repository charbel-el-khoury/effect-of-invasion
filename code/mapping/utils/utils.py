"""
`utils` includes all kinds of utilities.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

import csv
import glob
import math
import os
import pickle
import shutil
import subprocess
from functools import partial
from io import BytesIO

import ee
import imageio.v2 as imageio
import matplotlib.pyplot as plt
import pandas as pd
import requests
from geopandas import GeoDataFrame, GeoSeries
from shapely.geometry import shape
from shapely.wkt import loads
from tqdm.contrib.concurrent import thread_map

from .upload import (
    checkFileCreation,
    cleanGCB,
    uploadGEE,
    uploadGsutil,
    waitForAssetCreation,
)


def loadGDF(path, crs=None):
    """Load a geopandas dataframe from a csv file."""
    df = pd.read_csv(path)
    s = GeoSeries.from_wkt(df.geometry)
    gdf = GeoDataFrame(data=df, geometry=s, crs=crs)
    return gdf


# Define a function to create folders
def createFolder(folder, overwrite=False):
    """Check if the folder exists in GEE. If not, create it."""
    if overwrite:
        try:
            subprocess.run(
                ["earthengine", "rm", "--recursive", folder],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.STDOUT,
            )
        except:
            pass
    userFolder, subFolders = (
        os.path.join(*folder.split("/")[0:3]),
        folder.split("/")[3:],
    )
    subFolder = userFolder
    for f in subFolders:
        subFolder = os.path.join(subFolder, f)
        try:
            ee.data.getAsset(subFolder)
        except:
            ee.data.createAsset({"type": "Folder"}, subFolder)


def uploadTableToGEE(bucket, files, folder, n_jobs=2, serviceAccountFile=None):
    """Upload the files to Google Cloud Storage Bucket."""
    # Get the base file names
    files_baseNames = [os.path.basename(file) for file in files]
    fileNames = [file.split(".")[0] for file in files_baseNames]

    try:
        # Upload to GCB
        thread_map(
            partial(uploadGsutil, bucket=bucket),
            files,
            max_workers=n_jobs,
            desc="Uploading to GCB",
        )

        # Check if the files are uploaded to GCB
        checkFileCreation(files_baseNames, bucket)

        # Upload to GEE
        thread_map(
            partial(
                uploadGEE,
                bucket=bucket,
                folder=folder,
                serviceAccountFile=serviceAccountFile,
            ),
            files_baseNames,
            max_workers=n_jobs,
            desc="Uploading to GEE",
        )

        # Wait for file creation in GEE
        waitForAssetCreation(fileNames, folder)

        # Delete the files from the Google Cloud Storage Bucket
        thread_map(
            partial(cleanGCB, bucket=bucket),
            files_baseNames,
            max_workers=n_jobs,
            desc="Cleaning GCB",
        )

    except Exception as e:
        # Delete the files from the Google Cloud Storage Bucket
        print("Something went wrong: " + str(e))
        thread_map(
            partial(cleanGCB, bucket=bucket),
            files_baseNames,
            max_workers=n_jobs,
            desc="Cleaning GCB because of error",
        )


def addAssetProperties(folder, files, propertyDict=None):
    """Add properties to the an asset."""
    global dict
    if propertyDict is not None:
        # Check if the propertyDict is a list of dictionaries or a single dictionary without lists as values
        if (
            isinstance(propertyDict, list)
            and (len(propertyDict) == len(files))
            and all(isinstance(item, dict) for item in propertyDict)
            and all(
                not any(isinstance(value, list) for value in item.values())
                for item in propertyDict
            )
        ):
            for file, dict in zip(files, propertyDict):
                ee.data.setAssetProperties(
                    folder + "/" + os.path.basename(file).split(".")[0], dict
                )
        elif isinstance(propertyDict, dict) and not any(
            isinstance(value, list) for value in propertyDict.values()
        ):
            for file in files:
                ee.data.setAssetProperties(
                    folder + "/" + os.path.basename(file).split(".")[0], propertyDict
                )
        else:
            raise ValueError(
                "The propertyDict must be a list of dictionaries of the same length as number of files or a single dictionary without lists as values."
            )


def uploadFiles(
    files,
    folder,
    googleCloudStorageBucket,
    serviceAccountFile=None,
    lonCol=None,
    latCol=None,
    propertyDict=None,
    fileName=None,
    n_jobs=2,
    overwrite=False,
):
    """This function will upload files to a Google Cloud Storage Bucket and from there to Google Earth Engine."""
    # Checks
    if "gs://" in googleCloudStorageBucket:
        bucket = googleCloudStorageBucket
    else:
        bucket = "gs://" + googleCloudStorageBucket
    # If folder ends with '/', remove the '/'
    if folder[-1] == "/":
        folder = folder[:-1]
    # Check if the files are a list
    if not isinstance(files, list):
        files = [files]

    # Make sure the Google Cloud SDK uses the right Python version
    import sys

    pythonPath = sys.executable
    os.environ["CLOUDSDK_PYTHON"] = pythonPath

    def _get_csv_headers(file_path):
        """Get the headers of a csv file."""
        with open(file_path, "r") as file:
            csv_reader = csv.reader(file)
            header = next(csv_reader, None)
        return header

    def _check_and_duplicate_geometry_columns(files, lonCol, latCol):
        """Check if the specified geometry columns are present and duplicate them if necessary."""
        # Check if the headers of the files are consistent
        header = _get_csv_headers(files[0])
        for f in files:
            if not _get_csv_headers(f) == header:
                raise ValueError("The headers of the files are not consistent.")

        # Check if the specified geometry columns are present
        if (
            (lonCol is not None)
            and (lonCol not in header)
            and (latCol is not None)
            and (latCol not in header)
        ):
            raise ValueError("The longitude and latitude specified are not headers.")

        # Duplicate the geometry columns before upload,
        # if the last two columns are called x and y, then skip this step
        if not (header[-2] == "x" and header[-1] == "y"):
            if (
                (lonCol is not None)
                and (lonCol in header)
                and (latCol is not None)
                and (latCol in header)
            ):
                for f in files:
                    # Output file name
                    o = f.split(".")[0] + "_temp.csv"
                    with open(o, "w", newline="") as output_file:
                        csv_reader = csv.reader(f)
                        csv_writer = csv.writer(output_file)
                        csv_writer.writerow(header + ["x", "y"])
                        for row in csv_reader:
                            csv_writer.writerow(
                                row
                                + [row[header.index(lonCol)], row[header.index(latCol)]]
                            )
                    # Remove the original file
                    os.remove(f)
                    # Rename the duplicated file to the original file name
                    shutil.move(o, f)
            elif "geometry" in header:
                for f in files:
                    # Output file name
                    o = f.split(".")[0] + "_temp.csv"
                    with open(f, "r") as file, open(o, "w", newline="") as outfile:
                        reader = csv.DictReader(file)
                        fieldnames = reader.fieldnames + ["x", "y"]
                        writer = csv.DictWriter(outfile, fieldnames=fieldnames)
                        writer.writeheader()
                        for row in reader:
                            geometry_str = row["geometry"]
                            point = loads(geometry_str)
                            x, y = point.x, point.y
                            row.update({"x": x, "y": y})
                            writer.writerow(row)
                    # Remove the original file
                    os.remove(f)
                    # Rename the duplicated file to the original file name
                    shutil.move(o, f)
            else:
                raise ValueError("No geometry column present.")

    # If files are local .csv files
    if all(isinstance(file, str) for file in files):
        # Get all the local files or folders
        directories = [file for file in files if os.path.isdir(file)]
        files = [file for file in files if os.path.isfile(file)]
        # Get the files inside the folders
        files += [
            os.path.abspath(os.path.join(r, f))
            for d in directories
            for r, ds, fs in os.walk(d)
            for f in fs
        ]
        # Keep only csv files
        files = sorted([file for file in files if file.endswith(".csv")])

    # Check the geometry columns and duplicate it if necessary
    _check_and_duplicate_geometry_columns(files, lonCol, latCol)

    # Upload the files to GEE
    createFolder(folder, overwrite=overwrite)
    uploadTableToGEE(
        bucket, files, folder, n_jobs=n_jobs, serviceAccountFile=serviceAccountFile
    )
    addAssetProperties(folder, files, propertyDict)

    # If files are in disk storage
    if all(isinstance(file, GeoDataFrame) for file in files):
        # Save them in a temporary directory
        os.makedirs("temp", exist_ok=True)
        for _, file in enumerate(files):
            pd.concat([file, file.get_coordinates()], axis=1).drop(
                columns=["geometry"]
            ).to_csv(
                "temp/"
                + fileName
                + "_"
                + str(_ + 1).zfill(len(str(len(files))))
                + ".csv",
                index=False,
            )
        files = glob.glob("temp/*")
        # Upload the files to GEE and remove the temporary folder
        createFolder(folder, overwrite=overwrite)
        uploadTableToGEE(bucket, files, folder)
        addAssetProperties(folder, files, propertyDict)
        shutil.rmtree("temp")


def saveModels(models, path):
    """Save local models to a file."""
    if not path.endswith(".pkl"):
        path += ".pkl"
    with open(path, "wb") as f:
        for model in models:
            pickle.dump(model, f)


def loadModels(path):
    """Load local models from a file."""
    if not path.endswith(".pkl"):
        path += ".pkl"
    models = []
    with open(path, "rb") as f:
        while True:
            try:
                models.append(pickle.load(f))
            except EOFError:
                break
    return models


def downloadFC(fc):
    """Download an ee.FeatureCollection from GEE."""
    # Convert the ee.FeatureCollection to a pandas dataframe
    sampled_data_df = ee.data.computeFeatures(
        {"expression": fc, "fileFormat": "PANDAS_DATAFRAME"}
    )
    return sampled_data_df


# Add an index to the ee.FeatureCollection
def indexToFC(fc, data_type=float, index_name="Index"):
    """Add an index property to an ee.FeatureCollection."""
    if data_type not in [float, int]:
        raise ValueError("The data_type must be 'float' or 'int'.")
    fc_length = fc.size().getInfo()
    try:
        success = False
        tryNr = 0
        while not success:
            fc_copy = fc
            fc_copy = fc_copy.randomColumn(index_name, tryNr)
            if data_type is int:
                fc_copy = fc_copy.map(
                    lambda f: f.set(
                        index_name,
                        f.getNumber(index_name).multiply(100000000).toUint32(),
                    )
                )
            if (
                fc_copy.aggregate_array(index_name).distinct().size().getInfo()
                == fc_length
            ):
                return fc_copy
            else:
                tryNr += 1
            if tryNr == 10:
                raise Exception(
                    "The index could not be added to the ee.FeatureCollection."
                )
    except:
        raise Exception("The index could not be added to the ee.FeatureCollection.")


def scaleAndWeightFC(feature, meanDict, stdDict, weightDict, fixedProp=ee.List([])):
    """Function to scale and weight the properties of each feature in an ee.FeatureCollection."""
    # Get the properties of the feature
    properties = feature.toDictionary()

    # Separate the fixed properties from the properties to adjust
    propertiesToAdjust = properties.remove(fixedProp)
    propertiesFixed = properties.select(fixedProp)

    # Multiply each property by the corresponding value from the dictionary
    adjustedProperties = propertiesToAdjust.map(
        lambda key, value: ee.Number(value)
        .subtract(meanDict.get(key))
        .divide(stdDict.get(key))
        .multiply(weightDict.get(key))
    )

    # Combine the properties again
    propertiesToSet = propertiesFixed.combine(adjustedProperties)

    # Return the feature with updated properties
    return feature.set(propertiesToSet)


def treatNaNs(fc, properties, fillValue=None):
    """Treat NaNs in a feature collection by either dropping NaNs or replacing them with a fillValue."""
    if not isinstance(properties, ee.List):
        properties = ee.List(properties)
    if fillValue is None:
        fc = fc.filter(ee.Filter.notNull(properties))
    else:
        fc_prep = fc.filter(ee.Filter.notNull(properties))
        fc_toFill = fc.filter(ee.Filter.notNull(properties).Not()).map(
            lambda f: f.set(
                ee.Dictionary.fromLists(
                    properties.removeAll(f.toDictionary().keys()),
                    ee.List.repeat(
                        fillValue, properties.removeAll(f.toDictionary().keys()).size()
                    ),
                )
            )
        )
        fc = fc_prep.merge(fc_toFill)
    return fc


def hexGrid(proj, diameter):
    size = ee.Number(diameter).divide(math.sqrt(3))

    coords = ee.Image.pixelCoordinates(proj)
    vals = {
        "x": coords.select("x"),
        "u": coords.select("x").divide(diameter),
        "v": coords.select("y").divide(size),
        "r": ee.Number(diameter).divide(2),
    }
    i = ee.Image().expression("floor((floor(u - v) + floor(x / r))/3)", vals)
    j = ee.Image().expression("floor((floor(u + v) + floor(v - u))/3)", vals)

    cells = i.long().leftShift(32).add(j.long()).rename("hexgrid")
    return cells


def hexagonImage(image, reducer, proj, diameter=1):
    unboundedGeo = ee.Geometry.Polygon(
        [-180, 88, 0, 88, 180, 88, 180, -88, 0, -88, -180, -88], None, False
    )
    grid = hexGrid(proj, diameter)
    regionImg = ee.Image(0).byte().paint(unboundedGeo, 1)
    mask = grid.addBands(regionImg).reduceConnectedComponents(
        ee.Reducer.max(), "hexgrid", 256
    )
    grid = grid.updateMask(mask)
    hexImage = image.addBands(grid).reduceConnectedComponents(reducer, "hexgrid", 256)
    return hexImage


#
# a = hexagonImage(composite.select(0), ee.Reducer.mean())
# invasion = geemap.geopandas_to_ee(data).reduceToImage([cP],ee.Reducer.mean())
#
# url = predictionArea.rename('b1').visualize(bands='b1', min=1, max=1.1, palette=['ECECEC','B2B2B2']).getThumbURL({
#     'region': ee.Geometry.Polygon([[-30, 72],[-30, 24],[45, 24],[45, 72]], None, False),
#     'dimensions': 500,
#     # 'crs': equalAreaProjGlobe
# })


def geePlot(listOfGEEObjects, region, dimensions, crs, timeout=60):
    """Plot a list of GEE objects."""
    background = listOfGEEObjects[0]
    for obj in listOfGEEObjects[1:]:
        background = background.blend(obj)
    url = background.getThumbURL(
        {"region": region, "dimensions": dimensions, "crs": crs}
    )
    bounds = shape(region.getInfo()).bounds
    response = requests.get(url, timeout=timeout)
    Map = imageio.imread(BytesIO(response.content))
    fig, ax = plt.subplots()
    ax.imshow(Map, extent=[bounds[0], bounds[2], bounds[1], bounds[3]])
    return fig
