"""
`sampling` includes utilities to sample data from GEE.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

import concurrent.futures
import warnings

import ee
import geemap
import numpy as np
import pandas as pd
from geopandas import GeoDataFrame, points_from_xy
from scipy.optimize import curve_fit

from .export import exportAsset


def sampleGeometries(
    geoFC: ee.FeatureCollection,
    gdf: GeoDataFrame,
    prop: str,
    subset_size=1000,
    n_jobs=None,
):
    """Sample every Feature from a FeatureCollection at the points of interest.

    This function samples an feature collection at the points of interest (GeoDataFrame). It is a wrapper
    around the `ee.FeatureCollection.filterBounds` function. This function returns the property of all the
    features whose geometry intersect the points of interest.
    For convenience, it splits the points of interest into subsets to avoid memory issues.

    Parameters
    ----------
    geoFC : ee.FeatureCollection
        The feature collection containing the different feature that should be sampled.
    gdf : geopandas.GeoDataFrame
        The points of interest.
    prop : str
        The property that should be sampled.
    subset_size : int, optional
        The number of points of interest to sample at once. The default is 1000.
    n_jobs : int, optional
        The number of parallel workers to use. If None, uses all available CPUs + 4, with at most 32.
    """

    # Define break points for the subsetting
    nr_of_subsets = len(gdf) // subset_size + 1
    # Subset the geopandas dataframe
    gdf_subsets = np.array_split(gdf, nr_of_subsets)

    # Get all the individual results per sublist
    def _get_results(geoFC, gdf_subset, prop):
        # Cast the geopandas df into a ee.FeatureCollection
        fc = geemap.geopandas_to_ee(gdf_subset)
        # Sample the geoFC for each feature
        sampled_data = fc.map(
            lambda f: f.set(
                prop,
                geoFC.filterBounds(f.geometry())
                .aggregate_array(prop)
                .sort()
                .distinct(),
            )
        )
        # Convert the sampled data to a pandas dataframe
        sampled_data_df = ee.data.computeFeatures(
            {"expression": sampled_data, "fileFormat": "PANDAS_DATAFRAME"}
        )
        # Add the geometry column
        sampled_data_df["geometry"] = gdf_subset["geometry"].values
        return sampled_data_df

    # Run the sampling function with multiple workers
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_jobs) as executor:
        futures = [
            executor.submit(_get_results, geoFC, gdf_subset, prop)
            for gdf_subset in gdf_subsets
        ]
    # Get the results in one dataframe
    results = pd.DataFrame()
    for future in futures:
        results = pd.concat([results, future.result()]).drop(columns="geo")
    results = GeoDataFrame(results, geometry=results["geometry"])
    return results


def sampleData(
    image: ee.Image,
    gdf: GeoDataFrame,
    subset_size=1000,
    scale=None,
    crs=None,
    crsTransform=None,
    n_jobs=None,
):
    """Sample an image at the points of interest.

    This function samples an image at the points of interest (GeoDataFrame). It is a wrapper
    around the `ee.Image.reduceRegions` function. It takes care of the projection of the points
    of interest and the image. It also splits the points of interest into subsets to avoid
    memory issues.

    Parameters
    ----------
    image : ee.Image
        The image to sample.
    gdf : geopandas.GeoDataFrame
        The points of interest. If the crs is not the same as the one of the image, the points
        will get reprojected.
    subset_size : int, optional
        The number of points of interest to sample at once. The default is 1000.
    scale: int, optional
        A nominal scale in meters of the projection to work in.
    crs : str, optional
        The projection to work in. If unspecified, the projection of the image's first band will be used.
        If specified in addition to scale, rescaled to the specified scale.
    crsTransform : list, optional
        The list of CRS transform values. This is a row-major ordering of the 3x2 transform matrix.
        This option is mutually exclusive with 'scale', and replaces any transform already set on the projection.
    n_jobs : int, optional
        The number of parallel workers to use. If None, uses all available CPUs + 4, with at most 32.
    """

    # If no projections are specified, get them from the image
    if crs is None and crsTransform is None:
        if crs and crsTransform in image.propertyNames().getInfo():
            crs, crsTransform = image.get("crs"), image.get("crsTransform")
        else:
            proj = image.select(0).projection().getInfo()
            crs, crsTransform = proj["crs"], proj["transform"]
    # Check if the points have the same crs, if not reproject the points
    if crs != gdf.crs.to_string():
        gdf = gdf.to_crs(crs)
    # Define break points for the subsetting
    nr_of_subsets = len(gdf) // subset_size + 1
    # Subset the geopandas dataframe
    gdf_subsets = np.array_split(gdf, nr_of_subsets)

    # Get all the individual results per sublist
    def _get_results(image, gdf_subset, scale, crs, crsTransform):
        # Cast the geopandas df into a ee.FeatureCollection
        fc = geemap.geopandas_to_ee(gdf_subset)
        # Sample the image
        sampled_data = image.reduceRegions(
            collection=fc,
            reducer=ee.Reducer.first(),
            crs=crs,
            crsTransform=crsTransform,
            scale=scale,
        )
        # Convert the sampled data to a pandas dataframe
        sampled_data_df = ee.data.computeFeatures(
            {"expression": sampled_data, "fileFormat": "PANDAS_DATAFRAME"}
        )
        if not any(sampled_data_df.columns == "first"):
            sampled_data_df["first"] = np.nan
        # Add the geometry column
        sampled_data_df["geometry"] = gdf_subset["geometry"].values
        return sampled_data_df

    # Run the sampling function with multiple workers
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_jobs) as executor:
        futures = [
            executor.submit(_get_results, image, gdf_subset, scale, crs, crsTransform)
            for gdf_subset in gdf_subsets
        ]
    # Get the results in one dataframe
    results = pd.DataFrame()
    for future in futures:
        results = pd.concat([results, future.result()]).drop(columns="geo")
    results = GeoDataFrame(results, geometry=results["geometry"])
    return results


def stratificationDict(image, listOfKeys, folder, overwrite=False):
    """This function will generate a stratification dictionary for stratified bootstrapped sampling."""
    # Get the projection of the image
    proj = image.projection().getInfo()
    # Get the keys for the stratification dictionary
    if not isinstance(listOfKeys, ee.List):
        listOfKeys = ee.List(listOfKeys)
    # Get the area of the whole image
    imageArea = (
        image.mask()
        .selfMask()
        .multiply(ee.Image.pixelArea())
        .rename("area")
        .reduceRegion(
            reducer=ee.Reducer.sum(),
            geometry=ee.Geometry.Polygon(
                [[[-180, 88], [180, 88], [180, -88], [-180, -88]]], None, False
            ),
            crs=proj["crs"],
            crsTransform=proj["transform"],
            maxPixels=1e13,
            tileScale=16,
        )
        .getNumber("area")
    )
    # Loop over the keys and get the amount of area covered
    areas = ee.FeatureCollection(
        listOfKeys.map(
            lambda key: ee.Feature(ee.Geometry.Point([0, 0]))
            .set("key", key)
            .set(
                "area",
                image.eq(ee.Image.constant(ee.Number(key).int()))
                .selfMask()
                .multiply(ee.Image.pixelArea())
                .rename("area")
                .reduceRegion(
                    reducer=ee.Reducer.sum(),
                    geometry=ee.Geometry.Polygon(
                        [[[-180, 88], [180, 88], [180, -88], [-180, -88]]], None, False
                    ),
                    crs=proj["crs"],
                    crsTransform=proj["transform"],
                    maxPixels=1e13,
                    tileScale=16,
                )
                .getNumber("area"),
            )
        )
    )
    # Get the total area
    totalArea = ee.Number(areas.aggregate_sum("area"))
    # Get the fraction of area covered and add the image area as property
    areas = areas.map(
        lambda feature: feature.set(
            "fraction", ee.Number(feature.getNumber("area")).divide(totalArea)
        )
    ).set("imageArea", imageArea)

    # Export the stratification dictionary
    fc = exportAsset(areas, "stratificationDict", folder, overwrite=overwrite)

    # Check if the total area is equal to the image area
    totalArea = fc.aggregate_sum("area").getInfo()
    imageArea = fc.get("imageArea").getInfo()
    if not np.all(np.isclose(totalArea, imageArea, rtol=0.01)):
        warnings.warn(
            "\nThe sum of the areas are not the sum of the image area. It seems like some stratification categories are missing.\n",
            Warning,
            stacklevel=2,
        )

    # Get the stratification dictionary
    return dict(zip(listOfKeys.getInfo(), fc.aggregate_array("fraction").getInfo()))


def bootstrap(df, n=1, size=None, strata=None, strata_dict=None, replacement=True):
    """Function to resample the data.

    This function creates a bootstrapped sample from the data. If the stratification dictionary is provided,
    the function will create a stratified sample.

    Parameters
    ----------
    df : pandas.DataFrame or geopandas.GeoDataFrame
        The data to be resampled.
    n : int, optional
        The number of bootstrapped samples to be generated. The default is 1.
    size : int, optional
        The size of the bootstrapped sample. The default is the number of rows of the original data.
    strata: str, optional
        The name of the column in the data to be used for stratification. The default is None.
    strata_dict : dict, optional
        The stratification dictionary to create a stratified sample.
        No stratification will be performed if None is provided. The default is None.
    replacement : bool, optional
        Whether to sample with replacement. The default is True.

    Returns
    -------
    listOfBootstrappedSamples : pandas.DataFrame or geopandas.GeoDataFrame or list of such objects

    """

    if size is None:
        size = df.shape[0]
    if strata is not None and strata_dict is None:
        warnings.warn(
            "\nNo stratification dictionary provided. Stratification will be done based on the frequency of "
            "the values in the data frame.\n",
            stacklevel=2,
        )
        strata_dict = dict(df[strata].value_counts(normalize=True))
        raise ValueError("Please provide a stratification dictionary.")
    if strata is None and strata_dict is not None:
        raise ValueError("Please provide a stratification property.")
    if strata is None and strata_dict is None:
        stratify = False
    else:
        stratify = True
    if isinstance(df, GeoDataFrame):
        crs = df.crs.to_string()

    # Generate bootstrapped samples
    bootstrapIterations = n
    bootstrapModelSize = size
    listOfBootstrappedSamples = []
    if stratify:
        for n in list(range(1, bootstrapIterations + 1)):
            bootstrappedSample = df.groupby(strata, group_keys=False).apply(
                lambda x: x.sample(
                    n=int(round((strata_dict.get(x.name)) * bootstrapModelSize)),
                    replace=replacement,
                    random_state=n,
                )
            )
            if isinstance(df, GeoDataFrame):
                df_sub = GeoDataFrame(
                    bootstrappedSample, crs=crs, geometry=bootstrappedSample.geometry
                )
            else:
                df_sub = bootstrappedSample
            listOfBootstrappedSamples.append(df_sub)
    else:
        for n in list(range(1, bootstrapIterations + 1)):
            bootstrappedSample = df.sample(
                n=bootstrapModelSize, replacement=replacement, random_state=n
            )
            if isinstance(df, GeoDataFrame):
                df_sub = GeoDataFrame(
                    bootstrappedSample, crs=crs, geometry=bootstrappedSample.geometry
                )
            else:
                df_sub = bootstrappedSample
            listOfBootstrappedSamples.append(df_sub)
    if n == 1:
        return listOfBootstrappedSamples[0]
    else:
        return listOfBootstrappedSamples


def _random_coordinates(n, seed=None):
    """Generates random coordinates. This function is based on the R function geosphere::randomCoordinates"""
    # Sanity check
    n = int(np.round(n))
    if n < 1:
        print("Number of coordinates to creates should be >= 1")
    # Make this example reproducible
    if seed is not None:
        rng = np.random.RandomState(int(seed))
    # Get random numbers
    z = rng.uniform(size=n) * 2 - 1
    t = rng.uniform(size=n) * 2 * np.pi
    # Get the uniformly distributed points
    r = np.sqrt(1 - z**2)
    x = r * np.cos(t)
    y = r * np.sin(t)
    # Get the angles
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = np.arccos(z / r)
    phi = np.arctan2(y, x)
    # Get the coordinates
    lat = theta * 180 / np.pi - 90
    lon = phi * 180 / np.pi
    return np.column_stack((lon, lat))


def _regular_coordinates(n):
    """Generates regular coordinates. This function is based on the R function geosphere::regularCoordinates"""
    # Sanity check
    n = int(np.round(n))
    if n < 1:
        print("Number of coordinates to creates should be >= 1")
    # Subdivision angle
    beta = 0.5 * np.pi / n
    # Line segment length
    A = 2 * np.sin(beta / 2)
    # Endcap
    points = np.array([[0, 0, 1], [0, 0, -1]])
    # Rings
    Z = np.array([np.cos(n_i * beta) for n_i in range(1, n + 1)])
    R = np.array([np.sin(n_i * beta) for n_i in range(1, n + 1)])
    M = np.round(R * 2 * np.pi / A)
    for i in range(n):
        Alpha = np.arange(0, int(M[i])) / M[i] * 2 * np.pi
        X = np.cos(Alpha) * R[i]
        Y = np.sin(Alpha) * R[i]
        points = np.vstack((points, np.column_stack((X, Y, np.repeat(Z[i], len(X))))))
        if i != range(n)[-1]:
            points = np.vstack(
                (points, np.column_stack((X, Y, np.repeat(-Z[i], len(X)))))
            )
    # Create lon & lat
    r = np.sqrt(points[:, 0] ** 2 + points[:, 1] ** 2 + points[:, 2] ** 2)
    theta = np.arccos(points[:, 2] / r)
    phi = np.arctan2(points[:, 1], points[:, 0])
    lat = np.clip(theta * 180 / np.pi - 90, -89.99, 89.99)
    lon = phi * 180 / np.pi
    return np.column_stack((lon, lat))


def _approximateN(n, mask: ee.Image, crs=None):
    """Generating regular coordinates can only approximate the sample size. Therefore, the angle/distance between the
    points needs to be adjusted iteratively. To do so, this function generates 10 different grids and evaluates how
    many of the grid points are located inside the mask. A polynomial function is fit to approximate the size of the
    grid that will generate n sample points across the mask.
    """

    def _polynomial_function(x, a, b, c):
        return a * x**2 + b * x + c

    def _polynomial_function_reversed(y, a, b, c):
        coeff_c = c - y
        d = (b**2) - (4 * a * coeff_c)
        x1, x2 = (-b + (d**0.5)) / (2 * a), (-b - (d**0.5)) / (2 * a)
        return sorted(list([x1, x2]), reverse=True)[0]

    # Approximate N needed to get roughly n points
    x = np.linspace(1, 500, 10, dtype=int)
    y = []
    for x_i in x:
        points = _regular_coordinates(x_i)
        gdf = GeoDataFrame(
            points, geometry=points_from_xy(points[:, 0], points[:, 1]), crs=crs
        ).iloc[:, -1:]
        within_mask = sampleData(mask, gdf)["first"].fillna(0).astype(bool)
        y.append(within_mask.sum())
    params, _ = curve_fit(_polynomial_function, np.asarray(x), np.asarray(y))
    a, b, c = params
    N = _polynomial_function_reversed(n, a, b, c)
    return N


def generate_points(
    n, mask: ee.Image, sampling_type="regular", seed=None, crs=None, v=False
):
    """This function generates points on a sphere.

    This function generates points on a sphere by filling a mask with either random or regular sampled points. The
    function is based on the R package geosphere: https://cran.r-project.org/package=geosphere

    Parameters
    ----------
    n : int
        The number of points to generate. If the number is a float, it will be cast to an integer.
    mask : ee.Image
        The mask to fill with points.
    sampling_type : str, optional
        The type of sampling to use. Either 'random' or 'regular'. The default is 'regular'.
    seed : int, optional
        The seed to use for reproducibility. The default is None.
    crs : str, optional
        The projection to work in. If unspecified, the projection of the masks' first band will be used.
    v : bool, optional
        Whether to print progress messages. The default is False.
    """
    if v:
        print(
            "Generating {n} {sampling_type}ly sampled prediction points across the mask.".format(
                sampling_type=sampling_type,
                n="~" + str(n) if sampling_type == "regular" else n,
            )
        )
    # Cast the input
    n = int(n)
    if crs is None:
        crs = mask.select(0).projection().getInfo()["crs"]

    # Generate a sample of n points using the specified sampling type
    if sampling_type == "random":
        try_nr = 1
        ppoints = np.empty((0, 2))
        while try_nr < int(100):
            seed += 1
            points = _random_coordinates(10 * n, seed)
            gdf = GeoDataFrame(
                points, geometry=points_from_xy(points[:, 0], points[:, 1]), crs=crs
            ).iloc[:, -1:]
            within_mask = sampleData(mask, gdf)["first"].fillna(0).astype(bool).values
            ppoints = np.concatenate([ppoints, points[within_mask]])
            if len(ppoints) >= n:
                return ppoints[0:n]
            try_nr += 1
    else:
        if sampling_type != "regular":
            print(
                "The sampling type you specified is incorrect. Falling back to regular sampling."
            )
        # Approximate how the mask can be filled with regular sampled points
        N = _approximateN(n, mask, crs)
        # Try the floor and the ceiling of N
        points_floor, points_ceil = (
            _regular_coordinates(np.floor(N)),
            _regular_coordinates(np.ceil(N)),
        )
        points_floor_gdf = GeoDataFrame(
            points_floor,
            geometry=points_from_xy(points_floor[:, 0], points_floor[:, 1]),
            crs=crs,
        ).iloc[:, -1:]
        points_ceil_gdf = GeoDataFrame(
            points_ceil,
            geometry=points_from_xy(points_ceil[:, 0], points_ceil[:, 1]),
            crs=crs,
        ).iloc[:, -1:]
        within_mask_floor = (
            sampleData(mask, points_floor_gdf)["first"].fillna(0).astype(bool)
        )
        within_mask_ceil = (
            sampleData(mask, points_ceil_gdf)["first"].fillna(0).astype(bool)
        )
        ppoints_floor, ppoints_ceil = (
            points_floor[within_mask_floor],
            points_ceil[within_mask_ceil],
        )
        absDiff_floor, absDiff_ceil = (
            abs(n - len(ppoints_floor)),
            abs(n - len(ppoints_ceil)),
        )
        if absDiff_floor <= absDiff_ceil:
            return ppoints_floor
        else:
            return ppoints_ceil
