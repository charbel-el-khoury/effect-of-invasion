"""
`metrics` includes all kinds of metrics used in GEE.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

import warnings
from functools import partial

import ee
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from geopandas import GeoDataFrame, points_from_xy
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.spatial.distance import pdist
from sklearn.base import BaseEstimator
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler
from sympy import lambdify, symbols, sympify

from .utils.utils import downloadFC, indexToFC, scaleAndWeightFC


def AES(fc, cP, outputName):
    """Function to compute the absolute error sum."""

    def residualSoAEFunction(f):
        return f.set(
            "Residual_Absolute",
            ee.Number(ee.Feature(f).get(cP))
            .subtract(ee.Number(ee.Feature(f).get(outputName)))
            .abs(),
        )

    return ee.Number(
        ee.Dictionary(
            ee.FeatureCollection(fc)
            .map(residualSoAEFunction)
            .select(["Residual_Absolute"])
            .reduceColumns(ee.Reducer.sum(), ["Residual_Absolute"])
        ).get("sum")
    )


def RSS(fc, cP, outputName):
    """Function to compute the residual sum of squares."""

    def residualSoSFunction(f):
        return f.set(
            "Residual_Squared",
            ee.Number(ee.Feature(f).get(cP))
            .subtract(ee.Number(ee.Feature(f).get(outputName)))
            .pow(ee.Number(2)),
        )

    return ee.Number(
        ee.Dictionary(
            ee.FeatureCollection(fc)
            .map(residualSoSFunction)
            .select(["Residual_Squared"])
            .reduceColumns(ee.Reducer.sum(), ["Residual_Squared"])
        ).get("sum")
    )


def TSS(fc, cP):
    """Function to compute the total sum of squares."""
    # Compute the mean of the property of interest
    cP_mean = ee.Number(
        ee.Dictionary(
            ee.FeatureCollection(fc).select([cP]).reduceColumns(ee.Reducer.mean(), [cP])
        ).get("mean")
    )

    def totalSoSFunction(f):
        return f.set(
            "Difference_Squared",
            ee.Number(ee.Feature(f).get(cP)).subtract(cP_mean).pow(ee.Number(2)),
        )

    return ee.Number(
        ee.Dictionary(
            ee.FeatureCollection(fc)
            .map(totalSoSFunction)
            .select(["Difference_Squared"])
            .reduceColumns(ee.Reducer.sum(), ["Difference_Squared"])
        ).get("sum")
    )


def R2(fcOI, propertyOfInterest, propertyOfInterest_Predicted):
    """Function to compute the coefficient of determination (R^2) for a given feature collection and property of interest."""
    # Compute the total sum of squares
    tss = TSS(fcOI, propertyOfInterest)
    # Compute the residual sum of squares
    rss = RSS(fcOI, propertyOfInterest, propertyOfInterest_Predicted)
    # Calculate the coefficient of determination
    r2 = ee.Number(1).subtract(rss.divide(tss))
    return ee.Number(r2)


def RMSE(fcOI, propertyOfInterest, propertyOfInterest_Predicted):
    """Function to compute the root-mean-square error (RMSE)."""

    def propDiff(f):
        diff = ee.Number(f.get(propertyOfInterest)).subtract(
            ee.Number(f.get(propertyOfInterest_Predicted))
        )
        return f.set("diff", diff.pow(2))

    # calculate RMSE from squared difference
    rmse = ee.Number(
        fcOI.map(propDiff).reduceColumns(ee.Reducer.mean(), ["diff"]).get("mean")
    ).sqrt()
    return rmse


def MAE(fcOI, propertyOfInterest, propertyOfInterest_Predicted):
    """Function to compute the mean absolute error (MAE)."""

    # Compute the absolute difference between observed and predicted
    def propDiff(f):
        diff = ee.Number(f.get(propertyOfInterest)).subtract(
            ee.Number(f.get(propertyOfInterest_Predicted))
        )
        return f.set("diff", diff.abs())

    # calculate MAE from squared difference
    MAE = ee.Number(
        fcOI.map(propDiff).reduceColumns(ee.Reducer.mean(), ["diff"]).get("mean")
    )
    return MAE


def ObsVsPredDisplay(
    y_true,
    y_pred,
    kind="density",
    p=1,
    gridsize=30,
    norm=False,
    cmap="coolwarm",
    c=None,
    savePlots=None,
    i=None,
):
    """Plot the observed vs predicted values.

    This function generates the observed vs predicted plot. The plot type is by default 'density' but i can also be set
    to 'scatter'. The plot can be limited to the xth percentile of the data. The gridsize is the number of hexagons in
    the x-direction. The norm parameter is used to normalize the colors. The cmap parameter is the colormap used for the
    plot. The c parameter is the color of the points in the scatter plot.

    Parameters
    ----------
    y_true : array-like of shape (n_samples,) or (n_samples, n_outputs)
        Ground truth (correct) target values.
    y_pred : array-like of shape (n_samples,) or (n_samples, n_outputs)
        Estimated target values.
    kind : str, optional
        The plot type, either 'density' for a density plot or 'scatter' for a scatter plot. The default is 'density'.
    p : float, optional
        The percentile of the data to limit the plot to. The default is 1, meaning no limit.
    gridsize : int, optional
        For density plot, the number of hexagons in the x-direction. The default is 30.
    norm : bool, optional
        Whether to normalize the colors. The default is False.
    cmap : str, optional
        The colormap used for the density plot. The default is 'coolwarm'.
    c : array-like or list of colors or color, optional
        The marker colors in the scatter plot. The default is None.
    savePlots : str, optional
        The path to save the plots to. The default is None.
    i : str or int, optional
        The iteration number. The default is None.

    """

    # Checks
    if not isinstance(i, str):
        if i is None:
            i = ""
        else:
            i = "_" + str(int(i))
    else:
        i = "_" + i
    if norm is True:
        norm = mcolors.LogNorm()
    if norm is False:
        norm = None
    if kind not in ["density", "scatter"]:
        raise ValueError(
            "The plot type must be either 'density' or 'scatter'. Default is 'density'."
        )
    lower = min(y_true.min(), y_pred.min())
    if lower > 0:
        lower = 0

    # Limit the data to the xth percentile of the data
    limit = max(y_true.quantile(p), y_pred.quantile(p))
    df = pd.DataFrame({"y_true": y_true, "y_pred": y_pred})
    df = df[(df["y_true"] < limit) & (df["y_pred"] < limit)]
    y_true, y_pred = df["y_true"], df["y_pred"]

    # Generate the plot
    g = (gridsize, gridsize)
    if kind == "density":
        plt.hexbin(
            y_pred,
            y_true,
            gridsize=g,
            cmap=cmap,
            edgecolors="none",
            mincnt=1,
            norm=norm,
        )
        plt.gca().set_aspect("equal", adjustable="box")
    elif kind == "scatter":
        plt.scatter(y_pred, y_true, c=c)
    plt.axline((0, 0), slope=1, ls="--", c=".3")
    plt.colorbar(label="Density")
    plt.xlim(lower, limit)
    plt.ylim(lower, limit)
    plt.xlabel("Predicted values")
    plt.ylabel("Actual values")
    if p < 1:
        plt.title("Cross-validation accuracy across " + str(p * 100) + "% of the data")
    else:
        plt.title("Cross-validation accuracy")
    if savePlots is not None:
        plt.savefig(savePlots + "/predVsObserved" + i + ".png", dpi=400)
    plt.show()


def BootstrapConvergenceDisplay(
    clfs,
    imageToClassify,
    mask,
    backtransform=None,
    n=1000,
    sampling_type="random",
    crs=None,
    seed=None,
    confidence_level=0.90,
    savePlots=None,
):
    """Plot the convergence of the mean across all bootstrapped predictions.

    This function generates the bootstrap convergence plot. The plot shows the deviation from the mean across
    all bootstrapped predictions. The plot is useful to assess the convergence of the predictions across the
    bootstrapped samples.

    The function first generates a set of points, samples the 'imageToClassify' at these points, and then computes
    the predictions across all bootstrapped samples. If the classifiers were trained on transformed data,
    the 'backtransform' parameter can be used to inverse transform the predictions, by providing the inverse
    transformation as a string, e.g. 'exp(x)' if the classifiers were trained on log-transformed data.

    Parameters
    ----------
    clfs : list of Sklearn classifiers or GEE classifiers
        A list of trained classifiers.
    imageToClassify : ee.Image
        The image that is used for prediction. The image should have the same bands as the input data used
        for training the classifiers. This image will be used to make predictions across the sampled points.
    mask : ee.Image
        The mask to sample the points from.
    backtransform : str, optional
        The inverse transformation to apply to the predictions, e.g. 'exp(x)' if the classifiers were trained on
         log-transformed data. The default is None.
    n : int
        The number of points to sample across the mask. The default is 1000.
    sampling_type : str, optional
        The sampling type, either 'regular' or 'random'. The default is 'random'.
    crs : str, optional
        The projection to work in. If unspecified, the projection of the masks' first band will be used.
    seed : int, optional
        The seed to use for reproducibility. The default is None.
    confidence_level : float, optional
        The confidence level for the confidence interval. The default is 0.90 (90% confidence interval).
    savePlots : str, optional
        The path to save the plots to. The default is None.

    """

    # Checks
    if isinstance(clfs, list):
        if all(isinstance(clf, ee.Classifier) for clf in clfs):
            type = "GEE"
        elif all(
            isinstance(clf, ee.Classifier)
            or (
                isinstance(clf, list) and all(isinstance(c, ee.Classifier) for c in clf)
            )
            for clf in clfs
        ):
            type = "GEE_ensemble"
        elif all(isinstance(clf, BaseEstimator) for clf in clfs):
            type = "Sklearn"
        else:
            raise ValueError(
                "The classifiers must be either GEE classifiers or Sklearn classifiers."
            )
    else:
        raise ValueError("The classifiers must be a list of classifiers.")
    predictionsBands = imageToClassify.bandNames().getInfo()
    if not all(predictionsBands == clf.feature_names_in_ for clf in clfs):
        raise ValueError(
            "The image must have the same bands as the input data used for training the classifiers"
        )

    # Generate a set of points to calculate predictions across bootstrapped samples
    if crs is None:
        crs = mask.select(0).projection().getInfo()["crs"]
    points = generate_points(n, mask, sampling_type, seed)
    gdf = GeoDataFrame(
        points, geometry=points_from_xy(points[:, 0], points[:, 1]), crs=crs
    ).iloc[:, -1:]

    # Define a function to backtransform the predictions
    if backtransform is not None:
        x = symbols("x")
        inverse_transform = lambdify(x, sympify(backtransform), modules="numpy")

    if type == "Sklearn":
        # Sample the composite at each point
        X_pred = sampleData(imageToClassify, gdf).drop(columns=["geometry", "first"])

        # Compute the predictions
        listOfPredictions = [clf.predict(X_pred[clf.feature_names_in_]) for clf in clfs]

    elif type == "GEE_ensemble":
        fc = geemap.geopandas_to_ee(gdf)
        listOfPredictions_GEE = []
        for listOfClfs in clfs:
            pred = ee.ImageCollection(
                [imageToClassify.classify(clf, "classification") for clf in listOfClfs]
            ).mean()
            pred_fc = pred.reduceRegions(
                collection=fc,
                reducer=ee.Reducer.first(),
                crs=crs,
                crsTransform=crsTransform,
            )
            listOfPredictions_GEE.append(pred_fc)

        def _get_pred(pred, max_attempts=3):
            import time

            attempt = 0
            while attempt < max_attempts:
                try:
                    # Convert the sampled data to a pandas dataframe
                    sampled_data_df = ee.data.computeFeatures(
                        {"expression": pred, "fileFormat": "PANDAS_DATAFRAME"}
                    )
                    return sampled_data_df
                except Exception:
                    attempt += 1
                    time.sleep(2)
            raise RuntimeError(
                f"Failed to compute features after {max_attempts} attempts."
            )

        from tqdm import tqdm

        with concurrent.futures.ThreadPoolExecutor(max_workers=10) as executor:
            listOfPredictions = list(
                tqdm(
                    executor.map(_get_pred, listOfPredictions_GEE),
                    total=len(listOfPredictions_GEE),
                    desc="Processing predictions",
                )
            )

    elif type == "GEE":
        listOfPredictions_GEE = [
            imageToClassify.classify(clf, "classification") for clf in clfs
        ]
        listOfPredictions = [
            sampleData(pred, gdf).drop(columns=["geometry"])
            for pred in listOfPredictions_GEE
        ]

    if backtransform is not None:
        listOfPredictions = [inverse_transform(pred) for pred in listOfPredictions]

    # Stack the predictions
    predictionsPerPoint = np.stack(listOfPredictions, axis=1)
    cumulative_mean = np.cumsum(predictionsPerPoint, axis=1) / np.arange(
        1, predictionsPerPoint.shape[1] + 1, dtype=float
    )

    # Normalize the cumulative mean so that the last element is 0 and the rest is in percent of the last element
    cumulative_mean_norm = (
        (cumulative_mean - cumulative_mean[:, -1][:, None])
        / cumulative_mean[:, -1][:, None]
        * 100
    )

    # Calculate the confidence intervals for each point
    bounds = np.full(
        (2, cumulative_mean_norm.shape[1], cumulative_mean_norm.shape[0]),
        fill_value=1e20,
    )
    for i in range(2, cumulative_mean_norm.shape[1] + 1):
        # Calculate the standard deviation across bootstrapped samples up to the current step
        std_dev = np.std(cumulative_mean_norm[:, :i], axis=1, ddof=1)

        # Calculate the standard error for each point
        std_error = std_dev / np.sqrt(i)

        # Calculate the margin of error
        margin_of_error = std_error * np.abs(
            np.percentile(
                np.random.normal(size=cumulative_mean_norm.shape[0]),
                (1 - confidence_level) / 2,
            )
            * 2
        )

        # Calculate the lower and upper bounds of the confidence interval
        lower_bound = cumulative_mean_norm[:, i - 1] - margin_of_error
        upper_bound = cumulative_mean_norm[:, i - 1] + margin_of_error

        # Store the lower and upper bounds
        bounds[0, i - 1] = lower_bound
        bounds[1, i - 1] = upper_bound

    # Plot the convergence
    x = np.arange(len(cumulative_mean_norm[0])) + 1
    for i in range(len(cumulative_mean_norm)):
        plt.plot(
            x,
            cumulative_mean_norm[i],
            alpha=0.3,
            label="Relative deviation from the mean",
        )
        plt.fill_between(
            x,
            bounds.T[i][:, 0],
            bounds.T[i][:, 1],
            color="gray",
            alpha=0.1,
            label="90% Confidence",
        )
    plt.ylim(np.min(bounds.T[:, 1:, 0]), np.max(bounds.T[:, 1:, 1]))
    plt.xlim(x[0], x[-1])
    plt.xlabel("Bootstrap Iterations")
    plt.ylabel("Deviation from the mean, \n normalized to the last element [%]")
    plt.axline((0, 0), slope=0, ls="--", c=".3")
    legend = [
        Line2D([0], [0], color="black", alpha=0.3, label="Deviation from mean"),
        Patch(color="gray", alpha=0.1, label="90% Confidence Interval"),
    ]
    plt.legend(handles=legend, loc="lower right")
    plt.title(
        "Boostrap convergence across {n} {sampling_type}ly sampled points".format(
            sampling_type=sampling_type,
            n="~" + str(n) if sampling_type == "regular" else n,
        )
    )
    if savePlots is not None:
        plt.savefig(savePlots + "/bootstrapConvergence.png", dpi=400)
    plt.show()


def AreaOfApplicability(
    X,
    fc,
    clf=None,
    weights=None,
    foldCol="foldID",
    distance_metric="euclidean",
    method="CAST",
):
    """Function to compute the area of applicability.

    This function computes the area of applicability (AOA) as proposed in [1]. The AOA is the area where the estimated
    cross-validation performance holds (RMSE, R2, etc.).

    The AOA is calculated for every prediction point
    the dissimilarity index (DI) is below a certain threshold. The DI is calculated as the distance between a point and
    the nearest training point, normalized by the average distance across all training points. The DI threshold is
    calculated as the 75th percentile plus 1.5 times the interquartile range (IQR) of the DIs across all out-of-fold
    points. The DI is calculated for every pixel of the image, and the AOA is the area where the DI is below the
    threshold.

    Parameters
    ----------
    X : ee.Image or ee.FeatureCollection
        An ee.Image or an ee.FeatureCollection that should be classified.
    fc : ee.FeatureCollection
        The training data used to train the classifiers. The ee.FeatureCollection should contain a column with the fold
        number for each data point, by default 'foldID' (set foldCol to change this). If neither a trained classifier
        nor weights are provided, the properties of the ee.FeatureCollection, apart from foldCol, are used as
        prediction features.
    clf : ee.Classifier, optional
        A trained ee.Classifier that reveals the feature importance. The default is None. If both, clf and weights are
        None, no weights are applied.
    weights : dict or pd.Series, optional
        The weights to apply to the data. This is normally the feature importance from a classifier, but it can also be
         the feature importance from a SHAP analysis. The default is None. If False, no weights are applied.
    foldCol : str, optional
        The column name of the fold number. The default is 'foldID'.
    distance_metric : str, optional
        The distance metric to use. The default is 'euclidean'. The other option is 'manhattan'.
    method : str, optional
        The algorithm to use. The default is 'CAST', running the original proposed algorithm from [1].
        The other option is 'waywiser', a modified version of the algorithm proposed by [2] that standardizes the
        training data and computes the average distance only across the training points. This method is more robust
        for highly skewed data and minimizes data leakage across folds.

    References
    ----------
    .. [1] H. Meyer &  E. Pebesma, "Predicting into unknown space? Estimating the area of applicability
    of spatial prediction models", Methods in Ecology and Evolution, 12(9), 1620-1633, 2021
    .. [2] M. J. Mahoney, "waywiser: Ergonomic Methods for Assessing Spatial Models", arXiv:2303.11312v1, 2023

    """

    # Checks
    if not isinstance(X, (ee.Image, ee.FeatureCollection)):
        raise ValueError("X must be either an ee.Image or an ee.FeatureCollection.")
    if weights is False:
        pass
    else:
        if weights is not None:
            if isinstance(weights, dict):
                weights = pd.Series(weights)
            elif isinstance(weights, pd.Series):
                pass
            else:
                raise ValueError(
                    "The weights must be passed either as dictionary or as a pandas Series."
                )
            feature_names_in_ = weights.index.tolist()
            feature_importance = weights
            feature_importance = pd.concat(
                [feature_importance, pd.Series({foldCol: 1})]
            )
        if weights is None and clf is None:
            weights = False
            feature_names_in_ = (
                fc.first()
                .propertyNames()
                .removeAll(["system:index", foldCol])
                .getInfo()
            )
            warnings.warn(
                "No weights nor a trained classifier is provided. The AOA will be calculated without weighting "
                "and the properties of the ee.FeatureCollection, apart from the foldCol, will be used as "
                "prediction features."
            )
    if distance_metric not in ["euclidean", "manhattan"]:
        raise ValueError(
            "The distance metric must be either 'euclidean' or 'manhattan'."
        )

    # Add an index to the ee.FeatureCollection
    # the index is later used to put every data point in its own class for the ee.Classifier.minimumDistance
    fc = indexToFC(fc, data_type=int)

    # Get the feature names and the feature importance from the classifier
    if clf is not None:
        clf_info = clf.getInfo()
        clf_explained = clf.explain().getInfo()
        feature_names_in_ = clf_info["inputProperties"]
        feature_importance = pd.Series(clf_explained["importance"])
        feature_importance = pd.concat([feature_importance, pd.Series({foldCol: 1})])

    # Download the ee.FeatureCollection
    df = downloadFC(fc.select(feature_names_in_ + [foldCol])).drop(columns="geo")
    df = df.drop_duplicates()
    data_scaled = df.copy()

    # Standardize all the data
    scaler = StandardScaler()
    data_scaled[feature_names_in_] = scaler.fit_transform(
        data_scaled[feature_names_in_]
    )

    # Weight the data
    if weights is False:
        data_weighted = data_scaled
    else:
        data_weighted = data_scaled * feature_importance

    # Calculate the average distance (d_bar) across all training points
    distancesBetweenAllPoints = pdist(
        data_weighted[feature_names_in_],
        metric="cityblock" if distance_metric == "manhattan" else distance_metric,
    )
    d_bar = distancesBetweenAllPoints.mean()

    # Calculate dissimilarity index (DI) for out-of-fold points
    DIs, d_bar_ks = [], []
    for fold in sorted(df[foldCol].unique()):
        # Get the training and validation points per fold
        trainingData_weighted, valData_weighted = (
            data_weighted[df[foldCol] != fold],
            data_weighted[df[foldCol] == fold],
        )

        if method == "waywiser":
            """ For the waywiser implementation, standardize the training data and compute the average distance only across the training points. """
            # Get the unscaled and unweighted training and validation points per fold
            trainingData, valData = df[df[foldCol] != fold], df[df[foldCol] == fold]

            # Standardize the training data; keep the foldCol using mean=0 and stdDev=1
            scaler_k = StandardScaler()
            scaler_k.fit(trainingData[feature_names_in_ + [foldCol]])
            scaler_k.scale_ = trainingData[feature_names_in_ + [foldCol]].std().tolist()
            scaler_k.mean_[-1], scaler_k.scale_[-1] = 0, 1
            trainingData_scaled, valData_scaled = trainingData.copy(), valData.copy()
            trainingData_scaled[scaler_k.feature_names_in_] = scaler_k.transform(
                trainingData[scaler_k.feature_names_in_]
            )
            valData_scaled[scaler_k.feature_names_in_] = scaler_k.transform(
                valData[scaler_k.feature_names_in_]
            )

            # Weight the data; either weight the data or not (if weights is False)
            if weights is False:
                trainingData_weighted, valData_weighted = (
                    trainingData_scaled,
                    valData_scaled,
                )
            else:
                trainingData_weighted, valData_weighted = (
                    trainingData_scaled * feature_importance,
                    valData_scaled * feature_importance,
                )

            # Calculate the average distance (d_bar_k) only across all training points
            distancesBetweenTrainingPoints = pdist(
                trainingData_weighted[feature_names_in_],
                metric="cityblock"
                if distance_metric == "manhattan"
                else distance_metric,
            )
            d_bar_k = distancesBetweenTrainingPoints.mean()

        # Train a minimum distance classifier and get the nearest neighbor distance between a validation point
        # and the nearest training point
        nn = NearestNeighbors(n_neighbors=1, metric=distance_metric).fit(
            trainingData_weighted[feature_names_in_]
        )
        d_k, _ = nn.kneighbors(valData_weighted[feature_names_in_])

        # Calculate the dissimilarity index for each out-of-fold point (DI_k)
        if method == "waywiser":
            DI_k = d_k / d_bar_k
            d_bar_ks.append(d_bar_k)
        else:
            DI_k = d_k / d_bar
        DIs.append(DI_k)

    # Calculate the DI threshold
    DIs = np.concatenate(DIs).flatten()
    Q1, Q3 = np.percentile(DIs, 25), np.percentile(DIs, 75)
    IQR = Q3 - Q1
    DI_threshold = Q3 + 1.5 * IQR

    # Calculate the DIs for every single new data point of X (pixels or rows)
    if isinstance(X, ee.Image):
        # Scale and weight the image X
        meanImage = (
            ee.Dictionary.fromLists(
                scaler.feature_names_in_.tolist(), scaler.mean_.tolist()
            )
            .toImage()
            .select(feature_names_in_)
        )
        stdImage = (
            ee.Dictionary.fromLists(
                scaler.feature_names_in_.tolist(), scaler.scale_.tolist()
            )
            .toImage()
            .select(feature_names_in_)
        )
        image_scaled = X.select(feature_names_in_).subtract(meanImage).divide(stdImage)
        # Weight the image
        if weights is False:
            weightDict = ee.Dictionary.fromLists(
                feature_names_in_, np.repeat(1, len(feature_names_in_)).tolist()
            )
            X_weighted = image_scaled
        else:
            weightDict = ee.Dictionary.fromLists(
                feature_importance[feature_names_in_].index.tolist(),
                feature_importance[feature_names_in_].values.tolist(),
            )
            featureImportanceImg = (
                ee.Dictionary.fromLists(
                    feature_importance[feature_names_in_].index.tolist(),
                    feature_importance[feature_names_in_].values.tolist(),
                )
                .toImage()
                .select(feature_names_in_)
            )
            X_weighted = image_scaled.multiply(featureImportanceImg)

    else:
        # Scale the ee.FeatureCollection X
        if weights is False:
            weightDict = ee.Dictionary.fromLists(
                feature_names_in_, np.repeat(1, len(feature_names_in_)).tolist()
            )
        else:
            weightDict = ee.Dictionary.fromLists(
                feature_importance[feature_names_in_].index.tolist(),
                feature_importance[feature_names_in_].values.tolist(),
            )
        meanDict = ee.Dictionary.fromLists(
            scaler.feature_names_in_.tolist(), scaler.mean_.tolist()
        )
        stdDict = ee.Dictionary.fromLists(
            scaler.feature_names_in_.tolist(), scaler.scale_.tolist()
        )
        X_weighted = X.select(feature_names_in_).map(
            partial(
                scaleAndWeightFC,
                fixedProp=[],
                meanDict=meanDict,
                stdDict=stdDict,
                weightDict=weightDict,
            )
        )

    # Scale and weight the ee.FeatureCollection containing the training data
    meanDict = ee.Dictionary.fromLists(
        scaler.feature_names_in_.tolist(), scaler.mean_.tolist()
    )
    stdDict = ee.Dictionary.fromLists(
        scaler.feature_names_in_.tolist(), scaler.scale_.tolist()
    )
    fc_weighted = fc.select(feature_names_in_ + ["Index"]).map(
        partial(
            scaleAndWeightFC,
            fixedProp=["Index"],
            meanDict=meanDict,
            stdDict=stdDict,
            weightDict=weightDict,
        )
    )

    # Train a minimum distance classifier and compute for new data point in X the distance to the nearest training point
    trainedClassifier = (
        ee.Classifier.minimumDistance(distance_metric)
        .setOutputMode("REGRESSION")
        .train(fc_weighted, "Index", feature_names_in_)
    )
    X_d = X_weighted.classify(trainedClassifier, "distanceToNearestTrainingPoint")

    # Calculate the dissimilarity index for every new data point in X
    if method == "waywiser":
        d_bar = np.mean(d_bar_ks)
    if isinstance(X, ee.Image):
        DI = X_d.divide(ee.Image.constant(d_bar)).rename("dissimilarityIndex")
    else:
        DI = X_d.map(
            lambda f: f.set(
                "dissimilarityIndex",
                f.getNumber("distanceToNearestTrainingPoint").divide(d_bar),
            )
        )

    # Calculate the area of applicability (AOA) as the area where the DI is below the threshold
    if isinstance(X, ee.Image):
        AOA = DI.lte(DI_threshold).rename("AOA")
        AOA = AOA.addBands(DI).set("DI_threshold", DI_threshold)
    else:
        AOA = DI.map(
            lambda f: f.set("AOA", f.getNumber("dissimilarityIndex").lte(DI_threshold))
        )
        AOA = AOA.set("DI_threshold", DI_threshold)

    return AOA


def OutlierDisplay(
    data,
    outlierColumn,
    columnsToPlot=None,
    p=1,
    sharey=False,
    palette=None,
    split=True,
    inner="quartile",
    bw_adjust=2,
    savePlots=None,
):
    """Plot the outliers from a dataframe.

    This function generates an outlier plot that visualizes the distribution of all the data and the distribution of the
    outliers. Each column in the dataframe is plotted as a separate violin plot. The plot can be limited to the xth
    percentile of the data in order to better visualize the data. The plot can be split into two parts.
    One can provide separate seaborn plot parameters to adjust the plot and the plot can be saved to a specified path.

    Parameters
    ----------
    data : pd.DataFrame
        The dataframe containing the data to plot.
    outlierColumn : str
        The column defining which row is an outlier. This column needs to be a binary column with 0 (no outlier)
        and 1 (outlier).
    columnsToPlot : list, optional
        The columns to plot. The default is None, meaning all columns of the data are plotted.
    p : float, optional
        The percentile of the data to limit the plot to. The default is 1, meaning no limit.
    sharey : bool, optional
        Whether to share the y-axis across the plots. The default is None, meaning the y-axis is not shared.
    palette : palette name, list, or dict, optional
        The palette to use for the plot. The default is None, meaning the default seaborn palette is used.
        For more information, read the seaborn documentation for violinplot.
    split : bool, optional
        Whether to split the plot into two parts. The default is None, meaning the plot is not split.
        For more information, read the seaborn documentation for violinplot.
    inner : str, optional
        The type of plot to draw inside the violins. The default is 'quartile'.
        For more information, read the seaborn documentation for violinplot.
    bw_adjust : float, optional
        The bandwidth adjustment for the kernel density estimate. The default is 2.
        For more information, read the seaborn documentation for violinplot.
    savePlots : str, optional
        The path to save the plots to. The default is None, meaning the plot is not saved.

    """

    # Set defaults
    columnsToPlot = data.columns.tolist() if columnsToPlot is None else columnsToPlot
    columnsToPlot = [column for column in columnsToPlot if column != outlierColumn]

    # Generate the plot
    violinPlotData = pd.melt(
        data[columnsToPlot + [outlierColumn]],
        id_vars=[outlierColumn],
        var_name="variable",
        value_name="value",
    )
    g = sns.FacetGrid(
        violinPlotData,
        col="variable",
        hue=outlierColumn,
        palette=palette,
        sharey=sharey,
    )
    g.map(
        sns.violinplot,
        outlierColumn,
        "value",
        split=split,
        inner=inner,
        bw_adjust=bw_adjust,
        order=[0, 1],
    )
    g.set_titles("{col_name}")
    g.set_axis_labels(" ", "Value")
    g.set_xticklabels(["All data", "Outliers"])
    percentiles = violinPlotData.groupby("variable")["value"].quantile(p)[columnsToPlot]
    for ax, variable in zip(g.axes.flat, percentiles.index):
        ymax = percentiles[variable]
        ax.set_ylim(0, ymax)
    if savePlots is not None:
        plt.savefig(savePlots + "/outliers.png", dpi=400)
    # plt.show()


def ResidualsDisplay(
    y_true,
    y_pred,
    kind="density",
    p=1,
    gridsize=50,
    norm=None,
    cmap="coolwarm",
    c=None,
    savePlots=None,
    i=None,
):
    """Plot the model residuals.

    This function generates the residuals plot. Its is similar to the PredictionErrorDisplay function from sklearn, but
    it adds some functionality. The plot type is by default 'density' but i can also be set to 'scatter'. The plot can
    be limited to the xth percentile of the data for better visualization. The gridsize is the number of hexagons in the
    x-direction. The norm parameter is used to normalize the colors. The cmap parameter is the colormap used for the
    plot. The c parameter is the color of the points in the scatter plot.

    Parameters
    ----------
    y_true : array-like of shape (n_samples,) or (n_samples, n_outputs)
        Ground truth (correct) target values.
    y_pred : array-like of shape (n_samples,) or (n_samples, n_outputs)
        Estimated target values.
    kind : str, optional
        The plot type, either 'density' for a density plot or 'scatter' for a scatter plot. The default is 'density'.
    p : float, optional
        The percentile of the data to limit the plot to. The default is 1, meaning no limit.
    gridsize : int, optional
        For density plot, the number of hexagons in the x-direction. The default is 30.
    norm : bool, optional
        Whether to normalize the colors. The default is False.
    cmap : str, optional
        The colormap used for the density plot. The default is 'coolwarm'.
    c : array-like or list of colors or color, optional
        The marker colors in the scatter plot. The default is None.
    savePlots : str, optional
        The path to save the plots to. The default is None.
    i : str or int, optional
        The iteration number. The default is None.

    """

    # Checks
    if not isinstance(i, str):
        if i is None:
            i = ""
        else:
            i = "_" + str(int(i))
    else:
        i = "_" + i
    if norm is True:
        norm = mcolors.LogNorm()
    else:
        norm = None
    if kind not in ["density", "scatter"]:
        raise ValueError(
            "The plot type must be either 'density' or 'scatter'. Default is 'density'."
        )
    # lower = min(y_true.min(), y_pred.min())
    # if lower > 0:
    #     lower = 0

    # Limit the data to the xth percentile of the data
    limit = max(y_true.quantile(p), y_pred.quantile(p))
    df = pd.DataFrame({"y_true": y_true, "y_pred": y_pred})
    df = df[(df["y_true"] < limit) & (df["y_pred"] < limit)]
    y_true, y_pred = df["y_true"], df["y_pred"]

    # Calculate the residuals
    residuals = y_true - y_pred

    # Generate the plot
    g = (gridsize, gridsize)
    if kind == "density":
        plt.hexbin(
            y_pred,
            residuals,
            gridsize=g,
            cmap=cmap,
            edgecolors="none",
            mincnt=1,
            norm=norm,
        )
        # plt.gca().set_aspect('equal', adjustable='box')
    elif kind == "scatter":
        plt.scatter(y_pred, residuals, c=c)
    plt.axline((0, 0), slope=0, ls="--", c=".3")
    plt.colorbar(label="Density")
    # plt.xlim(lower, limit); plt.ylim(lower, limit)
    plt.xlabel("Predicted values")
    plt.ylabel("Residuals (actual - predicted)")
    if p < 1:
        plt.title("Residuals of " + str(p * 100) + "% of the data")
    if savePlots is not None:
        plt.savefig(savePlots + "/predVsObserved" + i + ".png", dpi=400)
    plt.show()
