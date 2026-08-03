"""
`model_selection` includes utilities to fine-tune the parameters of a GEE estimator.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

import concurrent.futures
import math
import os
import time
import warnings
from itertools import cycle, groupby, islice, product

import ee
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from geemap import ee_to_df
from hkmeans import HKMeans
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.spatial.distance import squareform
from scipy.stats import ks_2samp, wasserstein_distance
from sklearn.decomposition import PCA
from sklearn.metrics import DistanceMetric
from sklearn.neighbors import BallTree

from .metrics import AES, MAE, R2, RMSE, RSS, TSS
from .utils.sampling import generate_points
from .utils.utils import createFolder


def kNNDM(
    tpoints,
    mask,
    sampling="regular",
    k=10,
    maxp=0.5,
    clustering="hierarchical",
    linkf="ward",
    samplesize=1000,
    c=100,
    n_iter_no_change=10,
    p=0.05,
    seed=None,
    savePlots=None,
    saveFolds=None,
    i=None,
    v=True,
):
    """Function that assigns folds for cross-validation using k-nearest neighbour distance matching.

    This function assigns folds for cross-validation using k-nearest neighbour distance matching. It is based on
    the paper by [Linnenbrink et al. (2023)](https://doi.org/10.5194/egusphere-2023-1308).
    The function is recreated from the CAST implementation in R: https://search.r-project.org/CRAN/refmans/CAST/html/knndm.html
    An early stopping criterion is implemented to speed up the process. It will stop creating clusters if the Wasserstein distance
    does not improve for `n_iter_no_change` iterations.

    Parameters
    ----------
    tpoints : GeoDataFrame
        A GeoDataFrame containing the training points.
    mask : ee.Image
        An ee.Image across which the prediction points will be sampled from.
    sampling : str, optional
        The sampling method used to generate the prediction points. The default is 'regular'.
    k : int, optional
        The number of folds. The default is 10.
    maxp : float, optional
        The maximum proportion of points that can be in a fold. The default is 0.5.
    clustering : str, optional
        The clustering method used to assign folds. The default is 'hierarchical'.
    linkf : str, optional
        The linkage function used for hierarchical clustering. The default is 'ward'.
    samplesize : int, optional
        The number of prediction points to generate. The default is 1000.
    c : int, optional
        The number of clusters to try out. The default is 100.
    n_iter_no_change : int, optional
        The number of iterations without improvement to stop the clustering. The default is 10.
    p : float, optional
        The p-value used for the Kolmogorov-Smirnov test. The default is 0.05.
    seed : int, optional
        The seed used for the random number generator. The default is None.
    savePlots : str, optional
        The path to save the plots to. The default is None.
    saveFolds : str, optional
        The path to save the folds to. The default is None.
    i : str or int, optional
        The iteration number. The default is None.
    v : bool, optional
        Whether to print the progress. The default is True.

    Returns
    -------
    tpoints_wFoldID : GeoDataFrame
        The training points with the assigned fold IDs.
    W_final : float
        The Wasserstein distance of the best performing fold assignment.

    """

    def calculateDistanceAcrossFolds(df, dist, lonCol, latCol):
        foldList = []
        for fold in sorted(df["foldID"].drop_duplicates()):
            inFold = df.loc[df["foldID"] == fold]
            outFold = df.loc[df["foldID"] != fold]
            # Calculate the distance using k-d tree distance metric
            tree = BallTree(outFold[[latCol, lonCol]], metric=dist)
            dists, ilocs = tree.query(inFold[[latCol, lonCol]])
            inFold = inFold.copy()
            inFold["Out-of-Fold"] = dists.flatten() * 6367
            foldList.append(inFold)
        return pd.concat(foldList).sort_index()

    # Prior checks
    # if not isinstance(tpoints, GeoDataFrame): print('`tpoints` must be a GeoDataFrame'); return
    if clustering not in ["kmeans", "hierarchical"]:
        raise Exception("`clustering` must be one of `kmeans` or `hierarchical`")
    if not (maxp < 1) & (maxp > 1 / k):
        raise Exception("`maxp` must be strictly between 1/k and 1")
    if not isinstance(i, str):
        if i is None:
            i = ""
        else:
            i = "_" + str(int(i))
    else:
        i = "_" + i
    nrOfPoints = len(tpoints)
    if (nrOfPoints > 10000) and (clustering == "hierarchical"):
        warnings.warn(
            "\nYou run this code with >10,000 observations and hierarchical clustering. This can take a very long time.\n "
            "Consider using kmeans clustering or a bootstrap approach for your analysis.",
            RuntimeWarning,
            stacklevel=2,
        )

    # Prior setup
    if savePlots is not None and not os.path.exists(savePlots):
        os.makedirs(savePlots)
    if savePlots is not None and i is not None:
        ecdf_path, map_path = (
            os.path.join(savePlots, "foldAssignment_ecdfs"),
            os.path.join(savePlots, "foldAssignment_maps"),
        )
        if not os.path.exists(ecdf_path):
            os.makedirs(ecdf_path)
        if not os.path.exists(map_path):
            os.makedirs(map_path)
    if saveFolds is not None and not os.path.exists(saveFolds):
        os.makedirs(saveFolds)
    crs = tpoints.crs.to_string()
    lonCol, latCol = "x", "y"
    tpoints["x"] = tpoints.get_coordinates().x
    tpoints["y"] = tpoints.get_coordinates().y
    trainingPoints_prep = pd.concat(
        [tpoints["x"], tpoints["y"]], axis=1
    ).drop_duplicates()
    if crs == "EPSG:4326":
        distanceMetric = "haversine"
    else:
        distanceMetric = "euclidean"
    dist = DistanceMetric.get_metric(distanceMetric)  # get the distance metric
    W_final = np.inf  # set the prior estimate of the Wasserstein Distance to infinity

    # Generate the prediction points
    t1 = time.time()
    if seed is not None:
        if i is not None:
            seed = seed + int(i.replace("_", ""))
        rs = np.random.RandomState(seed)
        seed = rs.randint(0, 1e6)
    predictionPoints = pd.DataFrame(
        generate_points(
            n=samplesize, sampling_type=sampling, mask=mask, seed=seed, crs=crs, v=v
        ),
        columns=["x", "y"],
    )
    print(int(time.time() - t1), "seconds to generate the prediction points.")

    # Reformat the points
    trainingPoints = trainingPoints_prep
    if distanceMetric == "haversine":
        trainingPoints = np.deg2rad(trainingPoints)
        predictionPoints = np.deg2rad(predictionPoints)

    ### Gj (sample2sample) and Gij (sample2prediction) calculation ###
    # Gj (sample2sample)
    tree = BallTree(trainingPoints[[latCol, lonCol]], metric=dist)
    dists, ilocs = tree.query(trainingPoints[[latCol, lonCol]], k=2)
    distToItself, nndist = np.array(list(zip(*dists)))
    Gj = pd.DataFrame({"sample-to-sample": nndist * 6367}, columns=["sample-to-sample"])
    # Gij (sample2prediction)
    dists, ilocs = tree.query(predictionPoints[[latCol, lonCol]], k=2)
    Gij = pd.DataFrame(
        {"sample-to-prediction": dists.flatten() * 6367},
        columns=["sample-to-prediction"],
    )

    ### Kolmogorov-Smirnov Test ###
    pvalue = ks_2samp(
        Gj.dropna()["sample-to-sample"],
        Gij.dropna()["sample-to-prediction"],
        alternative="greater",
    ).pvalue

    ### If pvalue >= p, assign random folds,
    # otherwise, try out different clusters
    if pvalue < p:
        # Build grid of number of clusters to try - we sample low numbers more intensively
        clustgrid = np.unique(
            np.round(
                np.exp(
                    np.linspace(
                        start=math.log(k),
                        stop=math.log(len(trainingPoints) - 2),
                        num=int(c),
                    )
                )
            ).astype(int)
        )

        # Compute 1st PC for ordering clusters
        trainingPoints_centered = trainingPoints - trainingPoints.mean()
        pca = PCA(n_components=1).fit(trainingPoints_centered)

        # Build a distance matrix for the hierarchical clustering
        if clustering == "hierarchical":
            distMatrix = dist.pairwise(trainingPoints[[latCol, lonCol]].to_numpy())
            if distanceMetric == "haversine":
                distMatrix = distMatrix * 6373
            distMatrix = squareform(distMatrix)

        # Loop over the clusters
        listOfW = []
        iter_no_change = 0
        for nk in clustgrid:
            # Create nk clusters
            if clustering == "hierarchical":
                clusterArray = cut_tree(
                    linkage(distMatrix, method=linkf), n_clusters=nk
                )
                trainingPoints["cluster"] = clusterArray
            elif clustering == "kmeans":
                clusterArray = (
                    HKMeans(
                        n_clusters=nk,
                        random_state=42,
                        n_init=1,
                        n_jobs=-1,
                        max_iter=10,
                        verbose=False,
                    )
                    .fit(trainingPoints.values)
                    .labels_
                )
                trainingPoints["cluster"] = clusterArray
            # Compute cluster centroids and apply PC loadings to shuffle along the 1st dimension
            clusters = trainingPoints.groupby("cluster").mean()
            clusters["PC_loading"] = pca.transform(clusters)
            # Merge cluster; except for big ones with proportions > 1/k
            clusters["Proportion"] = (
                trainingPoints.groupby("cluster")
                .count()
                .apply(lambda x: x / x.sum())[latCol]
            )
            # Big clusters dont need to be merged
            final_clusters = (
                pd.DataFrame(clusters[clusters["Proportion"] > 1 / k])
                .reset_index()
                .rename(columns={"index": "foldID"})
                .set_index("cluster")
            )
            final_clusters["foldID"] = range(0, len(final_clusters))
            # Smaller clusters get merged along 1st PC dimension
            remaining_clusters, remaining_foldIds = (
                clusters[clusters["Proportion"] <= 1 / k].sort_values("PC_loading"),
                list(range(len(final_clusters), k)),
            )
            remaining_clusters["foldID"] = list(
                remaining_foldIds * int(np.ceil(nk / len(remaining_foldIds)))
            )[0 : len(remaining_clusters)]
            # final_clusters = pd.concat([final_clusters,remaining_clusters.reset_index().rename(columns={'index':'foldID'})]).set_index('cluster')['foldID'] + 1
            final_clusters = (
                pd.concat([final_clusters, remaining_clusters])["foldID"] + 1
            )
            # Add the clusters to the training data
            trainingPoints_wFoldId = trainingPoints.merge(
                final_clusters,
                how="left",
                left_on="cluster",
                right_on=final_clusters.index,
            ).drop(columns=["cluster"])

            # Compute out-of-fold NN distance
            trainingPoints_wFoldId = calculateDistanceAcrossFolds(
                trainingPoints_wFoldId, dist, lonCol, latCol
            )
            # Compute Wasserstein distance metric
            W = wasserstein_distance(
                trainingPoints_wFoldId["Out-of-Fold"].dropna(),
                Gij["sample-to-prediction"].dropna(),
            )
            listOfW.append(W)
            # Keep fold IDs for smallest W
            if W < W_final:
                W_final = W
                foldIDs = trainingPoints_wFoldId
                iter_no_change = 0
            else:
                iter_no_change += 1
            # Stop if no improvement in n_iter_no_change iterations
            if iter_no_change == n_iter_no_change:
                break

        # Add the fold ids to the tpoints
        tpoints_wFoldID = tpoints.merge(
            pd.concat(
                [trainingPoints_prep.reset_index(drop=True), foldIDs["foldID"]], axis=1
            ),
            how="left",
            on=[latCol, lonCol],
        )
        # Add the Wasserstein Distance as a column
        tpoints_wFoldID["W"] = W_final
        if saveFolds is not None:
            tpoints_wFoldID.drop(columns=["x", "y"]).to_csv(
                saveFolds + "/foldAssignment" + i + ".csv", index=False
            )

    else:
        # Add random fold ids
        trainingPoints_prep = trainingPoints_prep.sample(frac=1, random_state=42)
        trainingPoints_prep["foldID"] = list(
            islice(cycle(list(np.arange(k) + 1)), len(trainingPoints_prep))
        )
        # Add the fold ids to the tpoints
        tpoints_wFoldID = tpoints.merge(
            trainingPoints_prep, how="left", on=[latCol, lonCol]
        )
        if saveFolds is not None:
            tpoints_wFoldID.drop(columns=[latCol, lonCol]).to_csv(
                saveFolds + "/foldAssignment" + i + ".csv", index=False
            )

    # Plot empirical cumulative distribution functions
    ecdf = sns.ecdfplot(
        log_scale=False,
        data=[
            Gj["sample-to-sample"].values,
            Gij["sample-to-prediction"].values,
            foldIDs["Out-of-Fold"].values,
        ],
    )
    ecdf.set(
        xlabel="Geographic distance (km)",
        ylabel="Cumulative Distributions of NNDs",
        title="Best performing fold assignment (W = " + str(round(W_final)) + ")",
    )
    leg = plt.legend(
        labels=["Out-of-Fold", "Sample-to-Prediction", "Sample-to-Sample"], loc=4
    )
    leg._legend_box.align = "left"
    plt.fill(
        np.append(
            ecdf.get_lines()[0].get_data()[0], ecdf.get_lines()[1].get_data()[0][::-1]
        ),
        np.append(
            ecdf.get_lines()[0].get_data()[1], ecdf.get_lines()[1].get_data()[1][::-1]
        ),
        alpha=0.2,
        color="grey",
    )
    figure = ecdf.get_figure()
    plt.figure(figsize=(8, 4))
    figure.tight_layout()
    figure.show()
    if savePlots is not None and i is None:
        figure.savefig(savePlots + "/kNNDM_foldAssignment_ecdf.png", dpi=400)
    else:
        figure.savefig(ecdf_path + "/kNNDM_foldAssignment_ecdf" + i + ".png", dpi=400)

    # Plot distributions
    map = sns.scatterplot(
        data=tpoints_wFoldID, x=lonCol, y=latCol, hue="foldID", palette="deep", s=5
    )
    map.set(xlabel="Longitude", ylabel="Latitude")
    plt.legend(title="Fold #", loc=3)
    figure = map.get_figure()
    figure.tight_layout()
    figure.show()
    if savePlots is not None and i is None:
        figure.savefig(savePlots + "/kNNDM_foldAssignment_map" + i + ".png", dpi=400)
    else:
        figure.savefig(map_path + "/kNNDM_foldAssignment_map" + i + ".png", dpi=400)

    return tpoints_wFoldID.drop(columns=[latCol, lonCol]), W_final


def makeParameterGrid(dictionary):
    """Generate a parameter grid from all combinations of the parameters for grid searching."""
    return [
        dict(zip(dictionary.keys(), params)) for params in product(*dictionary.values())
    ]


class eeGridSearchCV:
    """Class to perform a grid search procedure on a GEE classifier.

    eeGridSearchCV is implemented in a similar way to the GridSearchCV class from scikit-learn.
    The class takes an estimator and a parameter grid as input.
    It then fits the estimator on the training data for each combination of parameters and scores the estimator
    based on the specified cross-validation procedure.

    Important members are fit, score and predict.

    Parameters
    ----------
    estimator : ee.Classifier
        The base GEE classifier to be tuned.
    param_grid : dict or list of dictionaries
        Dictionary with parameters names (string) as keys and lists of parameter settings to try as values,
        or a list of such dictionaries, in which case the grids spanned by each dictionary in the list are explored.
        This enables searching over any sequence of parameter settings.
    fc : ee.FeatureCollection
        The feature collection that contains the training data and the cross-validation folds.
    cP : str
        The name of the property of interest (y).
    iP : list
        The list of input properties (X).
    foldCols : str or list of str, default='foldID'
        The name(s) of the column(s) that contain the fold assignments.
    outputNames : str or list of str, default=None
        The name(s) of the column(s) that should be given to the predicted values.
    globalScoring : bool, default=True
        Whether to compute the scores for each fold separately or across the entire dataset.

    Attributes
    ----------
    classifiers_ : list of ee.Classifier
        A list of all the classifiers that are fitted during the grid search procedure.
    foldAssignments_ : list of list of int
        A list of the fold assignments for each fold column.
    foldCols_ : str or list of str
        The name(s) of the column(s) that contain the fold assignments.


    Returns
    -------
    scores : list of ee.Feature
        A list of ee.Features that contain the scores for each classifier.

    """

    def __init__(self, estimator: ee.Classifier, param_grid, foldCols="foldID"):
        """Class to perform a grid search procedure on a GEE classifier."""
        self.estimator = estimator
        self.param_grid = param_grid
        self.foldCols = foldCols
        self.scores_ = None
        self.assetIds_ = None
        self.assetId_ = None
        self._prepare_grid()

    def _prepare_grid(self):
        """Prepare the parameter grid."""
        estimator_info = self.estimator.getInfo()
        estimator_dict, estimator_mode = (
            estimator_info["classifier"],
            estimator_info["mode"],
        )
        estimator_type = estimator_dict.pop("type")

        if any(isinstance(value, list) for value in self.param_grid.values()):
            self.param_grid = makeParameterGrid(self.param_grid)
        elif isinstance(self.param_grid, dict):
            self.param_grid = [self.param_grid]

        for d in self.param_grid:
            d.update(estimator_dict)

        self.classifiers_ = [
            {
                "parameters": str(d),
                "mode": estimator_mode,
                "type": estimator_type,
                "classifier": self._get_classifier(estimator_type, estimator_mode, d),
            }
            for d in self.param_grid
        ]

    def _get_classifier(self, ctype, mode, arguments):
        """Function to get a GEE classifier."""
        if ctype == "Classifier.amnhMaxent":
            clf = ee.Classifier.amnhMaxent(**arguments).setOutputMode(mode)
        if ctype == "Classifier.libsvm":
            clf = ee.Classifier.libsvm(**arguments).setOutputMode(mode)
        if ctype == "Classifier.minimumDistance":
            clf = ee.Classifier.minimumDistance(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileCart":
            clf = ee.Classifier.smileCart(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileGradientTreeBoost":
            clf = ee.Classifier.smileGradientTreeBoost(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileKNN":
            clf = ee.Classifier.smileKNN(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileNaiveBayes":
            clf = ee.Classifier.smileNaiveBayes(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileRandomForest":
            clf = ee.Classifier.smileRandomForest(**arguments).setOutputMode(mode)
        else:
            raise ValueError(
                "The specified classifier is not supported by this function."
            )
        return clf

    def _compute_regression_scores(self, fc, cP, outputName, globalScoring=True):
        """Function to compute the regression scores."""
        # Compute the scores
        if globalScoring:
            rss = RSS(fc, cP, outputName)
            aes = AES(fc, cP, outputName)
            scoreDict = {"RSS" + outputName: rss, "AES" + outputName: aes}
        else:
            r2 = R2(fc, cP, outputName)
            rmse = RMSE(fc, cP, outputName)
            mae = MAE(fc, cP, outputName)
            scoreDict = {
                "R2" + outputName: r2,
                "RMSE" + outputName: rmse,
                "MAE" + outputName: mae,
            }
        return scoreDict

    def _compute_classification_scores(
        self, fc, cP, outputName, order=None, globalScoring=True
    ):
        """Function to compute the classification scores."""
        # Compute the scores
        errorMatrix = fc.errorMatrix(cP, outputName, order)
        accuracy = errorMatrix.accuracy()
        kappa = errorMatrix.kappa()
        ######## !! this needs more work: precision, recall, f1, etc.
        return {"Accuracy" + outputName: accuracy, "Kappa" + outputName: kappa}

    def _fitClassifier(self, c, fc, cP, iP, foldCols, outputNames, foldAssignments):
        """Function to fit a classifier across different folds."""
        # Get the classifier properties
        clf, mode, params, ctype = (
            c["classifier"],
            c["mode"],
            eval(c["parameters"]),
            c["type"],
        )
        # Loop over the foldAssignments
        classifiedFoldAssignments = []
        for _, folds in enumerate(foldAssignments):
            classifiedFolds = []
            # Loop over the folds
            for f, fold in enumerate(folds):
                train, test = (
                    fc.filter(ee.Filter.neq(foldCols[_], ee.Number(int(fold)))),
                    fc.filter(ee.Filter.eq(foldCols[_], ee.Number(int(fold)))),
                )
                clf_trained = clf.train(train, cP, iP)
                classified = test.classify(clf_trained, outputNames[_])
                classifiedFolds.append(classified)
            classifiedFoldAssignments.append(classifiedFolds)
        return classifiedFoldAssignments

    # def _refit(self, c, fc, cP, iP, foldCols, outputNames):
    #     # Get the classifier properties
    #     clf, mode, params, ctype = c['classifier'], c['mode'], eval(c['parameters']), c['type']
    #
    #     # If the classifier is a RandomForest, split the model into smaller models that fit into an explain object
    #     if ctype == 'Classifier.smileRandomForest':
    #         # Check if the whole model fits into the explain object
    #         explain = clf.train(fc, cP, iP).explain().getInfo()
    #         trees = explain['trees']
    #         nrOfTrees = explain['numberOfTrees']
    #         if (len(trees) == nrOfTrees) and (trees[-1].endswith('*\n')):
    #             pass
    #         elif (len(trees) == 1) and not (trees[-1].endswith('*\n')):
    #             warnings.warn('The RandomForest is too large to fit into an explain object and thus '
    #                           'cannot be downloaded for SHAP analysis.', RuntimeWarning, stacklevel=2)
    #         else:
    #             warnings.warn('The RandomForest is too large to fit into a single explain object and will thus '
    #                           'be split apart.', RuntimeWarning, stacklevel=2)
    #             # Split the model into smaller models
    #             num_chunks = int(np.ceil(nrOfTrees / len(trees)))
    #             listOfNrOfTrees = self._chunk_number(nrOfTrees, num_chunks)
    #             # Increase the seed for each chunk
    #             clf = []
    #             listOfParams = []
    #             for _, numberOfTrees in enumerate(listOfNrOfTrees):
    #                 p = params.copy()
    #                 p['numberOfTrees'], p['seed'] = numberOfTrees, p['seed'] + _
    #                 clf.append(self._get_classifier(ctype, mode, p))
    #                 listOfParams.append(p)
    #             # Loop over the foldAssignments
    #             for _, folds in enumerate(foldAssignments):
    #                 classifiedFolds = []
    #                 # Loop over the folds
    #                 for f, fold in enumerate(folds):
    #                     train, test = fc.filter(ee.Filter.neq(foldCols[_], ee.Number(int(fold)))), fc.filter(ee.Filter.eq(foldCols[_], ee.Number(int(fold))))
    #                     # Train the chunked models
    #                     listOfTrainedModels = [clf_.train(train, cP, iP) for clf_ in clf]
    #                     # Classify the test data
    #                     listOfONs = []
    #                     for i, clf_trained in enumerate(listOfTrainedModels):
    #                         oN = 'prediction_' + str(i)
    #                         listOfONs.append(oN)
    #                         test = test.classify(clf_trained, oN)
    #                     test = test.makeArray(listOfONs, 'prediction')
    #                     classified = (test.map(lambda f: f.set(outputNames[_], f.getArray('prediction').reduce(ee.Reducer.mean(),[0]).get([0])))
    #                                   .select(train.first().propertyNames().add(outputNames[_])))
    #                     classifiedFolds.append(classified)
    #                 classifiedFoldAssignments.append(classifiedFolds)
    #             c = {'parameters': str(listOfParams),
    #                  'mode': mode,
    #                  'type': ctype,
    #                  'classifier': clf
    #                     }
    #             return c, classifiedFoldAssignments
    #

    def _scoreClassifier(
        self, classifiedFolds, fc, cP, mode, outputNames, globalScoring
    ):
        """Function to score a classifier across different folds."""
        # Get the scores for each fold
        scores = []
        for fold in range(len(classifiedFolds[0])):
            fold_scores = {}
            for _ in range(len(classifiedFolds)):
                if mode == "REGRESSION":
                    fold_scores.update(
                        self._compute_regression_scores(
                            classifiedFolds[_][fold], cP, outputNames[_], globalScoring
                        )
                    )
                if mode == "CLASSIFICATION":
                    fold_scores.update(
                        self._compute_classification_scores(
                            classifiedFolds[_][fold], cP, outputNames[_], globalScoring
                        )
                    )
            scores.append(fold_scores)
        # Set the scores as properties of an ee.FeatureCollection
        scoringFC = ee.FeatureCollection(
            [ee.Feature(ee.Geometry.Point([0, 0])).set(d) for d in scores]
        )
        # Calculate overall scores
        if globalScoring:
            scores_overall = {}
            # Compute Total Sum of Square (TSS) across the classProperty (cP)
            tss = TSS(fc, cP)
            for oN in outputNames:
                mae = scoringFC.aggregate_sum("AES" + oN).divide(fc.size()).abs()
                rss = scoringFC.aggregate_sum("RSS" + oN)
                r2 = ee.Number(1).subtract(rss.divide(tss))
                rmse = rss.divide(fc.size()).sqrt()
                scores_overall.update(
                    {"R2" + oN: r2, "RMSE" + oN: rmse, "MAE" + oN: mae}
                )
        else:
            scores_overall = {}
            for key in scores[0].keys():
                scores_overall.update({key + "_mean": scoringFC.aggregate_mean(key)})
                scores_overall.update({key + "_std": scoringFC.aggregate_total_sd(key)})
        return scores_overall

    def fit(
        self,
        fc: ee.FeatureCollection,
        cP: str,
        iP: list,
        outputNames=None,
        globalScoring=True,
        refit=False,
    ):
        """Fit the model using the classProperty (y) and the inputProperties (X) from the ee.FeatureCollection."""
        # Setups
        foldCols = self.foldCols
        self.foldCols_ = foldCols
        if isinstance(foldCols, str):
            foldCols = [foldCols]
        if outputNames is None:
            outputNames = ["prediction_" + foldCol for foldCol in foldCols]
        foldAssignments = [
            fc.aggregate_array(foldCol).distinct().sort().getInfo()
            for foldCol in foldCols
        ]
        self.foldAssignments_ = foldAssignments
        # Checks
        nrOfFolds = len(foldAssignments[0])
        if not all(len(item) == nrOfFolds for item in foldAssignments):
            raise ValueError(
                "The number of folds in the fold columns are not equal. Please run the algorithm with each column separately."
            )
        if any(len(folds) == 0 for folds in foldAssignments):
            raise ValueError(
                "Cannot find the fold column in the ee.FeatureCollection. Please specify a valid fold column."
            )
        if any(
            not all(isinstance(int(fold), int) for fold in folds)
            for folds in foldAssignments
        ):
            raise ValueError(
                "The fold column contains non-numeric values. Please specify a valid fold column."
            )
        # Fit each classifier
        featuresToReturn = []
        for clf in self.classifiers_:
            self.classifiedFolds_ = self._fitClassifier(
                clf, fc, cP, iP, foldCols, outputNames, foldAssignments
            )
            scores = self._scoreClassifier(
                self.classifiedFolds_, fc, cP, clf["mode"], outputNames, globalScoring
            )
            # Save the scores
            featuresToReturn.append(
                ee.Feature(ee.Geometry.Point([0, 0]))
                .set(scores)
                .set("parameters", clf["parameters"])
                .set("mode", clf["mode"])
                .set("type", clf["type"])
            )
        self.scores_ = featuresToReturn

    def export(self, description, assetId, overwrite=False):
        """Export the scores to an asset."""
        try:
            collection = ee.FeatureCollection(self.scores_)
            createFolder(os.path.join(*assetId.split("/")[:-1]), overwrite)
            ee.batch.Export.table.toAsset(
                collection=collection, description=description, assetId=assetId
            ).start()
            self.assetId_ = assetId
            if self.assetIds_ is None:
                self.assetIds_ = [self.assetId_]
            else:
                self.assetIds_.append(self.assetId_)
        except AttributeError:
            raise AttributeError(
                "Please run the `fit` method before trying to export the scores."
            )

    def gatherAssetIds(self, assetId):
        """Gather the assetIds from a folder, a list of assetIds, or a single asset."""
        if isinstance(assetId, str):
            try:
                # In case asset is a folder
                try:
                    self.assetIds_ = [
                        asset["id"] for asset in ee.data.listAssets(assetId)["assets"]
                    ]
                # In case asset is a single asset
                except Exception:
                    self.assetIds_ = [assetId]

            except Exception:
                raise FileNotFoundError(
                    "The specified asset could not be found. Please make sure the asset exists and is accessible."
                )
        if isinstance(assetId, list):
            self.assetIds_ = assetId

    @property
    def cv_results_(self):
        """Return the cross-validated scores."""
        if self.assetIds_ is not None:
            try:
                cv_results = ee_to_df(
                    ee.FeatureCollection(
                        [
                            ee.FeatureCollection(assetId).map(
                                lambda f: f.set("index", n)
                            )
                            for n, assetId in enumerate(self.assetIds_)
                        ]
                    ).flatten()
                )
                cv_results["parameters"] = cv_results["parameters"].apply(eval)
            except Exception:
                raise FileNotFoundError(
                    "The scores could not be retrieved from the asset(s). Please make sure the export was successful."
                )
        else:
            if self.scores_ is None:
                raise AttributeError(
                    "Please run the `fit` method before trying to access cv results."
                )
            try:
                cv_results = ee_to_df(
                    ee.FeatureCollection(
                        [
                            ee.FeatureCollection(sublist).map(
                                lambda f: f.set("index", n)
                            )
                            for n, sublist in enumerate(self.scores_)
                        ]
                    ).flatten()
                )
                cv_results["parameters"] = cv_results["parameters"].apply(eval)

            except Exception:
                raise AttributeError(
                    "The scores could not be retrieved. Please export the scores to asset(s) first or gather the assetIds using the `gatherAssetIds` method."
                )
        return cv_results.set_index("index")

    # def best_estimator_(self, scoring=None):
    #     """ Return the best estimator. Calculates the mean across different models if needed. """
    #     cv_results = self.cv_results_.groupby(['type','mode','parameters']).mean()
    #     if scoring is None:
    #         scoring = 'RMSE' if cv_results['mode'].iloc[0] == 'REGRESSION' else 'Kappa'
    #     else:
    #         if scoring not in cv_results.columns:
    #             raise ValueError('The specified scoring metric is not available in the cv results.')
    #     if scoring in ['RMSE', 'MAE']:
    #         ascending = True
    #     else:
    #         ascending = False

    #
    #
    #
    #  .sort_values('R2_mean', ascending=False).head(1))

    # Get all the FCs
    #     # If they are not there yet, raise error and tell to wait
    #
    # else:
    #     try:
    #         # download directly, if not possible, raise error and tell to export

    # scoring : str, default='RMSE' (Regression) or 'Kappa' (Classification)
    #     Strategy to evaluate the performance of the best cross-validated model. By default, RMSE, MAE and R2 are
    #     computed for regression and accuracy and Kappa for classification tasks.

    # self.classifiers_[n] = c
    # scores = self._scoreClassifier(classifiedFolds, fc, cP, clf['mode'], outputNames, globalScoring)
    # explain = clf.train(fc, cP, iP).explain() #too delete for generalization
    # treeStrings = ee.List(explain.get('trees'))
    # Save the scores
    # featuresToReturn.append(ee.Feature(ee.Geometry.Point([0,0]))
    #                                         .set(scores)
    #                                         .set('parameters',c['parameters'])
    #                                         .set('mode',c['mode'])
    #                                         .set('type',c['type'])
    # .set('nrOfTreeStrings',treeStrings.size())
    # )
    # return featuresToReturn


class eeClassifierFromDF:
    """Class to create a GEE classifier from a pandas dataframe of fitted classifiers.

    eeClassifierFromDF is implemented in a similar way to the GridSearchCV class from scikit
    learn. The class takes a list of fitted classifiers as input and creates a GEE classifier
    from the best fitted classifier.

    Important members are fit, score and predict."""

    def __init__(self, df: pd.DataFrame):
        """Class to initiate GEE classifiers from a list of fits."""
        self.fits = df
        self.assetIds_ = None
        self.cP = None
        self.iP = None
        self._checkInputs()
        self._setupClassifiers()

    def _checkInputs(self):
        """Check the inputs."""
        if not all(col in self.fits.columns for col in ["type", "mode", "parameters"]):
            raise ValueError(
                "The input dataframe does not contain the required columns. Please make sure the input "
                'dataframe contains the columns "type", "mode" and "parameters".'
            )

    def _get_classifier(self, ctype, mode, arguments):
        """Function to get a GEE classifier."""
        if ctype == "Classifier.amnhMaxent":
            clf = ee.Classifier.amnhMaxent(**arguments).setOutputMode(mode)
        if ctype == "Classifier.libsvm":
            clf = ee.Classifier.libsvm(**arguments).setOutputMode(mode)
        if ctype == "Classifier.minimumDistance":
            clf = ee.Classifier.minimumDistance(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileCart":
            clf = ee.Classifier.smileCart(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileGradientTreeBoost":
            clf = ee.Classifier.smileGradientTreeBoost(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileKNN":
            clf = ee.Classifier.smileKNN(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileNaiveBayes":
            clf = ee.Classifier.smileNaiveBayes(**arguments).setOutputMode(mode)
        if ctype == "Classifier.smileRandomForest":
            clf = ee.Classifier.smileRandomForest(**arguments).setOutputMode(mode)
        else:
            raise ValueError(
                "The specified classifier is not supported by this function."
            )
        return clf

    def _setupClassifiers(self):
        """Setup the classifiers."""
        clfs = [
            self._get_classifier(row["type"], row["mode"], row["parameters"])
            for index, row in self.fits.iterrows()
        ]
        self.classifiers_ = clfs

    def _chunk_number(self, number, num_chunks):
        """Function to chunk a number into a list of chunks."""
        average = (
            number // num_chunks
        )  # Integer division to get the average size of each chunk
        remainder = number % num_chunks  # Calculate the remainder for uneven division
        chunks = [average] * num_chunks  # Create a list of chunks with equal sizes
        # Distribute the remainder evenly across the chunks
        for i in range(remainder):
            chunks[i] += 1
        return chunks

    def fit(self, fc, cP: str, iP: list, outputName=None):
        """Fit the model using the classProperty (y) and the inputProperties (X) from the ee.FeatureCollection."""
        # Checks
        if outputName is None:
            outputName = cP + "_prediction"
        if not isinstance(fc, ee.FeatureCollection):
            ValueError("The input for fc needs to be an ee.FeatureCollection.")
        self.cP = cP
        self.iP = iP
        # fc = [fc]
        # elif isinstance(fc, list):
        #     if all(isinstance(item, ee.FeatureCollection) for item in fc):
        #         pass
        #     else:
        #         ValueError('The input for fc needs to be a ee.FeatureCollection or a list of such.')
        # else:
        #     raise ValueError('The input for fc needs to be a ee.FeatureCollection or a list of such.')
        # if not len(self.classifiers_) == len(fc) and not len(self.classifiers_) == 1 and not len(fc) == 1:
        #     raise ValueError('The number of classifiers and ee.FeatureCollections need to be equal or only one '
        #                      'classifier and ee.FeatureCollection can be used.')

        # Setup
        # fits = self.fits
        fc = [fc]
        fc = fc * len(self.fits)
        # if len(fc) == 1:
        # fc = fc * len(self.fits)
        # fits = self.fits
        # elif len(self.fits) == 1:
        #     fits = pd.concat([self.fits] * len(fc), ignore_index=True)
        zipped = zip(fc, self.fits.iterrows())

        # Fit the classifiers
        clf_fitted = []
        clf_explained = []
        for fc, (_, row) in zipped:
            clf = self._get_classifier(row["type"], row["mode"], row["parameters"])
            # If the classifier is a RandomForest, split the model into smaller models that fit into an explain object
            if row["type"] != "Classifier.smileRandomForest":
                clf_fitted.append(clf.train(fc, cP, iP))
                clf_explained.append(clf.explain().getInfo())
            else:
                # Check if the whole model fits into the explain object
                explain = clf.train(fc, cP, iP).explain().getInfo()
                trees = explain["trees"]
                nrOfTrees = explain["numberOfTrees"]
                # If it fits, append the fitted classifier
                if (len(trees) == nrOfTrees) and (trees[-1].endswith("*\n")):
                    clf_fitted.append(clf.train(fc, cP, iP))
                    clf_explained.append(explain)
                # If not even a single tree fits, raise warning and append the fitted classifier
                elif (len(trees) == 1) and not (trees[-1].endswith("*\n")):
                    warnings.warn(
                        "The RandomForest is too large to fit into an explain object and thus "
                        "cannot be downloaded for SHAP analysis.",
                        RuntimeWarning,
                        stacklevel=2,
                    )
                    clf_fitted.append(clf.train(fc, cP, iP))
                    clf_explained.append(None)
                # If the whole model does not fit, split the model into smaller models
                else:
                    # warnings.warn('The RandomForest is too large to fit into a single explain object and will thus '
                    # 'be split apart.', RuntimeWarning, stacklevel=2)
                    print(
                        "The RandomForest is too large to fit into a single explain object and will thus be split apart."
                    )
                    success = False
                    # Split the model into smaller models
                    num_chunks = int(np.ceil(nrOfTrees / len(trees)))
                    while success == False:
                        listOfNrOfTrees = self._chunk_number(nrOfTrees, num_chunks)
                        # Increase the seed for each chunk
                        clf = []
                        for _, numberOfTrees in enumerate(listOfNrOfTrees):
                            p = row["parameters"].copy()
                            p["numberOfTrees"], p["seed"] = numberOfTrees, p["seed"] + _
                            clf.append(
                                self._get_classifier(row["type"], row["mode"], p).train(
                                    fc, cP, iP
                                )
                            )
                        # Save the explains and check if the trees fit fully into explain objects
                        explain = [clf_.explain().getInfo() for clf_ in clf]
                        success = all(
                            [
                                explain_["trees"][-1].endswith("*\n")
                                for explain_ in explain
                            ]
                        )
                        # If not, increase the number of chunks
                        num_chunks += 1
                    clf_fitted.append(clf)
                    clf_explained.append(explain)
        self.classifiers_ = clf_fitted
        self.explainers_ = clf_explained

    def export(self, description, assetId, overwrite=False):
        """Export the classifiers to assets."""
        try:
            listOfAssetIds = []
            createFolder(os.path.join(*assetId.split("/")[:-1]), overwrite)
            for n, clf in enumerate(self.classifiers_):
                if isinstance(clf, ee.Classifier):
                    ee.batch.Export.classifier.toAsset(
                        classifier=clf,
                        description=description + "_" + str(n + 1),
                        assetId=assetId + "_" + str(n + 1),
                    ).start()
                    listOfAssetIds.append(assetId + "_" + str(n + 1))
                elif isinstance(clf, list) and all(
                    isinstance(item, ee.Classifier) for item in clf
                ):
                    for _, clf_sub in enumerate(clf):
                        ee.batch.Export.classifier.toAsset(
                            classifier=clf_sub,
                            description=description
                            + "_"
                            + str(n + 1)
                            + "__"
                            + str(_ + 1)
                            + "_"
                            + str(len(clf)),
                            assetId=assetId
                            + "_"
                            + str(n + 1)
                            + "__"
                            + str(_ + 1)
                            + "_"
                            + str(len(clf)),
                        ).start()
                        listOfAssetIds.append(
                            assetId
                            + "_"
                            + str(n + 1)
                            + "__"
                            + str(_ + 1)
                            + "_"
                            + str(len(clf))
                        )
            self.assetIds_ = listOfAssetIds
        except AttributeError:
            raise AttributeError(
                "Please run the `fit` method before trying to export the classifiers."
            )

    def gatherAssetIds(self, assetId):
        """Gather the assetIds from a folder, a list of assetIds, or a single asset."""
        if isinstance(assetId, str):
            try:
                # In case asset is a folder
                try:
                    self.assetIds_ = [
                        asset["id"] for asset in ee.data.listAssets(assetId)["assets"]
                    ]
                # In case asset is a single asset
                except Exception:
                    self.assetIds_ = [assetId]

            except Exception:
                raise FileNotFoundError(
                    "The specified asset could not be found. Please make sure the asset exists and is accessible."
                )
        if isinstance(assetId, list):
            self.assetIds_ = assetId

    def _predictImage(self, X, outputName, ensembleReducer=None):
        """Predict an ee.Image with the classifiers."""
        predictions = []
        for clf in self.classifiers_:
            if isinstance(clf, ee.Classifier):
                predictions.append(X.classify(clf, outputName))
            elif isinstance(clf, list) and all(
                isinstance(item, ee.Classifier) for item in clf
            ):
                predictions.append(
                    ee.ImageCollection(
                        [X.classify(clf_sub, outputName) for clf_sub in clf]
                    ).mean()
                )
        if ensembleReducer is not None:
            predictions = ee.ImageCollection(predictions).reduce(ensembleReducer)
        return predictions

    def _predictFC(self, X, outputName, ensembleReducer=None):
        """Predict an ee.FeatureCollection with the classifiers."""
        predictions = []
        if ensembleReducer is None:
            for clf in self.classifiers_:
                if isinstance(clf, ee.Classifier):
                    predictions.append(X.classify(clf, outputName))
                elif isinstance(clf, list) and all(
                    isinstance(item, ee.Classifier) for item in clf
                ):
                    X_sub, listOfONs = X, []
                    for _, clf_sub in enumerate(clf):
                        oN = outputName + "__" + str(_)
                        listOfONs.append(oN)
                        X_sub = X_sub.classify(clf_sub, oN)
                    X_sub = X_sub.makeArray(listOfONs, "prediction")
                    predictions.append(
                        X_sub.map(
                            lambda f: f.set(
                                outputName,
                                f.getArray("prediction")
                                .reduce(ee.Reducer.mean(), [0])
                                .get([0]),
                            )
                        ).select(X.first().propertyNames().add(outputName))
                    )
        else:
            X_p = X
            for n, clf in enumerate(self.classifiers_):
                if isinstance(clf, ee.Classifier):
                    properties = X_p.first().propertyNames()
                    X_p = X_p.classify(clf)
                    X_p = X_p.select(
                        properties.cat(["classification"]),
                        properties.cat([outputName + "_" + str(n)]),
                    )
                elif isinstance(clf, list) and all(
                    isinstance(item, ee.Classifier) for item in clf
                ):
                    listOfONs = []
                    properties = X_p.first().propertyNames()
                    for _, clf_sub in enumerate(clf):
                        oN = outputName + "_" + str(n) + "__" + str(_)
                        listOfONs.append(oN)
                        X_p = X_p.classify(clf_sub)
                        X_p = X_p.select(
                            properties.cat(["classification"]), properties.cat([oN])
                        )
                        properties = properties.cat([oN])
                    X_p = X_p.makeArray(listOfONs, "predictions")
                    X_p = X_p.map(
                        lambda f: f.set(
                            outputName + "_" + str(n),
                            f.getArray("predictions")
                            .reduce(ee.Reducer.mean(), [0])
                            .get([0]),
                        )
                    )
            clfNames = [
                outputName + "_" + str(n) for n, _ in enumerate(self.classifiers_)
            ]
            X_p = X_p.makeArray(clfNames, "prediction")
            X_p = X_p.map(
                lambda f: f.set(
                    outputName,
                    f.getArray("prediction").reduce(ensembleReducer, [0]).get([0]),
                )
            ).select(X.first().propertyNames().cat([outputName]))
            predictions = X_p
        return predictions

    def _loadClassifiersFromAssetIds(self, listOfAssetIds):
        nested_classifiers = []
        for _, group in groupby(listOfAssetIds, lambda x: x.split("__")[0]):
            group_list = list(group)
            if len(group_list) > 1:
                nested_classifiers.append(group_list)
            else:
                nested_classifiers.extend(group_list)
        try:
            clfs = []
            for clf in nested_classifiers:
                if isinstance(clf, list):
                    clf = [ee.Classifier.load(assetId) for assetId in clf]
                    clfs.append(clf)
                else:
                    clf = ee.Classifier.load(clf)
                    clfs.append(clf)
            self.classifiers_ = clfs
        except Exception:
            raise FileNotFoundError(
                "The classifiers could not be retrieved from the asset(s). Please make sure the export was successful."
            )

    def predict(self, X, outputName=None, ensembleReducer=None):
        """Predict the classProperty (y) using the inputProperties (X).

            X : ee.Image or ee.FeatureCollection
        An ee.Image or an ee.FeatureCollection that should be classified.
        """
        # Checks
        if outputName is None:
            outputName = self.cP + "_prediction"
        if self.assetIds_ is not None:
            # Load the exported classifiers from the assetIds
            self._loadClassifiersFromAssetIds(self.assetIds_)
        # Predict the data
        if isinstance(X, ee.Image):
            predictions = self._predictImage(X, outputName, ensembleReducer)
        elif isinstance(X, ee.FeatureCollection):
            predictions = self._predictFC(X, outputName, ensembleReducer)
        else:
            raise ValueError(
                "The input for X needs to be an ee.Image or an ee.FeatureCollection."
            )
        return predictions


def ee_cross_val_predict(
    estimator: ee.Classifier,
    fc: ee.FeatureCollection,
    cP: str,
    iP: list,
    foldCols="foldID",
    outputNames=None,
    globalScoring=True,
):
    """Function to generate cross-validated estimates for each input data point.

    ee_cross_val_predict is implemented in a similar way to the cross_val_predict class from scikit-learn.
    The function takes an estimator and the data in form of an ee.FeatureCollection containing the training data and the
    cross-validation folds. Further, the property of interest (y) and the input properties (X) need to be specified.
    This function fits the estimator on the training data and scores the estimator based on the specified cross-validation
    procedure.

    Parameters
    ----------
    estimator : ee.Classifier
        The GEE classifier to be tuned.
    fc : ee.FeatureCollection
        The feature collection that contains the training data and the cross-validation folds.
    cP : str
        The name of the property of interest (y).
    iP : list
        The list of input properties (X).
    foldCols : str or list of str, default='foldID'
        The name(s) of the column(s) that contain the fold assignments.
    outputNames : str or list of str, default=None
        The name(s) of the column(s) that should be given to the predicted values.

    Returns
    -------
    predictions : pd.DataFrame
        A pd.DataFrame that contain the predictions for each row.

    """

    def _get_classifier(type, mode, arguments):
        """Function to get a GEE classifier."""
        if type == "Classifier.amnhMaxent":
            clf = ee.Classifier.amnhMaxent(**arguments).setOutputMode(mode)
        if type == "Classifier.libsvm":
            clf = ee.Classifier.libsvm(**arguments).setOutputMode(mode)
        if type == "Classifier.minimumDistance":
            clf = ee.Classifier.minimumDistance(**arguments).setOutputMode(mode)
        if type == "Classifier.smileCart":
            clf = ee.Classifier.smileCart(**arguments).setOutputMode(mode)
        if type == "Classifier.smileGradientTreeBoost":
            clf = ee.Classifier.smileGradientTreeBoost(**arguments).setOutputMode(mode)
        if type == "Classifier.smileKNN":
            clf = ee.Classifier.smileKNN(**arguments).setOutputMode(mode)
        if type == "Classifier.smileNaiveBayes":
            clf = ee.Classifier.smileNaiveBayes(**arguments).setOutputMode(mode)
        if type == "Classifier.smileRandomForest":
            clf = ee.Classifier.smileRandomForest(**arguments).setOutputMode(mode)
        else:
            raise ValueError(
                "The specified classifier is not supported by this function."
            )
        return clf

    def _fitClassifier(clf, fc, cP, iP, foldCols, outputNames, foldAssignments):
        """Function to fit a classifier across different folds."""
        # Setup a list to hold the classified folds
        classifiedFoldAssignments = []
        for _, folds in enumerate(foldAssignments):
            classifiedFolds = []
            # Loop over the folds
            for f, fold in enumerate(folds):
                train, test = (
                    fc.filter(ee.Filter.neq(foldCols[_], ee.Number(int(fold)))),
                    fc.filter(ee.Filter.eq(foldCols[_], ee.Number(int(fold)))),
                )
                clf_trained = clf.train(train, cP, iP)
                classified = test.classify(clf_trained, outputNames[_])
                classifiedFolds.append(classified)
            classifiedFoldAssignments.append(classifiedFolds)
        return classifiedFoldAssignments

    def _computeFeatures(features):
        """Function to compute the features."""
        return ee.data.computeFeatures(
            {"expression": features, "fileFormat": "PANDAS_DATAFRAME"}
        )

    if isinstance(foldCols, str):
        foldCols = [foldCols]
    if outputNames is None:
        outputNames = ["_" + foldCol for foldCol in foldCols]
    foldAssignments = [
        fc.aggregate_array(foldCol).distinct().sort().getInfo() for foldCol in foldCols
    ]
    nrOfFolds = len(foldAssignments[0])
    if not all(len(item) == nrOfFolds for item in foldAssignments):
        raise ValueError(
            "The number of folds in the fold columns are not equal. Please run the algorithm with each column separately."
        )
    if any(len(folds) == 0 for folds in foldAssignments):
        raise ValueError(
            "Cannot find the fold column in the ee.FeatureCollection. Please specify a valid fold column."
        )
    if any(
        not all(isinstance(int(fold), int) for fold in folds)
        for folds in foldAssignments
    ):
        raise ValueError(
            "The fold column contains non-numeric values. Please specify a valid fold column."
        )

    # Setup the classifier
    estimator = estimator.getInfo()
    if estimator["type"] == "Classifier.train":
        clf = estimator["classifier"]
        if not clf["type"] == "Classifier.setOutputMode":
            mode = "CLASSIFICATION"
            clf = clf["classifier"]
        else:
            mode = clf["mode"]
            clf = clf["classifier"]
    elif estimator["type"] == "Classifier.setOutputMode":
        mode = estimator["mode"]
        clf = estimator["classifier"]
    else:
        clf = estimator
        mode = "CLASSIFICATION"
    params = {key: value for key, value in clf.items() if key != "type"}
    clf = _get_classifier(clf["type"], mode, params)
    # Fit the classifier
    classifiedFolds = _fitClassifier(
        clf, fc, cP, iP, foldCols, outputNames, foldAssignments
    )
    # Get the classified values per fold
    predictions = []
    for _ in range(len(classifiedFolds)):
        foldPredictions = [
            classifiedFolds[_][i].select(outputNames[_], cP) for i in range(nrOfFolds)
        ]
        # Get the predictions using multiple workers
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=len(foldPredictions)
        ) as executor:
            predictionsPerFold = [
                executor.submit(_computeFeatures, p) for p in foldPredictions
            ]
        results = pd.DataFrame()
        for future in predictionsPerFold:
            results = pd.concat([results, future.result()])
        # Merge the fold predictions into one dataframe
        predictions.append(results)
    if len(predictions) == 1:
        predictions = predictions[0]
    return predictions
