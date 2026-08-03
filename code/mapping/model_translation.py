"""
`model_translation` includes utilities to translate estimators between GEE and Sklearn.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

from joblib import Parallel, delayed
import re

import ee
import numpy as np
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier, GradientBoostingRegressor, GradientBoostingClassifier
from sklearn.ensemble._gb_losses import HuberLossFunction, LeastAbsoluteError, LeastSquaresError, BinomialDeviance
from mapping.model_selection import eeClassifierFromDF
from sklearn.tree import DecisionTreeRegressor, DecisionTreeClassifier
from sklearn.tree._tree import Tree


def eeToSklearn(trainedClassifier):
    """ Translate trained classifiers from GEE to Sklearn. """

    def _translateClassifier(classifierObject):
        """ Translate a trained classifier from GEE to Sklearn. """
        # Unpack the classifier and the explain object
        classifier = classifierObject.getInfo()
        classifierExplained = classifierObject.explain().getInfo()

        def _deserialize_tree_string(tree_string, feature_names_in_):
            """ Deserialize a tree string into a sklearn tree object. """
            # Separate lines
            lines = tree_string.split('\n')
            # Remove empty spaces
            lines = [line.strip() for line in lines if line.strip()]
            # Remove the first lines. Only nodes are kept (represented by x) in the original string)
            lines = [s for s in lines if (any(c.isdigit() for c in s) and ')' in s)]
            # Loop over the lines and extract the information
            nodes = []
            values = []
            depth = max_depth = 0
            for i in range(len(lines)):
                line = lines[i]
                impurity, n_node_samples = float(line.split()[3]), int(line.split()[2])
                depth = depth + 1
                if not line.endswith('*'):
                    left_index, right_index = int(lines[i+1].split(')')[0]), int(lines[i+1].split(')')[0]) + 1
                    left_child_line, right_child_line = [s for s in lines if s.startswith(str(left_index) + ')')][0], [s for s in lines if s.startswith(str(right_index) + ')')][0]
                    child_info = left_child_line.split()
                    split = child_info[1].split('<=')
                    feature, threshold, value = feature_names_in_.index(split[0]), float(split[1]), 0
                    left_child, right_child = lines.index(left_child_line), lines.index(right_child_line)
                else:
                    left_child, right_child = -1, -1
                    feature, threshold, value = -2, -2, float(line.split()[4])
                    depth = depth + 1
                    max_depth, depth = max(max_depth, depth), 0
                node = tuple((left_child, right_child, feature, threshold, impurity, n_node_samples, n_node_samples))
                nodes.append(node); values.append([[value]])
            # Create the tree
            state = {'max_depth': max_depth,
                     'node_count': len(lines),
                     'nodes': np.array(nodes, dtype={'names': ['left_child', 'right_child', 'feature', 'threshold', 'impurity', 'n_node_samples', 'weighted_n_node_samples'], 'formats': ['<i8', '<i8', '<i8', '<f8', '<f8', '<i8', '<f8'], 'offsets': [0, 8, 16, 24, 32, 40, 48], 'itemsize': 64}),
                     'values': np.array(values)}
            return state

        def _deserialize_graphviz_string(tree_string, feature_names_in_, mode):
            """ Deserialize a graphviz string into a sklearn tree object. """
            # Initialize lists to store tree properties
            nodes = {}
            children_left = {}
            children_right = {}
            features = {}
            thresholds = {}
            impurities = {}
            values = {}

            # Separate lines
            lines = tree_string.split('\n')

            for line in lines:
                # Match decision nodes (format: node [label=<Feature &le; Threshold ...>])
                match_decision = re.match(r'^\s*(\d+)\s+\[label=<([^&]+)\s+&le;\s+([\d\.]+)<br\/>score\s*=\s*([\d\.]+).*?>', line)
                if match_decision:
                    node_id, feature, threshold, impurity = int(match_decision[1]), match_decision[2], float(match_decision[3]), float(match_decision[4])
                    nodes[node_id] = (feature_names_in_.index(feature), threshold)
                    features[node_id] = feature_names_in_.index(feature)
                    thresholds[node_id] = threshold
                    impurities[node_id] = impurity
                    values[node_id] = 0
                    continue
                # Match leaf nodes (format: node [label=<Value> ... shape=ellipse])
                match_leaf = re.match(r'^\s*(\d+)\s+\[label=<(-?[\d\.]+).*?>.*shape=ellipse', line)
                if match_leaf:
                    node_id, value = int(match_leaf[1]), float(match_leaf[2])
                    nodes[node_id] = (-2, -2)
                    values[node_id] = value
                    features[node_id], thresholds[node_id], impurities[node_id] = -2, -2, 0
                    children_left[node_id], children_right[node_id] = -1, -1
                    continue
                # Match edges (format: parent -> child)
                match_edge = re.match(r'^\s*(\d+)\s+->\s+(\d+)', line)
                if match_edge:
                    parent_id, child_id = int(match_edge[1]), int(match_edge[2])
                    if parent_id in children_left:
                        children_right[parent_id] = child_id
                    else:
                        children_left[parent_id] = child_id
                    continue

            # Convert parsed data into ordered lists
            n_nodes = max(nodes.keys()) + 1  # Total number of nodes
            children_left_list = np.full(n_nodes, -1, dtype=int)
            children_right_list = np.full(n_nodes, -1, dtype=int)
            feature_list = np.full(n_nodes, -2, dtype=object)
            threshold_list = np.full(n_nodes, -2.0, dtype=float)
            impurity_list = np.full(n_nodes, 0, dtype=float)
            # Create the tree structure
            for node in nodes:
                if node in children_left:
                    children_left_list[node] = children_left[node]
                if node in children_right:
                    children_right_list[node] = children_right[node]
                feature_list[node] = features.get(node)
                threshold_list[node] = thresholds.get(node)
                impurity_list[node] = impurities.get(node)

            def _compute_depth(node):
                left_depth = _compute_depth(children_left_list[node]) if children_left_list[node] != -1 else 0
                right_depth = _compute_depth(children_right_list[node]) if children_right_list[node] != -1 else 0
                return 1 + max(left_depth, right_depth)

            def _compute_n_samples(n_nodes, children_left_list, children_right_list):
                n_node_samples = np.zeros(n_nodes, dtype=int)
                # Iterate over nodes from the end (leaves) to the top (root)
                for node in range(n_nodes - 1, -1, -1):
                    if children_left_list[node] == -1 and children_right_list[node] == -1:
                        n_node_samples[node] = 1
                    else:
                        left_samples = n_node_samples[children_left_list[node]] if children_left_list[node] != -1 else 0
                        right_samples = n_node_samples[children_right_list[node]] if children_right_list[node] != -1 else 0
                        n_node_samples[node] = left_samples + right_samples
                return n_node_samples

            nodes_array = np.empty(n_nodes, dtype={'names': ['left_child', 'right_child', 'feature', 'threshold', 'impurity', 'n_node_samples', 'weighted_n_node_samples'], 'formats': ['<i8', '<i8', '<i8', '<f8', '<f8', '<i8', '<f8'], 'offsets': [0, 8, 16, 24, 32, 40, 48], 'itemsize': 64})
            nodes_array['left_child'] = children_left_list
            nodes_array['right_child'] = children_right_list
            nodes_array['feature'] = feature_list
            nodes_array['threshold'] = threshold_list
            nodes_array['impurity'] = impurity_list
            n_node_samples_list = _compute_n_samples(n_nodes, children_left_list, children_right_list)
            nodes_array['n_node_samples'] = n_node_samples_list
            nodes_array['weighted_n_node_samples'] = n_node_samples_list
            value_array = np.array([[[value]] for value in values.values()])
            if mode == 'CLASSIFICATION':
                value_array = 2 * value_array

            # Create the tree
            state = {'max_depth': _compute_depth(0) - 1,
                     'node_count': n_nodes,
                     'nodes': nodes_array,
                     'values': value_array}
            return state

        def _build_estimator(tree_string, n_features, feature_names_in_, mode, n_outputs):
            tree = Tree(n_features, np.array([1], dtype=np.intp), 1)
            if tree_string.lstrip().startswith("digraph"):
                tree.__setstate__(_deserialize_graphviz_string(tree_string, feature_names_in_, mode))
                decisionTree = DecisionTreeRegressor()
                decisionTree.tree_ = tree
                decisionTree.n_outputs_ = 1
            else:
                tree.__setstate__(_deserialize_tree_string(tree_string, feature_names_in_))
                if mode == 'REGRESSION':
                    decisionTree = DecisionTreeRegressor()
                elif mode == 'CLASSIFICATION':
                    decisionTree = DecisionTreeClassifier()
                decisionTree.tree_ = tree
                decisionTree.n_outputs_ = n_outputs
            return decisionTree

        # Checks
        implemented_classifiers = ['RandomForest', 'CART', 'GradientTreeBoost']
        if not any(_ct in classifier.get('classifier')['classifier']["type"] for _ct in implemented_classifiers):
            raise Exception('Only ee.Classifier.smileRandomForest, ee.Classifier.smileCart, and ee.Classifier.smileGradientTreeBoost are supported.')

        feature_names_in_ = classifier.get('inputProperties')
        n_features = len(feature_names_in_)
        clf = classifier.get('classifier')['classifier']
        mode = classifier.get('classifier')['mode']
        if mode in ['REGRESSION', 'RAW_REGRESSION']:
            mode = 'REGRESSION'
        else:
            mode = 'CLASSIFICATION'
        if 'classes' in classifierExplained:
            classes = np.array(classifierExplained.get('classes')).reshape(-1,1)
            n_outputs = len(classes)
        else:
            classes = None
            n_outputs = 1
        if 'CART' in clf['type']:
            trees = [classifierExplained.get('tree')]
        else:
            if classifierExplained.get('trees'):
                trees = classifierExplained.get('trees')
            else:
                raise Exception('The trained classifier does not contain any trees. Therefore, no translation is possible.')

        # Translate tree strings into sklearn objects
        if 'GradientTreeBoost' in clf['type']:
            if clf.get('shrinkage'):
                learning_rate = clf.get('shrinkage')
            else:
                learning_rate = 0.005
            if clf.get('samplingRate'):
                subsample = clf.get('samplingRate')
            else:
                subsample = 0.7
            if mode == 'REGRESSION':
                clf_sklearn = GradientBoostingRegressor(n_estimators=len(trees), learning_rate=learning_rate, loss=loss)
                if 'loss' in clf:
                    if clf.get('loss') == 'LeastSquares':
                        clf_sklearn._loss = LeastSquaresError()
                    elif clf.get('loss') == 'Huber':
                        clf_sklearn._loss = HuberLossFunction()
                    else:
                        raise Exception('The Loss function "{0}" is not implemented yet.'.format(loss))
                else:
                    clf_sklearn._loss = LeastAbsoluteError()
            elif mode == 'CLASSIFICATION':
                # clf_sklearn = SmileGBMClassifier(n_estimators=len(trees), learning_rate=learning_rate, classes_=classes, feature_names_in_=feature_names_in_, subsample=subsample, base_value=0)
                clf_sklearn = GradientBoostingClassifier(n_estimators=len(trees), learning_rate=learning_rate, subsample=subsample)
            estimators = Parallel(n_jobs=-1)(delayed(_build_estimator)(tree, n_features, feature_names_in_, mode, n_outputs) for tree in trees)
            clf_sklearn.estimators_ = np.array(estimators).reshape(-1, 1)
            clf_sklearn.classes_ = classes
            clf_sklearn.feature_names_in_ = feature_names_in_
            if mode == 'REGRESSION':
                baseModel = DummyRegressor(strategy='constant', constant=0)
                baseModel.fit(np.zeros((1, len(feature_names_in_))),
                              [0])
                clf_sklearn.init_ = baseModel
            else:
                baseModel = DummyClassifier()
                baseModel.fit(np.zeros((len(classes), len(feature_names_in_))),
                              classes)
                baseModel.class_prior_ = np.array([0.5, 0.5])
                clf_sklearn.init_ = baseModel
                clf_sklearn._loss = BinomialDeviance(n_classes=len(classes))

            # Estimate the base model
            def _estimateBaseModel(classifierObject, clf_sklearn, mode, feature_names_in_):
                """ Get the base model of a GradientTreeBoost model."""
                # Generate an empty dataframe with the feature names
                testDF = pd.DataFrame(np.zeros((1, len(feature_names_in_))), columns=feature_names_in_)
                # Generate the same as a ee.FeatureCollection
                testFC = ee.FeatureCollection([ee.Feature(None, testDF.iloc[0].to_dict())])
                # Get the estimates of the GEE model and the local model
                if mode == 'REGRESSION':
                    pred_local = clf_sklearn.predict(testDF)[0]
                    pred_gee = testFC.classify(classifierObject).first().getNumber('classification').getInfo()
                    diff = pred_gee - pred_local
                    baseModel = DummyRegressor(strategy='constant', constant=diff)
                    baseModel.fit(np.zeros((1, len(feature_names_in_))),
                                  [0])
                    return baseModel
                else:
                    y_local = clf_sklearn.decision_function(testDF)[0] / 2
                    pred_gee = testFC.classify(classifierObject.setOutputMode('PROBABILITY')).first().getNumber('classification').getInfo()
                    pred0_gee = 1-pred_gee
                    y0_gee = 0.5 * np.log((1 - pred0_gee) / pred0_gee)
                    b = 2 * (y0_gee - y_local)
                    p = 1 / (1 + np.exp(-b))
                    init = clf_sklearn.init_
                    init.class_prior_ = np.array([1-p, p])
                    return init
            clf_sklearn.init_ = _estimateBaseModel(classifierObject, clf_sklearn, mode, feature_names_in_)
            return clf_sklearn
        else:
            if mode == 'REGRESSION':
                clf_sklearn = RandomForestRegressor(n_estimators=len(trees))
            elif mode == 'CLASSIFICATION':
                clf_sklearn = RandomForestClassifier(n_estimators=len(trees))
            estimators = Parallel(n_jobs=-1)(delayed(_build_estimator)(tree, n_features, feature_names_in_, mode, n_outputs) for tree in trees)
            clf_sklearn.estimators_ = estimators
            clf_sklearn.n_outputs_ = n_outputs
            clf_sklearn.feature_names_in_ = feature_names_in_
            return clf_sklearn

    # Check if the input is a single classifier, a list of classifiers, or a list of lists that contains chunked classifiers
    if isinstance(trainedClassifier, ee.Classifier):
        return _translateClassifier(trainedClassifier)
    elif isinstance(trainedClassifier, list) and all(isinstance(value, ee.Classifier) for value in trainedClassifier):
        # Get the trained classifier properties
        return [_translateClassifier(tc) for tc in trainedClassifier]
        # classifierList = [tc.getInfo() for tc in trainedClassifier]
        # classifierExplainedList = [tc.explain().getInfo() for tc in trainedClassifier]
        # return [_translateClassifier(tup[0], tup[1]) for tup in zip(classifierList, classifierExplainedList)]
    elif isinstance(trainedClassifier, eeClassifierFromDF):
        # Get the trained classifier properties for each item
        listOfClassifiers = trainedClassifier.classifiers_
        listOfSklearnClassifiers = []
        for item in listOfClassifiers:
            if isinstance(item, ee.Classifier):
                clf_sklearn = _translateClassifier(item)
                listOfSklearnClassifiers.append(clf_sklearn)
            elif isinstance(item, list) and all(isinstance(value, ee.Classifier) for value in item):
                # classifierList = [tc.getInfo() for tc in item]
                # classifierExplainedList = [tc.explain().getInfo() for tc in item]
                # translatedClassifiers = [_translateClassifier(tup[0], tup[1]) for tup in zip(classifierList, classifierExplainedList)]
                translatedClassifiers = [_translateClassifier(tc) for tc in item]
                n_estimators = sum([len(clf.estimators_) for clf in translatedClassifiers])
                if isinstance(translatedClassifiers[0], RandomForestRegressor):
                    clf_sklearn = RandomForestRegressor(n_estimators=n_estimators)
                elif isinstance(translatedClassifiers[0], RandomForestClassifier):
                    clf_sklearn = RandomForestClassifier(n_estimators=n_estimators)
                estimators = [estimator for clf in translatedClassifiers for estimator in clf.estimators_]
                clf_sklearn.estimators_ = estimators
                listOfSklearnClassifiers.append(clf_sklearn)
        return listOfSklearnClassifiers
    else:
        raise Exception('The input must be a trained classifier, a list of trained classifiers, or a eeClassifierFromDF object.')





