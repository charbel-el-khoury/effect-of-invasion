"""
`model_translation` includes utilities to translate estimators between GEE and Sklearn.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

from ast import literal_eval
from joblib import Parallel, delayed
import re
import sympy as sp

import ee
import numpy as np
from sklearn.tree._tree import Tree
from sklearn.tree import DecisionTreeRegressor, DecisionTreeClassifier
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier


def geeToSklearn(trainedClassifier):
    """ Translate trained classifiers from GEE to Sklearn. """

    def _translateClassifier(classifier, classifierExplained):
        """ Translate a trained classifier from GEE to Sklearn. """

        def _getNrOfOutputs(trees):
            """ Get the number of outputs of a trained classifier. """
            # Get the line containing the first node
            firstNode = [line for line in trees[0].split('\n') if line.startswith('1)')][0]
            pattern = re.compile(r'\((.*?)\)')
            matches = pattern.findall(firstNode)
            if len(matches) == 0:
                nrOfOutputs = 1
            else:
                nrOfOutputs = len(matches[0].split())
            return nrOfOutputs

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
                node = tuple((left_child, right_child, feature, threshold, impurity, n_node_samples, n_node_samples, 0))
                nodes.append(node); values.append([[value]])
            # Create the tree
            state = {'max_depth': max_depth,
                     'node_count': len(lines),
                     'nodes': np.array(nodes, dtype={'names': ['left_child', 'right_child', 'feature', 'threshold', 'impurity', 'n_node_samples', 'weighted_n_node_samples', 'missing_go_to_left'], 'formats': ['<i8', '<i8', '<i8', '<f8', '<f8', '<i8', '<f8', 'u1'], 'offsets': [0, 8, 16, 24, 32, 40, 48, 56], 'itemsize': 64}),
                     'values': np.array(values)}
            return state

        def _build_estimator(tree_string, n_features, feature_names_in_, mode, n_outputs):
            tree = Tree(n_features, np.array([1], dtype=np.intp), 1)
            tree.__setstate__(_deserialize_tree_string(tree_string, feature_names_in_))
            if mode == 'REGRESSION':
                decisionTree = DecisionTreeRegressor()
            elif mode == 'CLASSIFICATION':
                decisionTree = DecisionTreeClassifier()
            decisionTree.tree_ = tree
            decisionTree.n_outputs_ = n_outputs
            return decisionTree

        feature_names_in_ = classifier.get('inputProperties')
        n_features = len(feature_names_in_)
        clf = classifier.get('classifier')['classifier']
        mode = classifier.get('classifier')['mode']
        if 'RandomForest' in clf['type']:
            trees = classifierExplained.get('trees')
        elif 'CART' in clf['type']:
            trees = [classifierExplained.get('tree')]
        else:
            raise Exception('Only ee.Classifier.smileRandomForest and ee.Classifier.smileCart are supported.')
        # Get the number of outputs
        n_outputs = _getNrOfOutputs(trees)

        # Translate tree strings into sklearn objects
        if mode == 'REGRESSION':
            clf_sklearn = RandomForestRegressor(n_estimators=len(trees))
        elif mode == 'CLASSIFICATION':
            clf_sklearn = RandomForestClassifier(n_estimators=len(trees))
        estimators = Parallel(n_jobs=-1)(delayed(_build_estimator)(tree, n_features, feature_names_in_, mode, n_outputs) for tree in trees)
        clf_sklearn.estimators_ = estimators
        clf_sklearn.n_outputs_ = n_outputs
        clf_sklearn.feature_names_in_ = feature_names_in_
        return clf_sklearn

    # Check if the input is a classifier or a list of classifiers
    if isinstance(trainedClassifier, list):
        # Get the trained classifier properties
        classifierList = [tc.getInfo() for tc in trainedClassifier]
        classifierExplainedList = [tc.explain().getInfo() for tc in trainedClassifier]
        return [_translateClassifier(tup[0], tup[1]) for tup in zip(classifierList, classifierExplainedList)]
    elif isinstance(trainedClassifier, ee.Classifier):
        return _translateClassifier(trainedClassifier.getInfo(), trainedClassifier.explain().getInfo())
    else:
        raise Exception('The input must be a trained classifier or a list of trained classifiers.')


def inverseTransform(clf, function):
    """ Inverse transform a trained classifier from Sklearn. """
    x = sp.symbols('x')
    equation = sp.sympify(function)
    equation_func = sp.lambdify(x, equation, 'numpy')
    # Loop over each decision tree in the classifier
    for tree_index, tree in enumerate(clf.estimators_):
        # Access the tree structure
        tree_structure = tree.tree_

        # Modify the values at each leaf node
        for leaf_index in range(tree_structure.value.shape[0]):
            # Assuming you want to apply exp() to the values
            tree_structure.value[leaf_index] = equation_func(tree_structure.value[leaf_index])




    for n, _ in enumerate(clf.estimators_):
        # Get the tree structure
        clf.estimators_[n].tree_.value = equation_func(clf.estimators_[n].tree_.value)

    clf.estimators_[0].tree_.value = equation_func(clf.estimators_[0].tree_.value)
    for tree in clf.estimators_:
        # Get the tree structure
        tree.tree_.value = equation_func(tree.tree_.value)











            elif mode == 'CLASSIFICATION':
                clf_sklearn = SmileGBMClassifier(n_estimators=len(trees), learning_rate=learning_rate, classes_=classes, feature_names_in_=feature_names_in_, subsample=subsample, base_value=0)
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
                clf_sklearn.init_ = baseModel




                            if mode == 'CLASSIFICATION':
                gbc = GradientBoostingClassifier(n_estimators=len(trees), learning_rate=learning_rate)
                gbc.estimators_ = clf_sklearn.estimators_
                gbc.learning_rate = learning_rate
                gbc.subsample = subsample
                # Multiply values by 2
                for tree in gbc.estimators_:
                    dic = tree[0].tree_.__getstate__()
                    dic['values'] = 2 * dic['values']
                    tree[0].tree_.__setstate__(dic)
                # Setup base value