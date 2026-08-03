import fasttreeshap
import pickle
import shap
import pandas as pd 
import numpy as np

# Load data 
data = pd.read_csv('data.csv')
features = ['BesnardEtAl_ForestAge_TC000',
 'CHELSA_BIO_Annual_Mean_Temperature',
 'CHELSA_BIO_Annual_Precipitation',
 'LiangEtAl_Richness',
 'NASA_ForestCanopyHeight',
 'SoilGrids2_Nitrogen',
 'SoilGrids2_OrganicCarbonStock',
 'biomass_ha',
 'year_avg']

# Load the models
localModels = loadModels("models")

# ### ~~~ Calculate the SHAP values ~~~ ###
X_test = data[data['outlier_99_9'] == 0][features]
listOfSHAPs = []
for ensemble in localModels:
    # Calculate the SHAP values for each model in the ensemble
    listOfShapExplainers = [fasttreeshap.TreeExplainer(model, algorithm="auto", n_jobs=-1) for model in ensemble]
    listOfShapValues = [shap_explainer(X_test) for shap_explainer in listOfShapExplainers]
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
with open('listOfShapValues.pkl', 'wb') as f:
    pickle.dump(listOfSHAPs, f)

# Compute the mean and std error across all the bootstrapped samples
listOfValues = [shap_values.values for shap_values in listOfSHAPs]
listOfBaseValues = [shap_values.base_values for shap_values in listOfSHAPs]
shap_values_mean = sum(listOfValues) / len(listOfValues)
shap_values_stdError = np.std(listOfValues, axis=0, ddof=1) / np.sqrt(len(listOfValues))
shap_base_values_mean = sum(listOfBaseValues) / len(listOfBaseValues)
shap_base_values_stdError = np.std(listOfBaseValues, axis=0, ddof=1) / np.sqrt(len(listOfBaseValues))
shapObject = listOfSHAPs[0]
shapObject.values, shapObject.values_stdError = shap_values_mean, shap_values_stdError
shapObject.base_values, shapObject.base_values_stdError = shap_base_values_mean, shap_base_values_stdError
shapObject.columns = features

with open('shapObject.pkl', 'wb') as f:
    pickle.dump(shapObject, f)
