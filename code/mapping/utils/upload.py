"""
`upload` includes utilities to upload data to GEE.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

import os
import subprocess
import time
from tqdm import tqdm

import ee


def uploadGsutil(file, bucket):
    """ Upload the file to Google Cloud Storage Bucket. """
    subprocess.run(['gsutil', 'cp', file, bucket], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def cleanGCB(file, bucket):
    """ Clean the file from the Google Cloud Storage Bucket. """
    subprocess.run(['gsutil', 'rm', file, bucket], stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)


def uploadGEE(file, bucket, folder, serviceAccountFile = None):
    """ Upload the file to Google Earth Engine. """
    if not serviceAccountFile:
        subprocess.run(['earthengine', 'upload', 'table', '--asset_id', folder + '/' + os.path.basename(file).split('.')[0], bucket + '/' + file], stdout = subprocess.DEVNULL, stderr = subprocess.STDOUT)
    else:
        subprocess.run(['earthengine', '--service_account_file', serviceAccountFile, 'upload', 'table', '--asset_id', folder + '/' + os.path.basename(file).split('.')[0], bucket + '/' + file], stdout = subprocess.DEVNULL, stderr = subprocess.STDOUT)


def checkFileCreation(fileNames, bucket):
    """ Check if all files got uploaded to Google Cloud Storage Bucket. """
    if not isinstance(fileNames, list):
        fileNames = [fileNames]
    success = 0
    while not success == 3:
        result = subprocess.run(['gsutil','ls',bucket],stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        uploaded_files = [file_name for file_name in fileNames if file_name in result.stdout]
        count = len(uploaded_files)
        if count == len(fileNames):
            print(f"All files got uploaded to {bucket}.")
            return
        else:
            success += 1
    raise Exception(f"Not all files got uploaded to {bucket}.")


def waitForAssetCreation(files, folder):
    """ This function will wait until all assets are created in Google Earth Engine. """
    if not isinstance(files, list):
        files = [files]
    # Wait until all assets are created
    nrOfAssets = 0
    progress_bar = tqdm(total=len(files), desc='Assets created')
    while not len(files) == nrOfAssets:
        # Get the assets in the folder
        assets = ee.data.listAssets(folder)
        listOfAssets = [asset['id'] for asset in assets['assets']]
        # Check how many of the assets are already created
        nrOfAssets = len([file_name for file_name in files if folder + '/' + file_name in listOfAssets])
        progress_bar.update(nrOfAssets - progress_bar.n)
        time.sleep(5)



