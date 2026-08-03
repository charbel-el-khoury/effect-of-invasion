"""
`upload` includes utilities to upload data to GEE.
"""

# Author: Thomas Lauber <thomas.lauber@usys.ethz.ch>
# License:

import time
from typing import Iterable, List, Union

import ee
from tqdm import tqdm

from .upload import waitForAssetCreation


def exportAsset(asset, fileName, folder, overwrite=False):
    """This function will export an asset to the Google Earth Engine asset folder."""
    if overwrite:
        ee.data.deleteAsset(folder + "/" + fileName)
    if isinstance(asset, ee.FeatureCollection):
        try:
            info = ee.data.getAsset(folder + "/" + fileName)
            print(
                "Asset exists. If you want to re-export this asset, use overwrite=True."
            )
            return ee.FeatureCollection(folder + "/" + fileName)
        except:
            try:
                ee.batch.Export.table.toAsset(
                    collection=asset,
                    description=fileName,
                    assetId=folder + "/" + fileName,
                ).start()
                waitForAssetCreation(fileName, folder=folder)
                info = ee.data.getAsset(folder + "/" + fileName)
                print("Asset exported.")
                return ee.FeatureCollection(folder + "/" + fileName)
            except Exception as e:
                print("Asset did not get exported.")
                print(e)


_TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "CANCELED"}


def wait_ee(
    tasks: Union[ee.batch.Task, Iterable[ee.batch.Task]],
    poll_rate_s: int = 10,
) -> None:
    # Normalize input and avoid generator exhaustion
    task_list: List[ee.batch.Task]
    if isinstance(tasks, ee.batch.Task):
        task_list = [tasks]
    else:
        task_list = list(tasks)

    done = [False] * len(task_list)

    with tqdm(total=len(task_list), desc="Earth Engine tasks", unit="task") as pbar:
        while not all(done):
            for i, task in enumerate(task_list):
                if done[i]:
                    continue

                state = task.status().get("state")
                if state in _TERMINAL:
                    done[i] = True
                    pbar.update(1)

            if not all(done):
                time.sleep(poll_rate_s)
