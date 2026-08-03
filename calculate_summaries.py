from code.mapping.utils.export import wait_ee
from pathlib import PosixPath
from pprint import pprint

import ee

REDO = True

service_account = "crowther-gee@gem-eth-analysis.iam.gserviceaccount.com"
credentials = ee.ServiceAccountCredentials(
    service_account,
    "gem-eth-analysis-96ea9ecb2158.json",
)
ee.Initialize(credentials, opt_url="https://earthengine-highvolume.googleapis.com")

run_dir = PosixPath(
    "projects/gem-eth-analysis/assets/charbel/invasion-paper-testrun-all/prod_abs_logp1_from_plot_and_esa_biomass"
)

pred_dir = run_dir / "Predictions"

predictions = sorted(
    [p["id"] for p in ee.data.listAssets(pred_dir.as_posix())["assets"]]
)

prod_abs_logp1_00 = ee.Image(next(p for p in predictions if p.endswith("000")))
prod_abs_logp1_10 = ee.Image(next(p for p in predictions if p.endswith("010")))


crs = prod_abs_logp1_00.projection().getInfo()["crs"]
crs_transform = prod_abs_logp1_00.projection().getInfo()["transform"]


prod_abs_00 = prod_abs_logp1_00.exp()
prod_abs_10 = prod_abs_logp1_10.exp()

diff_prod_abs = prod_abs_10.subtract(prod_abs_00)
diff_prod_abs = diff_prod_abs.rename(
    [
        "prod_abs_logp1_from_plot_and_esa_biomass_mean",
        "prod_abs_logp1_from_plot_and_esa_biomass_stdDev",
        "prod_abs_logp1_from_plot_and_esa_biomass_lowerCI",
        "prod_abs_logp1_from_plot_and_esa_biomass_upperCI",
    ]
)

area = ee.Image.pixelArea().divide(1e4)  # in hectares
diff_prod_abs = diff_prod_abs.multiply(area)  # in tons of carbon per year
pprint(diff_prod_abs.bandNames().getInfo())
stats = diff_prod_abs.reduceRegions(
    collection=ee.FeatureCollection("RESOLVE/ECOREGIONS/2017"),
    reducer=ee.Reducer.sum(),
    crs=crs,
    crsTransform=crs_transform,
    tileScale=2,
)

pprint(stats.size().getInfo())
stats_centroid_geom = stats.map(
    lambda f: ee.Feature(f.geometry().centroid(), f.toDictionary())
)
pprint(stats_centroid_geom.limit(10).getInfo())

if REDO:
    task = ee.batch.Export.table.toCloudStorage(
        collection=stats_centroid_geom,
        description="diff_prod_abs_10_minus_00_by_ecoregion",
        bucket="charbelkhoury",
        fileNamePrefix="WSL/invasion_paper/ecoregion_summaries.csv",
        fileFormat="CSV",
    )
    task.start()

    wait_ee(task)

    from google.cloud import storage

    client = storage.Client()
    bucket = client.bucket("charbelkhoury")
    blob = bucket.blob("WSL/invasion_paper/ecoregion_summaries.csv")
    blob.download_to_filename("ecoregion_summaries.csv")
