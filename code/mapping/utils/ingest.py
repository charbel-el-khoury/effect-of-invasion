"""
Automated ingestion of a GeoDataFrame into a Google Earth Engine (GEE) table asset,
preserving full attribute/column names by using CSV + WKT geometry (NOT Shapefile).

Pipeline:
  GeoDataFrame -> (EPSG:4326) -> CSV (with WKT geometry column) -> GCS -> EE Table Asset

Requires:
  - earthengine-api (ee)
  - geopandas
  - google-cloud-storage
"""

from __future__ import annotations

import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import ee
import geopandas as gpd
from google.cloud import storage

# ----------------------------
# Config / defaults
# ----------------------------

DEFAULT_GEOM_COL = "geometry"
DEFAULT_POLL_S = 10


@dataclass(frozen=True)
class IngestResult:
    operation_name: str
    asset_name: str
    gs_uri: str


# ----------------------------
# GeoDataFrame -> CSV (WKT)
# ----------------------------


def gdf_to_ee_csv(
    gdf: gpd.GeoDataFrame,
    csv_path: str | Path,
    geom_col: str = DEFAULT_GEOM_COL,
    crs_epsg: int = 4326,
    make_valid: bool = True,
) -> Path:
    """
    Export GeoDataFrame to CSV suitable for EE ingestion:
      - Reprojects to EPSG:4326
      - Stores geometry as WKT in `geom_col`
      - Preserves full column names (unlike Shapefile)
    """
    csv_path = Path(csv_path)
    csv_path.parent.mkdir(parents=True, exist_ok=True)

    if gdf is None or len(gdf) == 0:
        raise ValueError("GeoDataFrame is empty.")

    if "geometry" not in gdf.columns:
        raise ValueError("GeoDataFrame has no 'geometry' column.")

    gdf = gdf[gdf.geometry.notnull()].copy()

    # Robust CRS check
    if gdf.crs is None or gdf.crs.to_epsg() != crs_epsg:
        gdf = gdf.to_crs(epsg=crs_epsg)

    if make_valid:
        # make_valid exists in modern shapely; geopandas proxies it.
        # If unavailable in your stack, drop this or implement your own fix.
        gdf["geometry"] = gdf.geometry.make_valid()

    # Ensure geometry column is WKT string
    df = gdf.drop(columns=["geometry"]).copy()

    # Guard: avoid duplicate column name with geom_col
    if geom_col in df.columns:
        raise ValueError(
            f"geom_col='{geom_col}' conflicts with an existing attribute column. "
            f"Choose a different geom_col."
        )

    df[geom_col] = gdf.geometry.to_wkt()

    # Optional: prevent pandas writing weird dtypes
    # (EE is fine with numbers/strings/bools; avoid lists/dicts)
    df.to_csv(csv_path, index=False)
    return csv_path


# ----------------------------
# Upload to GCS
# ----------------------------


def upload_file_to_gcs(
    local_path: str | Path,
    bucket_name: str,
    gcs_blob_path: str,
    content_type: str | None = "text/csv",
) -> str:
    """
    Upload a single file to GCS and return a gs:// URI.
    """
    local_path = Path(local_path)
    if not local_path.exists():
        raise FileNotFoundError(local_path)

    client = storage.Client()
    bucket = client.bucket(bucket_name)

    blob_path = gcs_blob_path.strip("/")
    blob = bucket.blob(blob_path)

    blob.upload_from_filename(local_path.as_posix(), content_type=content_type)
    return f"gs://{bucket_name}/{blob_path}"


# ----------------------------
# EE ingestion + polling
# ----------------------------


def ensure_ee_initialized(ee_project: str | None = None) -> None:
    """
    Initialize EE. If already initialized, this is effectively a no-op.
    """
    try:
        if ee_project:
            ee.Initialize(project=ee_project)
        else:
            ee.Initialize()
    except Exception:
        # If EE is already initialized, ee.Initialize may throw in some environments.
        # Try a plain initialize fallback.
        if ee_project:
            ee.Initialize(project=ee_project)
        else:
            ee.Initialize()


def start_table_ingestion(
    gs_uri: str,
    asset_name: str,
    geom_col: str = DEFAULT_GEOM_COL,
    ee_project: str | None = None,
) -> str:
    """
    Start EE table ingestion from a CSV in GCS.
    Uses primaryGeometryColumn so EE reads WKT geometry from `geom_col`.
    """
    if not (gs_uri.endswith(".csv") or gs_uri.endswith(".CSV")):
        raise ValueError(f"Expected a .csv gs_uri, got: {gs_uri}")

    ensure_ee_initialized(ee_project=ee_project)

    request = {
        "name": asset_name,
        "sources": [
            {
                "uris": [gs_uri],
                "primaryGeometryColumn": geom_col,
            }
        ],
    }

    task_id = ee.data.newTaskId()[0]
    op = ee.data.startTableIngestion(task_id, request)

    operation_name = op.get("name") or op.get("operationName")
    if not operation_name:
        raise RuntimeError(f"Unexpected ingestion response: {op}")

    return operation_name


def wait_for_operation(operation_name: str, poll_s: int = DEFAULT_POLL_S) -> dict:
    """
    Poll an EE long-running operation until done; raise with a readable error if it fails.
    """
    while True:
        op = ee.data.getOperation(operation_name)
        if op.get("done"):
            if "error" in op:
                # EE typically returns {"error": {"message": "...", "code": ...}}
                err = op["error"]
                msg = err.get("message", str(err))
                code = err.get("code", "UNKNOWN")
                raise RuntimeError(f"EE ingestion failed (code={code}): {msg}")
            return op
        time.sleep(poll_s)


# ----------------------------
# Schema guardrail
# ----------------------------


def assert_asset_schema(asset_name: str, required_columns: Sequence[str]) -> None:
    """
    Fail fast if required properties are missing in the ingested FeatureCollection.
    """
    fc = ee.FeatureCollection(asset_name)
    first = fc.first()
    if first is None:
        raise RuntimeError(f"Asset appears empty or unreadable: {asset_name}")

    props = ee.Feature(first).toDictionary().keys().getInfo()  # one-time sanity check
    missing = [c for c in required_columns if c not in props]
    if missing:
        raise RuntimeError(
            f"Asset schema mismatch for {asset_name}. Missing required columns: {missing}\n"
            f"Present columns: {props}"
        )


# ----------------------------
# High-level API
# ----------------------------


def ingest_gdf_to_gee_table_asset(
    gdf: gpd.GeoDataFrame,
    bucket_name: str,
    gcs_prefix: str,
    asset_name: str,
    required_columns: Iterable[str] | None = None,
    ee_project: str | None = None,
    geom_col: str = DEFAULT_GEOM_COL,
    poll_s: int = DEFAULT_POLL_S,
    local_workdir: str | Path | None = None,
) -> IngestResult:
    """
    End-to-end ingestion with schema validation.

    - Writes CSV to a temp dir by default (or local_workdir if provided)
    - Uploads to gs://bucket/gcs_prefix/<filename>.csv
    - Ingests into EE table asset
    - Waits for completion
    - Validates schema (optional)
    """
    gcs_prefix = gcs_prefix.strip("/")
    if local_workdir is None:
        local_workdir = Path(tempfile.mkdtemp())
    else:
        local_workdir = Path(local_workdir)
        local_workdir.mkdir(parents=True, exist_ok=True)

    # Deterministic-ish filename (you can replace with a hash if you want)
    csv_path = local_workdir / "gdf_ingest.csv"

    csv_path = gdf_to_ee_csv(gdf, csv_path=csv_path, geom_col=geom_col)

    gs_uri = upload_file_to_gcs(
        local_path=csv_path,
        bucket_name=bucket_name,
        gcs_blob_path=f"{gcs_prefix}/{csv_path.name}",
        content_type="text/csv",
    )

    op_name = start_table_ingestion(
        gs_uri=gs_uri,
        asset_name=asset_name,
        geom_col=geom_col,
        ee_project=ee_project,
    )

    wait_for_operation(op_name, poll_s=poll_s)

    if required_columns:
        assert_asset_schema(asset_name, list(required_columns))

    return IngestResult(operation_name=op_name, asset_name=asset_name, gs_uri=gs_uri)


# ----------------------------
# Example usage
# ----------------------------

if __name__ == "__main__":
    ee.Initialize()

    # Fake GeoDataFrame
    gdf = gpd.GeoDataFrame(
        {
            "id": [1, 2, 3],
            "very_long_attribute_name_used_in_downstream_code": ["a", "b", "c"],
            "geometry": gpd.points_from_xy([10, 20, 30], [10, 20, 30]),
        },
        crs="EPSG:4326",
    )

    result = ingest_gdf_to_gee_table_asset(
        gdf=gdf,
        bucket_name="charbelkhoury",
        gcs_prefix="WSL/invasion_paper/test_ingest_csv",
        asset_name="projects/gem-eth-analysis/assets/charbel/scratch/test_ingest_asset_csv",
        required_columns=["id", "very_long_attribute_name_used_in_downstream_code"],
        ee_project="gem-eth-analysis",  # optional but recommended for project assets
        geom_col="geometry",
        poll_s=5,
        local_workdir="scratch",
    )

    print("Ingestion done.")
    print("Operation:", result.operation_name)
    print("Asset:", result.asset_name)
    print("Source:", result.gs_uri)
