"""Area of interest: a bbox, Census counties, or your own boundary file."""

from __future__ import annotations

import logging
from pathlib import Path

import geopandas as gpd
from shapely.geometry import box

log = logging.getLogger(__name__)

TIGER_COUNTIES = "https://www2.census.gov/geo/tiger/TIGER2023/COUNTY/tl_2023_us_county.zip"


def build_aoi(cfg: dict, out_dir: Path) -> gpd.GeoDataFrame:
    """Return the AOI (single dissolved polygon) in the grid CRS and save it."""
    a = cfg["aoi"]
    crs = cfg["grid"]["crs"]
    cached = out_dir / "aoi.gpkg"
    if cached.exists():
        return gpd.read_file(cached)

    if a["type"] == "bbox":
        gdf = gpd.GeoDataFrame({"name": [cfg["name"]]}, geometry=[box(*a["bbox"])], crs="EPSG:4326")
    elif a["type"] == "census_counties":
        src = a.get("source") or TIGER_COUNTIES
        log.info("Reading county boundaries from %s", src)
        counties = gpd.read_file(src)
        geoids = [str(g) for g in a["geoids"]]
        gdf = counties[counties["GEOID"].isin(geoids)]
        if len(gdf) != len(geoids):
            raise ValueError(f"Found {len(gdf)} of {len(geoids)} counties {geoids}")
        log.info("Counties: %s", ", ".join(gdf["NAMELSAD"]))
    else:  # file
        gdf = gpd.read_file(a["path"])

    gdf = gdf.to_crs(crs)
    geom = gdf.union_all() if hasattr(gdf, "union_all") else gdf.unary_union
    buf = float(a.get("buffer_m") or 0)
    if buf:
        geom = geom.buffer(buf)
    out = gpd.GeoDataFrame({"name": [cfg["name"]], "buffer_m": [buf]}, geometry=[geom], crs=crs)
    out_dir.mkdir(parents=True, exist_ok=True)
    out.to_file(cached, driver="GPKG")
    log.info("AOI area: %.1f km2", geom.area / 1e6)
    return out


def bbox_wgs84(aoi: gpd.GeoDataFrame, pad_deg: float = 0.0):
    w, s, e, n = aoi.to_crs("EPSG:4326").total_bounds
    return (w - pad_deg, s - pad_deg, e + pad_deg, n + pad_deg)
