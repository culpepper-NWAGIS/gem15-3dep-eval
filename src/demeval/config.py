"""Load and validate a run configuration (YAML)."""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import yaml

DEFAULTS: dict[str, Any] = {
    "name": "run",
    "workdir": "work",
    "aoi": {"type": "bbox", "bbox": None, "buffer_m": 0},
    "grid": {"crs": "EPSG:6344", "resolution_m": 15.0, "block_size": 1024},
    "gem15": {
        "catalog_url": (
            "https://storage.googleapis.com/climate-and-sustainability/"
            "gem-15_v1.1.0/stac/catalog.json"
        ),
        "asset": "dsm",
        "bands": ["dtm", "dsm"],
        "resampling": "bilinear",
        "epoch": 2023.5,
        "access": "https",   # or "vsigs" if the bucket ever requires Google credentials
    },
    "threedep": {
        # searched in this order; where projects overlap the newest publication wins
        "dataset": ["Original Product Resolution (OPR) Digital Elevation Model (DEM)",
                    "Digital Elevation Model (DEM) 1 meter"],
        "api_url": "https://tnmaccess.nationalmap.gov/api/v1/products",
        "prefer": "newest",
        "title_filter": None,      # substring (or list) a tile title must contain
        "max_tile_mb": 1000,       # skip single files larger than this (project-wide mosaics)
        "download": True,
        "keep_raw": True,
        "min_valid_fraction": 0.9,
    },
    "datum": {
        "reference_geoid": "GEOID18",
        "proj_network": True,
        "offset_lattice_px": 32,
    },
    "landcover": {
        "source": "esa_worldcover_2021",
        "nva_classes": [30, 40, 50, 60],
        "vva_classes": [10, 20, 90],
        "exclude_classes": [0, 70, 80, 95, 100],
    },
    "slope_bins_deg": [0, 5, 10, 20, 90],
    "sampling": {
        "per_stratum": 150,
        "min_spacing_m": 150,
        "require_homogeneous_3x3": True,
        "seed": 20261216,
    },
    "stats": {"hist_range_m": 60.0, "hist_bin_m": 0.01, "bootstrap": 1000},
    "flags": {"k_nmad": 3.0},   # checkpoint flagged if |e - median| > k * NMAD in its stratum
    "gcp": {"csv": None},
    "site": {
        "out_dir": "docs",
        "title": "How close is a free, worldwide elevation model to local lidar?",
        "subtitle": "GEM-15 v1.1 compared with USGS 3DEP lidar",
        "gem15_dates": None,      # e.g. "Dec 2021 - Jun 2022" (from your imagery review)
        "lidar_dates": None,      # e.g. "Mar 2024 - Mar 2025" (from the lidar tile metadata)
        "repo_url": None,
        "overture_release": "2026-11-18.0",
        "overture_max_zoom": 15,
    },
}

GEOID_GRIDS = {
    "GEOID18": "us_noaa_g2018u0",
    "GEOID12B": "us_noaa_g2012bu0",
}


def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(path: str | Path) -> dict:
    path = Path(path)
    with open(path) as f:
        user = yaml.safe_load(f) or {}
    cfg = _merge(DEFAULTS, user)
    cfg["_config_path"] = str(path.resolve())
    cfg["_config_sha256"] = hashlib.sha256(
        json.dumps(user, sort_keys=True, default=str).encode()
    ).hexdigest()
    validate(cfg)
    return cfg


def validate(cfg: dict) -> None:
    aoi = cfg["aoi"]
    if aoi["type"] == "bbox" and not aoi.get("bbox"):
        raise ValueError("aoi.type 'bbox' needs aoi.bbox: [west, south, east, north]")
    if aoi["type"] not in ("bbox", "census_counties", "file"):
        raise ValueError(f"Unknown aoi.type {aoi['type']!r}")
    res = float(cfg["grid"]["resolution_m"])
    if res <= 0:
        raise ValueError("grid.resolution_m must be positive")
    g = cfg["datum"]["reference_geoid"]
    if g not in GEOID_GRIDS:
        raise ValueError(f"datum.reference_geoid must be one of {list(GEOID_GRIDS)}")
    lc = cfg["landcover"]
    overlap = set(lc["nva_classes"]) & set(lc["vva_classes"])
    if overlap:
        raise ValueError(f"Classes in both NVA and VVA: {sorted(overlap)}")


def run_dir(cfg: dict) -> Path:
    d = Path(cfg["workdir"]) / cfg["name"]
    d.mkdir(parents=True, exist_ok=True)
    return d
