"""Independent ground control QC (tier 2).

Surveyed points check *both* surfaces: 3DEP 1 m (does the reference hold?)
and GEM-15 (true checkpoint errors).  Heights must be NAVD88; feet are
converted (US survey foot = 1200/3937 m, international foot = 0.3048 m).
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.windows import Window

from .gem15 import GDAL_HTTP_ENV
from .grid import apply
from .stats import exact_summary, table

log = logging.getLogger(__name__)
UNITS = {"m": 1.0, "ft": 0.3048, "ift": 0.3048, "usft": 1200 / 3937}
REQUIRED = ["point_id", "x", "y", "crs", "height", "height_units", "vertical_datum"]


def read_gcps(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, comment="#")
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"GCP file missing columns {missing}; see data/gcp/gcp_template.csv")
    bad = df[~df["vertical_datum"].str.upper().str.contains("NAVD88", na=False)]
    if len(bad):
        raise ValueError(f"Non-NAVD88 heights for {list(bad.point_id)}; convert them first")
    units = df["height_units"].str.lower().map(UNITS)
    if units.isna().any():
        raise ValueError(f"height_units must be one of {list(UNITS)}")
    df["height_m"] = df["height"] * units
    return df


def bilinear(src, xs, ys) -> np.ndarray:
    """Bilinear sample at pixel-centre convention; NaN outside or at nodata."""
    inv = ~src.transform
    out = np.full(len(xs), np.nan)
    for i, (x, y) in enumerate(zip(xs, ys)):
        c, r = apply(inv, x, y)
        c0, r0 = int(np.floor(c - 0.5)), int(np.floor(r - 0.5))
        if c0 < 0 or r0 < 0 or c0 + 1 >= src.width or r0 + 1 >= src.height:
            continue
        a = src.read(1, window=Window(c0, r0, 2, 2), masked=True, out_dtype="float64").filled(np.nan)
        fc, fr = c - 0.5 - c0, r - 0.5 - r0
        out[i] = (a[0, 0] * (1 - fc) * (1 - fr) + a[0, 1] * fc * (1 - fr)
                  + a[1, 0] * (1 - fc) * fr + a[1, 1] * fc * fr)
    return out


def run_gcp_qc(cfg: dict, grid_crs, layers: dict, bands: list[str], tile_paths: list[str],
               out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame] | None:
    path = cfg["gcp"].get("csv")
    if not path:
        log.info("No gcp.csv in config; skipping ground-control QC")
        return None
    if not Path(path).exists():
        log.warning("GCP file %s not found; skipping ground-control QC", path)
        return None
    df = read_gcps(Path(path))
    gx, gy = np.empty(len(df)), np.empty(len(df))
    for crs, idx in df.groupby("crs").groups.items():
        t = Transformer.from_crs(crs, grid_crs, always_xy=True)
        gx[idx], gy[idx] = t.transform(df.loc[idx, "x"].values, df.loc[idx, "y"].values)
    df["grid_x"], df["grid_y"] = gx, gy

    ref1 = np.full(len(df), np.nan)
    with rasterio.Env(**GDAL_HTTP_ENV):
        for p in tile_paths:  # same priority order as the 15 m mosaic
            with rasterio.open(p) as src:
                t = Transformer.from_crs(grid_crs, src.crs, always_xy=True)
                sx, sy = t.transform(gx, gy)
                v = bilinear(src, sx, sy)
                fill = np.isnan(ref1) & np.isfinite(v)
                ref1[fill] = v[fill]
    df["ref_3dep_1m"] = ref1
    with rasterio.open(layers["ref"]) as src:
        df["ref_3dep_15m"] = bilinear(src, gx, gy)
    for b in bands:
        with rasterio.open(layers[f"gem_{b}"]) as src:
            df[f"gem15_{b}"] = bilinear(src, gx, gy)
    df["err_3dep_1m_m"] = df["ref_3dep_1m"] - df["height_m"]
    df["err_3dep_15m_m"] = df["ref_3dep_15m"] - df["height_m"]
    for b in bands:
        df[f"err_gem15_{b}_m"] = df[f"gem15_{b}"] - df["height_m"]

    rows = [{"surface": c.removeprefix("err_").removesuffix("_m"), **exact_summary(df[c], 1000, 2)}
            for c in df.columns if c.startswith("err_")]
    return df, table(rows)
