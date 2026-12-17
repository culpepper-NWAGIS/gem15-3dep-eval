"""Derived layers: slope, accuracy strata, and difference rasters."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import rasterio
from rasterio.features import geometry_mask

from .grid import Grid, create_raster, read_block

NVA, VVA = 1, 2


def slope_deg(dem: np.ndarray, res: float) -> np.ndarray:
    """Slope (degrees) from central differences; NaN-propagating."""
    gy, gx = np.gradient(dem, res)
    return np.degrees(np.arctan(np.hypot(gx, gy))).astype("float32")


def classify(lc: np.ndarray, cfg: dict) -> np.ndarray:
    c = cfg["landcover"]
    s = np.zeros(lc.shape, "uint8")
    s[np.isin(lc, c["nva_classes"])] = NVA
    s[np.isin(lc, c["vva_classes"])] = VVA
    return s


def homogeneous3(a: np.ndarray) -> np.ndarray:
    """True where all 8 neighbours equal the centre (a has a 1-px halo)."""
    c = a[1:-1, 1:-1]
    ok = np.ones(c.shape, bool)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            ok &= a[1 + dr:a.shape[0] - 1 + dr, 1 + dc:a.shape[1] - 1 + dc] == c
    return ok


def derive(cfg: dict, grid: Grid, aoi, ref: Path, lc: Path, gem: dict[str, Path],
           out_dir: Path) -> dict[str, Path]:
    outs = {"slope": out_dir / "slope_deg.tif", "strata": out_dir / "strata.tif"}
    outs.update({f"diff_{b}": out_dir / f"diff_gem15_{b}_minus_3dep.tif" for b in gem})
    if all(p.exists() for p in outs.values()):
        return outs
    tmp = {k: p.with_suffix(".partial.tif") for k, p in outs.items()}
    create_raster(tmp["slope"], grid, descriptions=["slope of 3DEP 15 m, degrees"])
    create_raster(tmp["strata"], grid, dtype="uint8", nodata=255,
                  descriptions=["0 excluded, 1 NVA, 2 VVA (+10 = 3x3 homogeneous)"])
    for b in gem:
        create_raster(tmp[f"diff_{b}"], grid, descriptions=[f"GEM-15 {b} - 3DEP (NAVD88), m"])
    geom = list(aoi.to_crs(grid.crs).geometry)

    for w, t in grid.blocks():
        h, wd = int(w.height), int(w.width)
        inside = ~geometry_mask(geom, out_shape=(h, wd), transform=t)
        dem_h = read_block(ref, w, halo=1)
        slp = slope_deg(dem_h, grid.res)[1:-1, 1:-1]
        slp[~inside] = np.nan
        lc_h = read_block(lc, w, halo=1)
        st_h = classify(lc_h, cfg)
        st = st_h[1:-1, 1:-1].copy()
        st[homogeneous3(st_h) & (st > 0)] += 10
        st[~inside | ~np.isfinite(dem_h[1:-1, 1:-1])] = 255
        with rasterio.open(tmp["slope"], "r+") as d:
            d.write(slp, 1, window=w)
        with rasterio.open(tmp["strata"], "r+") as d:
            d.write(st, 1, window=w)
        ref_b = dem_h[1:-1, 1:-1]
        for b, p in gem.items():
            g = read_block(p, w)
            diff = (g - ref_b).astype("float32")
            diff[~inside] = np.nan
            with rasterio.open(tmp[f"diff_{b}"], "r+") as d:
                d.write(diff, 1, window=w)
    for k in outs:
        os.replace(tmp[k], outs[k])
    return outs
