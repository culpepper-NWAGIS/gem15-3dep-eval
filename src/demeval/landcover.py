"""Land cover for NVA / VVA strata: ESA WorldCover 10 m v200 (2021).

Public COGs on AWS (no account).  Classes:
10 tree, 20 shrub, 30 grassland, 40 cropland, 50 built-up, 60 bare/sparse,
70 snow/ice, 80 water, 90 herbaceous wetland, 95 mangrove, 100 moss/lichen.
The NVA/VVA mapping is set in the config so it can be argued and changed.
"""

from __future__ import annotations

import logging
import math
import os
from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.warp import reproject, transform_bounds
from rasterio.windows import Window, from_bounds

from .gem15 import GDAL_HTTP_ENV, vsi
from .grid import Grid, create_raster

log = logging.getLogger(__name__)

WC_URL = ("https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
          "ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")


def worldcover_tiles(bbox) -> list[str]:
    w, s, e, n = bbox
    tiles = []
    for lat in range(math.floor(s / 3) * 3, math.floor(n / 3) * 3 + 1, 3):
        for lon in range(math.floor(w / 3) * 3, math.floor(e / 3) * 3 + 1, 3):
            ns = f"{'N' if lat >= 0 else 'S'}{abs(lat):02d}"
            ew = f"{'E' if lon >= 0 else 'W'}{abs(lon):03d}"
            tiles.append(WC_URL.format(tile=ns + ew))
    return tiles


def landcover_to_grid(grid: Grid, bbox, out_dir: Path) -> Path:
    out = out_dir / "landcover_worldcover2021.tif"
    if out.exists():
        return out
    tmp = out.with_suffix(".partial.tif")
    create_raster(tmp, grid, dtype="uint8", nodata=0,
                  descriptions=["ESA WorldCover 2021 v200 class (mode to grid)"])
    with rasterio.Env(**GDAL_HTTP_ENV):
        srcs = [rasterio.open(vsi(u)) for u in worldcover_tiles(bbox)]
        try:
            for w, t in grid.blocks():
                h, wd = int(w.height), int(w.width)
                acc = np.zeros((h, wd), "uint8")
                b = grid.window_bounds(w)
                for src in srcs:
                    sb = transform_bounds(grid.crs, src.crs, *b, densify_pts=11)
                    L, B, R, T = src.bounds
                    if sb[0] >= R or sb[2] <= L or sb[1] >= T or sb[3] <= B:
                        continue
                    win = from_bounds(*sb, transform=src.transform).round_offsets().round_lengths()
                    win = win.intersection(Window(0, 0, src.width, src.height))
                    data = src.read(1, window=win)
                    dst = np.zeros((h, wd), "uint8")
                    reproject(data, dst, src_transform=src.window_transform(win), src_crs=src.crs,
                              src_nodata=0, dst_transform=t, dst_crs=grid.crs, dst_nodata=0,
                              resampling=Resampling.mode)
                    fill = (acc == 0) & (dst > 0)
                    acc[fill] = dst[fill]
                with rasterio.open(tmp, "r+") as d:
                    d.write(acc, 1, window=w)
        finally:
            for s in srcs:
                s.close()
    os.replace(tmp, out)
    return out
