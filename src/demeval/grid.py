"""The common analysis grid and block-wise raster I/O.

Everything is computed on one snapped grid (default NAD83(2011) / UTM 15N,
15 m) and processed in blocks so memory stays small on an 8 GB laptop.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.transform import Affine
from rasterio.windows import Window
from rasterio.windows import transform as window_transform


@dataclass(frozen=True)
class Grid:
    crs: CRS
    x0: float  # left edge
    y0: float  # top edge
    res: float
    width: int
    height: int
    block: int = 1024

    @classmethod
    def from_bounds(cls, crs, bounds, res, block=1024) -> "Grid":
        left, bottom, right, top = bounds
        x0 = math.floor(left / res) * res
        y0 = math.ceil(top / res) * res
        x1 = math.ceil(right / res) * res
        y1 = math.floor(bottom / res) * res
        return cls(CRS.from_user_input(crs), x0, y0, float(res),
                   int(round((x1 - x0) / res)), int(round((y0 - y1) / res)), block)

    @property
    def transform(self) -> Affine:
        return Affine(self.res, 0, self.x0, 0, -self.res, self.y0)

    @property
    def bounds(self):
        return (self.x0, self.y0 - self.height * self.res,
                self.x0 + self.width * self.res, self.y0)

    def blocks(self, size: int | None = None) -> Iterator[tuple[Window, Affine]]:
        size = size or self.block
        for r in range(0, self.height, size):
            for c in range(0, self.width, size):
                w = Window(c, r, min(size, self.width - c), min(size, self.height - r))
                yield w, window_transform(w, self.transform)

    def window_bounds(self, w: Window):
        t = window_transform(w, self.transform)
        return (t.c, t.f - w.height * self.res, t.c + w.width * self.res, t.f)

    def profile(self, dtype="float32", nodata=np.nan, count=1) -> dict:
        return dict(driver="GTiff", dtype=dtype, nodata=nodata, count=count,
                    width=self.width, height=self.height, crs=self.crs,
                    transform=self.transform, tiled=True, blockxsize=256,
                    blockysize=256, compress="deflate", predictor=(3 if "float" in dtype else 2),
                    BIGTIFF="IF_SAFER")

    def to_dict(self) -> dict:
        return dict(crs=self.crs.to_string(), x0=self.x0, y0=self.y0, res=self.res,
                    width=self.width, height=self.height)


def create_raster(path: Path, grid: Grid, dtype="float32", nodata=np.nan, fill=None,
                  descriptions=None, count=1) -> None:
    """Create an empty tiled GeoTIFF on the grid, filled block by block."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fill = nodata if fill is None else fill
    with rasterio.open(path, "w", **grid.profile(dtype, nodata, count)) as dst:
        for w, _ in grid.blocks(1024):
            arr = np.full((count, int(w.height), int(w.width)), fill, dtype=dtype)
            dst.write(arr, window=w)
        for i, d in enumerate(descriptions or [], start=1):
            dst.set_band_description(i, d)


def read_block(path: Path, w: Window, band: int = 1, halo: int = 0) -> np.ndarray:
    """Read a block, optionally with a halo (edge-padded with NaN)."""
    with rasterio.open(path) as src:
        if halo == 0:
            return src.read(band, window=w)
        big = Window(w.col_off - halo, w.row_off - halo, w.width + 2 * halo, w.height + 2 * halo)
        return src.read(band, window=big, boundless=True,
                        fill_value=src.nodata if src.nodata is not None else np.nan)


def to_cog(src_path: Path, dst_path: Path) -> None:
    """Copy a GeoTIFF to a Cloud-Optimized GeoTIFF (for ArcGIS Online / QGIS)."""
    from rasterio.shutil import copy as rio_copy
    rio_copy(src_path, dst_path, driver="COG", compress="DEFLATE", overview_resampling="average")


def apply(t: Affine, col, row):
    """Affine (col, row) -> (x, y), written out so it works on scalars and arrays
    with every `affine` version."""
    return t.a * col + t.b * row + t.c, t.d * col + t.e * row + t.f
