"""Explicit EGM2008 (GEM-15) -> NAVD88 (3DEP) datum handling.

GEM-15 v1.1 heights are orthometric on the EGM2008 geoid (EPSG:3855) and its
tiles are on WGS 84 / UTM.  3DEP is NAD83(2011) / UTM with NAVD88 heights from
a hybrid geoid (GEOID18 for recent projects).  The chain used here is

    H_EGM2008 --(+N_EGM2008 grid)--> h WGS 84 (G1762)
              --(14-parameter Helmert via ITRF2008, at an epoch)--> h NAD83(2011)
              --(-N_GEOID18 grid)--> H_NAVD88

PROJ's *default* route between these CRSs uses GEOID03 and a near-null
WGS 84 -> NAD83 step, and silently falls back to a "ballpark" (zero) shift when
grids are missing.  At Fayetteville the WGS 84 -> NAD83(2011) step alone is
~1.2 m horizontal and ~1.15 m vertical, so every step here is chosen
explicitly and the run stops if a required grid is unavailable.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
import pyproj
from pyproj import CRS, Transformer
from pyproj.enums import TransformDirection
from pyproj.transformer import TransformerGroup

from .config import GEOID_GRIDS
from .grid import apply

log = logging.getLogger(__name__)

EGM2008_GRID = "us_nga_egm08_25"
WGS84_G1762_3D = "EPSG:9057"
NAD83_2011_3D = "EPSG:6319"
NAD83_2011_2D = "EPSG:6318"
NAVD88 = "EPSG:5703"


class DatumGridMissing(RuntimeError):
    pass


def _pick(src: str, dst: str, grid_token: str) -> Transformer:
    tg = TransformerGroup(src, dst, always_xy=True, allow_ballpark=False)
    for t in tg.transformers:
        if grid_token in t.definition:
            return t
    raise DatumGridMissing(
        f"No usable {src} -> {dst} operation with grid '{grid_token}'. Install it once with\n"
        f"    pyproj sync --file {grid_token}\n"
        "(or `projsync --file ...` in a conda env), or set datum.proj_network: true\n"
        "so PROJ fetches it from cdn.proj.org on demand."
    )


@dataclass
class DatumChain:
    geoid: str
    epoch: float
    t_egm: Transformer      # (lon, lat, H_egm) -> (lon, lat, h_wgs84)
    t_frame: Transformer    # WGS84(G1762) 3D -> NAD83(2011) 3D, time-dependent
    t_geoid: Transformer    # NAD83(2011) 3D -> NAD83(2011) + NAVD88

    @classmethod
    def build(cls, geoid: str = "GEOID18", epoch: float = 2023.5,
              network: bool = True) -> "DatumChain":
        if network:
            pyproj.network.set_network_enabled(True)
        t_egm = _pick("EPSG:4326+3855", "EPSG:4979", EGM2008_GRID)
        t_frame = Transformer.from_crs(WGS84_G1762_3D, NAD83_2011_3D, always_xy=True,
                                       allow_ballpark=False)
        if "helmert" not in t_frame.definition:
            raise RuntimeError("WGS 84 -> NAD83(2011) did not resolve to a Helmert transform")
        t_geoid = _pick(NAD83_2011_3D, f"{NAD83_2011_2D}+5703", GEOID_GRIDS[geoid])
        return cls(geoid, float(epoch), t_egm, t_frame, t_geoid)

    def describe(self) -> dict:
        return {
            "geoid": self.geoid, "epoch": self.epoch,
            "egm2008_to_ellipsoid": self.t_egm.definition,
            "wgs84_to_nad83_2011": self.t_frame.definition,
            "nad83_2011_to_navd88": self.t_geoid.definition,
            "proj_version": pyproj.proj_version_str,
        }

    def offset_egm2008_to_navd88(self, lon, lat) -> np.ndarray:
        """H_NAVD88 - H_EGM2008 (m) at lon/lat. Every step is additive in z."""
        lon = np.asarray(lon, float)
        lat = np.asarray(lat, float)
        zero = np.zeros_like(lon)
        _, _, h_wgs = self.t_egm.transform(lon, lat, zero)
        lon2, lat2, h_nad, _ = self.t_frame.transform(lon, lat, h_wgs, np.full_like(lon, self.epoch))
        _, _, H = self.t_geoid.transform(lon2, lat2, h_nad)
        out = np.asarray(H, float)
        if not np.all(np.isfinite(out)):
            raise DatumGridMissing("Datum offset returned non-finite values (point outside a grid?)")
        return out

    def nad83_to_wgs84_lonlat(self, lon, lat):
        """Move NAD83(2011) lon/lat to WGS 84 (G1762) lon/lat (horizontal only)."""
        lon = np.asarray(lon, float)
        lat = np.asarray(lat, float)
        x, y, _, _ = self.t_frame.transform(lon, lat, np.zeros_like(lon),
                                            np.full_like(lon, self.epoch),
                                            direction=TransformDirection.INVERSE)
        return np.asarray(x), np.asarray(y)


def wgs84_twin(grid_crs) -> CRS:
    """The grid's map projection on WGS 84 (e.g. NAD83(2011)/UTM15N -> WGS84/UTM15N)."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        d = CRS.from_user_input(grid_crs).to_dict()
    for k in ("datum", "ellps", "towgs84", "nadgrids", "no_defs", "type"):
        d.pop(k, None)
    d["datum"] = "WGS84"
    return CRS.from_dict(d)


def horizontal_shift(chain: DatumChain, grid_crs, x, y):
    """(dx, dy) in metres such that grid point (x, y) in NAD83 equals
    (x + dx, y + dy) in the grid's WGS 84 twin projection."""
    to_ll = Transformer.from_crs(grid_crs, NAD83_2011_2D, always_xy=True)
    lon, lat = to_ll.transform(x, y)
    lon_w, lat_w = chain.nad83_to_wgs84_lonlat(lon, lat)
    to_twin = Transformer.from_crs("EPSG:4326", wgs84_twin(grid_crs), always_xy=True)
    xt, yt = to_twin.transform(lon_w, lat_w)
    return np.asarray(xt) - np.asarray(x), np.asarray(yt) - np.asarray(y)


def offset_surface(chain: DatumChain, grid_crs, transform, height, width, step=32) -> np.ndarray:
    """EGM2008 -> NAVD88 offset for a block: computed on a coarse lattice and
    bilinearly interpolated (the geoid difference is smooth at this scale)."""
    from scipy.ndimage import map_coordinates  # local import keeps scipy optional elsewhere

    rows = np.unique(np.r_[np.arange(0, height, step), height - 1])
    cols = np.unique(np.r_[np.arange(0, width, step), width - 1])
    cc, rr = np.meshgrid(cols + 0.5, rows + 0.5)
    xs, ys = apply(transform, cc, rr)
    lon, lat = Transformer.from_crs(grid_crs, NAD83_2011_2D, always_xy=True).transform(xs, ys)
    lattice = chain.offset_egm2008_to_navd88(lon, lat).reshape(cc.shape)
    # fractional lattice index of every pixel
    ri = np.interp(np.arange(height), rows, np.arange(len(rows)))
    ci = np.interp(np.arange(width), cols, np.arange(len(cols)))
    RI, CI = np.meshgrid(ri, ci, indexing="ij")
    return map_coordinates(lattice, [RI, CI], order=1, mode="nearest").astype("float32")
