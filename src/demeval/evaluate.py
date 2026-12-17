"""Full-raster statistics and stratified random checkpoints."""

from __future__ import annotations

import heapq
import logging

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from shapely.geometry import Point

from .derive import NVA, VVA
from .grid import Grid, apply, read_block
from .stats import ErrorAccumulator, exact_summary, table

log = logging.getLogger(__name__)
COVER = {NVA: "NVA", VVA: "VVA"}


def _slope_labels(bins):
    return [f"{bins[i]}-{bins[i + 1]} deg" for i in range(len(bins) - 1)]


def full_raster_stats(cfg: dict, grid: Grid, layers: dict, bands: list[str]):
    """Returns (table, accumulators); accumulators keep histograms for plots."""
    sc = cfg["stats"]
    bins = cfg["slope_bins_deg"]
    labels = _slope_labels(bins)
    acc: dict[tuple, ErrorAccumulator] = {}

    def get(key):
        if key not in acc:
            acc[key] = ErrorAccumulator(sc["hist_range_m"], sc["hist_bin_m"])
        return acc[key]

    for w, _ in grid.blocks():
        st = read_block(layers["strata"], w)
        cover = np.where(st == 255, 0, st % 10)
        slp = read_block(layers["slope"], w)
        sbin = np.digitize(slp, bins[1:-1])
        for b in bands:
            d = read_block(layers[f"diff_{b}"], w)
            ok = np.isfinite(d)
            get((b, "ALL", "all")).add(d[ok & (cover > 0)])
            for code, name in COVER.items():
                m = ok & (cover == code)
                get((b, name, "all")).add(d[m])
                for i, lab in enumerate(labels):
                    get((b, name, lab)).add(d[m & (sbin == i)])
    rows = [{"band": k[0], "cover": k[1], "slope": k[2], **a.summary()} for k, a in acc.items()]
    df = table(rows)
    cover_order = {"ALL": 0, "NVA": 1, "VVA": 2}
    slope_order = {"all": -1, **{lab: i for i, lab in enumerate(labels)}}
    df = df.assign(_c=df.cover.map(cover_order), _s=df.slope.map(slope_order))
    df = df.sort_values(["band", "_c", "_s"]).drop(columns=["_c", "_s"]).reset_index(drop=True)
    return df, acc


def sample_checkpoints(cfg: dict, grid: Grid, layers: dict, bands: list[str]) -> gpd.GeoDataFrame:
    """Stratified random sample: equal n in NVA and VVA, homogeneous 3x3 cover,
    valid in every layer, then thinned to a minimum spacing."""
    s = cfg["sampling"]
    k = int(s["per_stratum"])
    rng = np.random.default_rng(s["seed"])
    pools = {NVA: [], VVA: []}  # min-heaps of (-key, row, col) keeping k*8 smallest keys
    for w, _ in grid.blocks():
        st = read_block(layers["strata"], w)
        valid = st != 255
        for b in bands:
            valid &= np.isfinite(read_block(layers[f"diff_{b}"], w))
        for code in (NVA, VVA):
            want = (st == code + 10) if s["require_homogeneous_3x3"] else (st % 10 == code)
            rr, cc = np.nonzero(want & valid)
            if rr.size == 0:
                continue
            keys = rng.random(rr.size)
            cap = k * 8
            if rr.size > cap:  # only the block's smallest keys can enter the pool
                sel = np.argpartition(keys, cap)[:cap]
                keys, rr, cc = keys[sel], rr[sel], cc[sel]
            if len(pools[code]) >= cap:
                keep = keys < -pools[code][0][0]
                keys, rr, cc = keys[keep], rr[keep], cc[keep]
            for key, r, c in zip(keys, rr + int(w.row_off), cc + int(w.col_off)):
                item = (-key, int(r), int(c))
                if len(pools[code]) < k * 8:
                    heapq.heappush(pools[code], item)
                elif item > pools[code][0]:
                    heapq.heapreplace(pools[code], item)

    min_d2 = float(s["min_spacing_m"]) ** 2
    picks = []
    for code, heap in pools.items():
        chosen = []
        for _, r, c in sorted(heap, reverse=True):  # smallest key first
            x, y = apply(grid.transform, c + 0.5, r + 0.5)
            if all((x - X) ** 2 + (y - Y) ** 2 >= min_d2 for X, Y in chosen):
                chosen.append((x, y))
                picks.append((COVER[code], r, c, x, y))
            if len(chosen) >= k:
                break
        if len(chosen) < 30:
            log.warning("%s: only %d checkpoints (at least 30 recommended)", COVER[code], len(chosen))

    df = pd.DataFrame(picks, columns=["cover", "row", "col", "x", "y"])
    df.insert(0, "cp_id", [f"{c}{i:04d}" for i, c in enumerate(df["cover"], 1)])
    for name, path in [("ref_3dep_m", layers["ref"]), ("slope_deg", layers["slope"])] + \
            [(f"gem15_{b}_m", layers[f"gem_{b}"]) for b in bands] + \
            [(f"err_{b}_m", layers[f"diff_{b}"]) for b in bands]:
        with rasterio.open(path) as src:
            df[name] = [v[0] for v in src.sample(zip(df.x, df.y))]
    with rasterio.open(layers["landcover"]) as src:
        df["worldcover"] = [int(v[0]) for v in src.sample(zip(df.x, df.y))]
    lon, lat = Transformer.from_crs(grid.crs, "EPSG:4326", always_xy=True).transform(df.x.values, df.y.values)
    df["lon"], df["lat"] = np.round(lon, 7), np.round(lat, 7)
    return gpd.GeoDataFrame(df, geometry=[Point(xy) for xy in zip(df.x, df.y)], crs=grid.crs)


def checkpoint_stats(cfg: dict, cps: gpd.GeoDataFrame, bands: list[str]) -> pd.DataFrame:
    rows = []
    boot = int(cfg["stats"]["bootstrap"])
    for b in bands:
        for name, sub in [("ALL", cps)] + [(c, cps[cps.cover == c]) for c in ("NVA", "VVA")]:
            rows.append({"band": b, "cover": name, **exact_summary(sub[f"err_{b}_m"], boot, 1)})
    return table(rows)
