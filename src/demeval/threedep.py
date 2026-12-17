"""USGS 3DEP 1 m DEM: find tiles with the TNM Access API and aggregate to 15 m.

Aggregation is an area mean of the 1 m bare-earth DEM inside each 15 m cell,
which mirrors how GEM-15 builds its 15 m cells (mean of finer native cells).
Where several lidar projects overlap, the preferred project (newest by
default) wins cell by cell; tiles of one project are pooled so tile seams do
not leave gaps.
"""

from __future__ import annotations

import json
import logging
import os
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import rasterio
import requests
from rasterio.enums import Resampling
from rasterio.warp import reproject
from rasterio.windows import Window, from_bounds

from . import HTTP_HEADERS
from .gem15 import GDAL_HTTP_ENV
from .grid import Grid, create_raster

log = logging.getLogger(__name__)

TILE_RE = re.compile(r"x\d+y\d+\s+(.*)$")
URL_PROJECT_RE = re.compile(r"/Elevation/([^/]+)/Projects/([^/]+)/")
SHORT = {"Digital Elevation Model (DEM) 1 meter": "1m",
         "Original Product Resolution (OPR) Digital Elevation Model (DEM)": "OPR"}


def project_of(item: dict, dataset: str) -> str:
    """Stable project key, e.g. 'AR_Western_B24 [OPR]' or 'AR_R6_WashingtonCO_2015 [1m]'.

    Taken from the download URL (.../Elevation/<product>/Projects/<project>/...), which
    is consistent across products; the title is the fallback.  The product is part of
    the key so the same lidar published as both OPR and 1 m is never pooled twice.
    """
    m = URL_PROJECT_RE.search(item.get("downloadURL", ""))
    if m:
        name = m.group(2)
    else:
        t = TILE_RE.search(item.get("title", ""))
        name = (t.group(1) if t else item.get("title", "")).strip()
    return f"{name} [{SHORT.get(dataset, dataset)}]"


def query_tnm(cfg: dict, bbox, cache: Path) -> list[dict]:
    if cache.exists():
        return json.loads(cache.read_text())
    t = cfg["threedep"]
    datasets = t["dataset"] if isinstance(t["dataset"], list) else [t["dataset"]]
    items = []
    for ds in datasets:
        offset, got = 0, []
        while True:
            params = dict(datasets=ds, bbox=",".join(f"{v:.6f}" for v in bbox),
                          prodFormats="GeoTIFF", max=500, offset=offset, outputFormat="JSON")
            r = requests.get(t["api_url"], params=params, timeout=120, headers=HTTP_HEADERS)
            r.raise_for_status()
            js = r.json()
            batch = js.get("items", [])
            got += batch
            offset += len(batch)
            if not batch or offset >= int(js.get("total", 0)):
                break
        for it in got:
            it["dataset"] = ds
            it["project"] = project_of(it, ds)
        log.info("3DEP '%s': %d tile(s)", ds, len(got))
        items += got
    if t.get("title_filter"):
        keep = t["title_filter"] if isinstance(t["title_filter"], list) else [t["title_filter"]]
        items = [i for i in items if any(k in i.get("title", "") for k in keep)]
    cap = float(t.get("max_tile_mb") or 0)
    if cap:
        big = [i for i in items if int(i.get("sizeInBytes") or 0) > cap * 1e6]
        for i in big:
            log.warning("3DEP: skipping %s (%.0f MB > max_tile_mb %.0f): a project-wide file, "
                        "not a tile", i.get("title"), int(i["sizeInBytes"]) / 1e6, cap)
        items = [i for i in items if i not in big]
    if not items:
        raise RuntimeError(f"TNM returned no {datasets} products for {bbox}")
    # newest publication first (or oldest); ties keep the dataset order given in the config
    rev = t["prefer"] == "newest"
    order = {d: k for k, d in enumerate(datasets)}
    items.sort(key=lambda i: (i.get("publicationDate") or "", -order[i["dataset"]]), reverse=rev)
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(items, indent=1))
    projects = list(dict.fromkeys(i["project"] for i in items))
    log.info("3DEP: %d tiles in %d project(s), priority: %s", len(items), len(projects), projects)
    return items


def fetch(items: list[dict], cache_dir: Path, download: bool) -> list[str]:
    """Download tiles (resumable) or return /vsicurl/ paths for streaming."""
    paths = []
    for it in items:
        url = it["downloadURL"]
        if not download:
            paths.append("/vsicurl/" + url)
            continue
        dst = cache_dir / Path(url).name
        dst.parent.mkdir(parents=True, exist_ok=True)
        size = int(it.get("sizeInBytes") or 0)
        # A finished file is always complete: downloads go to .part and are renamed only at
        # the end. (TNM's sizeInBytes is approximate, so it is not used to judge completeness.)
        if dst.exists():
            paths.append(str(dst))
            continue
        part = dst.with_suffix(dst.suffix + ".part")
        have = part.stat().st_size if part.exists() else 0
        headers = dict(HTTP_HEADERS, **({"Range": f"bytes={have}-"} if have else {}))
        log.info("Downloading %s (%.0f MB)", dst.name, size / 1e6)
        with requests.get(url, stream=True, timeout=300, headers=headers) as r:
            r.raise_for_status()
            mode = "ab" if r.status_code == 206 else "wb"
            with open(part, mode) as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)
        os.replace(part, dst)
        paths.append(str(dst))
    return paths


def _same_projection(a, b) -> bool:
    """True when two CRSs share the same map projection on the NAD83 family
    (realizations differ by cm, far below a 15 m comparison)."""
    from pyproj import CRS
    ca, cb = CRS.from_user_input(a.to_wkt()), CRS.from_user_input(b.to_wkt())
    ca = ca.sub_crs_list[0] if ca.is_compound else ca
    cb = cb.sub_crs_list[0] if cb.is_compound else cb
    if not (ca.is_projected and cb.is_projected):
        return False
    same_op = ca.coordinate_operation.name == cb.coordinate_operation.name
    nad = all("NAD83" in c.datum.name or "North American Datum 1983" in c.datum.name for c in (ca, cb))
    unit_ok = all(c.axis_info[0].unit_name in ("metre", "meter") for c in (ca, cb))
    return same_op and nad and unit_ok


def _block_reduce(src, grid: Grid, w: Window, f: int):
    """Exact area mean of an integer-aligned fine raster into grid window w.

    Only the grid cells the tile actually overlaps are visited, in chunks of about
    3000 x 3000 fine pixels (36 MB) whatever the pixel size (1 m, 0.5 m, ...).
    """
    h, wd = int(w.height), int(w.width)
    tot = np.zeros((h, wd), "float64")
    cnt = np.zeros((h, wd), "int32")
    L, B, R, T = grid.window_bounds(w)
    sw = from_bounds(L, B, R, T, transform=src.transform)
    c0, r0 = sw.col_off, sw.row_off
    if abs(c0 - round(c0)) > 1e-6 or abs(r0 - round(r0)) > 1e-6:
        return None  # not aligned -> caller falls back to warping
    c0, r0 = int(round(c0)), int(round(r0))
    # grid cells (within this block) touched by the tile
    cc_lo = max(0, (-c0) // f)
    rr_lo = max(0, (-r0) // f)
    cc_hi = min(wd, -(-(src.width - c0) // f))
    rr_hi = min(h, -(-(src.height - r0) // f))
    if cc_lo >= cc_hi or rr_lo >= rr_hi:
        return tot, cnt
    step = max(10, 3000 // f)
    for rr in range(rr_lo, rr_hi, step):
        for cc in range(cc_lo, cc_hi, step):
            nh, nw = min(step, rr_hi - rr), min(step, cc_hi - cc)
            win = Window(c0 + cc * f, r0 + rr * f, nw * f, nh * f)
            a = src.read(1, window=win, boundless=True, masked=True, out_dtype="float32").filled(np.nan)
            a = a.reshape(nh, f, nw, f)
            ok = np.isfinite(a)
            tot[rr:rr + nh, cc:cc + nw] += np.where(ok, a, 0).sum(axis=(1, 3))
            cnt[rr:rr + nh, cc:cc + nw] += ok.sum(axis=(1, 3))
    return tot, cnt


def _warp_mean(src, grid: Grid, w: Window, t, f: int):
    """Fallback for tiles in another projection: average-resample in 3 km chunks."""
    from rasterio.warp import transform_bounds
    from rasterio.windows import transform as wtransform

    h, wd = int(w.height), int(w.width)
    tot = np.zeros((h, wd), "float64")
    cnt = np.zeros((h, wd), "float64")
    step = 200
    full = Window(0, 0, src.width, src.height)
    for rr in range(0, h, step):
        for cc in range(0, wd, step):
            nh, nw = min(step, h - rr), min(step, wd - cc)
            sub = Window(cc, rr, nw, nh)
            st = wtransform(sub, t)
            b = (st.c, st.f - nh * grid.res, st.c + nw * grid.res, st.f)
            sb = transform_bounds(grid.crs, src.crs, *b, densify_pts=11)
            try:
                win = from_bounds(*sb, transform=src.transform).round_offsets().round_lengths()
                win = win.intersection(full)
            except Exception:  # no overlap
                continue
            a = src.read(1, window=win, masked=True, out_dtype="float32")
            vals, ok = a.filled(np.nan), (~np.ma.getmaskarray(a)).astype("float32")
            mean = np.full((nh, nw), np.nan, "float32")
            frac = np.zeros((nh, nw), "float32")
            kw = dict(src_transform=src.window_transform(win), src_crs=src.crs,
                      dst_transform=st, dst_crs=grid.crs, resampling=Resampling.average)
            reproject(vals, mean, src_nodata=np.nan, dst_nodata=np.nan, **kw)
            reproject(ok, frac, **kw)
            n = frac * f * f
            tot[rr:rr + nh, cc:cc + nw] += np.where(np.isfinite(mean), mean, 0) * n
            cnt[rr:rr + nh, cc:cc + nw] += n
    return tot, cnt


def aggregate_to_grid(cfg: dict, grid: Grid, items: list[dict], paths: list[str],
                      out_dir: Path) -> tuple[Path, Path]:
    out = out_dir / "ref_3dep_15m.tif"
    src_ras = out_dir / "ref_3dep_project_id.tif"
    if out.exists() and src_ras.exists():
        return out, src_ras
    min_frac = float(cfg["threedep"]["min_valid_fraction"])
    projects = list(dict.fromkeys(i["project"] for i in items))
    tmp = out.with_suffix(".partial.tif")
    create_raster(tmp, grid, descriptions=["3DEP 1 m DEM, 15 m area mean, NAVD88, m"])
    create_raster(src_ras, grid, dtype="uint8", nodata=255,
                  descriptions=["index into threedep_projects.json"])
    (out_dir / "threedep_projects.json").write_text(json.dumps(
        [{"id": k, "project": p} for k, p in enumerate(projects)], indent=1))

    with rasterio.Env(**GDAL_HTTP_ENV):
        handles = [rasterio.open(p) for p in paths]
        try:
            n_blocks = sum(1 for _ in grid.blocks())
            for k, (w, t) in enumerate(grid.blocks(), start=1):
                L, B, R, T = grid.window_bounds(w)
                h, wd = int(w.height), int(w.width)
                pooled = defaultdict(lambda: [np.zeros((h, wd)), np.zeros((h, wd)), np.zeros((h, wd))])
                for it, src in zip(items, handles):
                    sl, sb, sr, st = src.bounds
                    if sl >= R or sr <= L or sb >= T or st <= B:
                        continue
                    f = grid.res / abs(src.res[0])
                    if abs(f - round(f)) > 1e-9:
                        raise ValueError(f"{it['title']}: pixel {src.res[0]} m does not divide {grid.res} m")
                    f = int(round(f))
                    r = None
                    if _same_projection(src.crs, grid.crs):
                        r = _block_reduce(src, grid, w, f)
                    if r is None:
                        r = _warp_mean(src, grid, w, t, f)
                    acc = pooled[it["project"]]
                    acc[0] += r[0]                      # sum of fine-pixel heights
                    acc[1] += r[1]                      # number of valid fine pixels
                    acc[2] += r[1] / float(f * f)       # covered fraction of the 15 m cell
                value = np.full((h, wd), np.nan, "float32")
                pid = np.full((h, wd), 255, "uint8")
                for j, proj in enumerate(projects):
                    if proj not in pooled:
                        continue
                    tot, cnt, frac = pooled[proj]
                    ok = (frac >= min_frac) & (cnt > 0) & np.isnan(value)
                    value[ok] = (tot[ok] / cnt[ok]).astype("float32")
                    pid[ok] = j
                with rasterio.open(tmp, "r+") as d:
                    d.write(value, 1, window=w)
                with rasterio.open(src_ras, "r+") as d:
                    d.write(pid, 1, window=w)
                log.info("3DEP block %d/%d", k, n_blocks)
        finally:
            for hnd in handles:
                hnd.close()
    os.replace(tmp, out)
    if cfg["threedep"]["download"] and not cfg["threedep"]["keep_raw"]:
        for p in paths:
            Path(p).unlink(missing_ok=True)
    return out, src_ras
