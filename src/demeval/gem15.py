"""GEM-15 v1.1: find tiles in the public STAC index and resample them to the grid.

Follows Google's own example (google-research/gem_15/examples/stac_example.py):
items are listed in `items.ndjson` next to `catalog.json`, and each item's
`dsm` asset is one multi-band COG whose `raster:bands` names the bands
(dsm, dtm, dsm_percentile_5/50/95, dsm_std).  Reads are anonymous HTTPS range
requests, so only the pixels inside the AOI are transferred.
"""

from __future__ import annotations

import json
import logging
import os
import urllib.parse
from pathlib import Path

import numpy as np
import rasterio
import requests
from rasterio.enums import Resampling
from rasterio.warp import reproject, transform_bounds
from rasterio.windows import from_bounds

from . import HTTP_HEADERS, USER_AGENT
from .datum import DatumChain, horizontal_shift, offset_surface, wgs84_twin
from .grid import Grid, apply, create_raster

log = logging.getLogger(__name__)

GDAL_HTTP_ENV = dict(
    GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
    CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif,.TIF,.tiff",
    GDAL_HTTP_MULTIRANGE="YES",
    GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
    GDAL_HTTP_MAX_RETRY="5",
    GDAL_HTTP_RETRY_DELAY="2",
    VSI_CACHE="TRUE",
    GDAL_HTTP_USERAGENT=USER_AGENT,
)


def _https(href: str) -> str:
    if href.startswith("gs://"):
        return "https://storage.googleapis.com/" + href[5:]
    return href


GCS_HTTPS = "https://storage.googleapis.com/"


def vsi(href: str, access: str = "https") -> str:
    """GDAL path for a URL (streamed with HTTP range requests) or a local file.

    access="vsigs" reads gs:// objects through GDAL's /vsigs/ driver, which uses
    Google credentials (GOOGLE_APPLICATION_CREDENTIALS, GS_OAUTH2_* or
    GS_ACCESS_KEY_ID/GS_SECRET_ACCESS_KEY) -- only needed if the bucket is not public.
    """
    if access == "vsigs" and (href.startswith("gs://") or href.startswith(GCS_HTTPS)):
        return "/vsigs/" + (href[5:] if href.startswith("gs://") else href[len(GCS_HTTPS):])
    href = _https(href)
    return "/vsicurl/" + href if href.startswith(("http://", "https://")) else href


def find_items(catalog_url: str, bbox, cache: Path) -> list[dict]:
    """Stream items.ndjson and keep items whose bbox intersects ours."""
    if cache.exists():
        return json.loads(cache.read_text())
    url = catalog_url if catalog_url.endswith(".ndjson") else urllib.parse.urljoin(catalog_url, "items.ndjson")
    w, s, e, n = bbox
    keep = []
    log.info("Scanning GEM-15 STAC index %s", url)
    headers = dict(HTTP_HEADERS)
    if os.environ.get("GEM15_BEARER_TOKEN"):  # e.g. $(gcloud auth print-access-token)
        headers["Authorization"] = "Bearer " + os.environ["GEM15_BEARER_TOKEN"]
    with requests.get(url, stream=True, timeout=120, headers=headers) as r:
        r.raise_for_status()
        for line in r.iter_lines():
            if not line.strip():
                continue
            rec = json.loads(line)
            b = rec.get("bbox")
            if b and b[0] < e and b[2] > w and b[1] < n and b[3] > s:
                keep.append(rec)
    if not keep:
        raise RuntimeError(f"No GEM-15 items intersect {bbox}")
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(keep))
    log.info("GEM-15 items: %s", [i["id"] for i in keep])
    return keep


def locate_band(item: dict, name: str, preferred: str = "dsm") -> tuple[str, int]:
    """(asset key, 1-based band index) holding band `name`.

    GEM-15 v1.1 splits bands across assets (the `dsm` COG holds dsm + percentiles
    + std, while `dtm` is its own asset), so search the preferred asset first,
    then every asset's band list, then an asset simply named after the band.
    """
    assets = item["assets"]
    order = [preferred] + [k for k in assets if k != preferred] if preferred in assets else list(assets)
    for key in order:
        a = assets[key]
        names = [b.get("name") for b in (a.get("raster:bands") or a.get("eo:bands") or [])]
        if name in names:
            return key, names.index(name) + 1
    if name in assets:
        return name, 1
    listing = {k: [b.get("name") for b in (v.get("raster:bands") or v.get("eo:bands") or [])]
               for k, v in assets.items()}
    raise KeyError(f"Band {name!r} not found in item {item['id']}; assets: {listing}")


def band_index(item: dict, asset: str, name: str) -> int:  # kept for compatibility
    return locate_band(item, name, asset)[1]


def resample_to_grid(cfg: dict, grid: Grid, items: list[dict], chain: DatumChain,
                     out_dir: Path) -> dict[str, Path]:
    """Write one NAVD88-referenced GeoTIFF per requested band on the grid."""
    gcfg = cfg["gem15"]
    rs = Resampling[gcfg["resampling"]]
    outs = {b: out_dir / f"gem15_{b}_navd88.tif" for b in gcfg["bands"]}
    if all(p.exists() for p in outs.values()):
        return outs
    tmp = {b: p.with_suffix(".partial.tif") for b, p in outs.items()}
    for b, p in tmp.items():
        create_raster(p, grid, descriptions=[f"GEM-15 v1.1 {b}, NAVD88 ({chain.geoid}), m"])

    twin = wgs84_twin(grid.crs)
    # one open handle per (item, asset) actually needed for the requested bands
    plan: dict[str, list[tuple]] = {b: [] for b in gcfg["bands"]}
    handles: dict[str, rasterio.io.DatasetReader] = {}
    with rasterio.Env(**GDAL_HTTP_ENV):
        for it in items:
            for b in gcfg["bands"]:
                key, idx = locate_band(it, b, gcfg["asset"])
                href = vsi(it["assets"][key]["href"], gcfg.get("access", "https"))
                if href not in handles:
                    handles[href] = rasterio.open(href)
                plan[b].append((handles[href], idx))
                log.info("GEM-15 %s: %s band %d of asset '%s'", it["id"], b, idx, key)
        try:
            n_blocks = sum(1 for _ in grid.blocks())
            for k, (w, t) in enumerate(grid.blocks(), start=1):
                h, wd = int(w.height), int(w.width)
                cx, cy = apply(t, wd / 2, h / 2)
                dx, dy = horizontal_shift(chain, grid.crs, cx, cy)
                # Grid pixel (x, y) in NAD83 sits at (x+dx, y+dy) in the WGS84 twin.
                t_twin = rasterio.Affine(t.a, t.b, t.c + float(dx), t.d, t.e, t.f + float(dy))
                bb_twin = (t_twin.c, t_twin.f - h * grid.res, t_twin.c + wd * grid.res, t_twin.f)
                offset = None
                for band in gcfg["bands"]:
                    acc = np.full((h, wd), np.nan, "float32")
                    for src, idx in plan[band]:
                        sb = transform_bounds(twin, src.crs, *bb_twin, densify_pts=5)
                        pad = 3 * max(abs(src.res[0]), abs(src.res[1]))
                        sb = (sb[0] - pad, sb[1] - pad, sb[2] + pad, sb[3] + pad)
                        L, B, R, T = src.bounds
                        if sb[0] >= R or sb[2] <= L or sb[1] >= T or sb[3] <= B:
                            continue
                        win = from_bounds(*sb, transform=src.transform).round_offsets().round_lengths()
                        win = win.intersection(rasterio.windows.Window(0, 0, src.width, src.height))
                        data = src.read(idx, window=win,
                                        out_dtype="float32", masked=True).filled(np.nan)
                        if not np.isfinite(data).any():
                            continue
                        dst = np.full((h, wd), np.nan, "float32")
                        reproject(data, dst, src_transform=src.window_transform(win), src_crs=src.crs,
                                  src_nodata=np.nan, dst_transform=t_twin, dst_crs=twin,
                                  dst_nodata=np.nan, resampling=rs)
                        fill = np.isnan(acc) & np.isfinite(dst)
                        acc[fill] = dst[fill]
                    if np.isfinite(acc).any():
                        if offset is None:
                            offset = offset_surface(chain, grid.crs, t, h, wd,
                                                    cfg["datum"]["offset_lattice_px"])
                        acc = acc + offset
                    with rasterio.open(tmp[band], "r+") as dst_ds:
                        dst_ds.write(acc, 1, window=w)
                if k % 10 == 0 or k == n_blocks:
                    log.info("GEM-15 block %d/%d", k, n_blocks)
        finally:
            for h_ in handles.values():
                h_.close()
    for b in outs:
        os.replace(tmp[b], outs[b])
    return outs
