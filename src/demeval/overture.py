"""Small Overture Maps basemap tiles for the study-area web page.

Overture publishes PMTiles for each release, but says not to use them directly
in production.  Instead, this copies just the tiles covering the study area
(plus a margin) out of the release archives into small local PMTiles files
that are served alongside the page.  Reading uses HTTP range requests, so only
the needed tiles are downloaded.  No extra command-line tool is required.

Attribution (shown on the map): (c) OpenStreetMap contributors, Overture Maps Foundation.
"""

from __future__ import annotations

import functools
import logging
import math
from pathlib import Path

import requests
from pmtiles.reader import Reader
from pmtiles.tile import zxy_to_tileid
from pmtiles.writer import Writer

from . import HTTP_HEADERS

log = logging.getLogger(__name__)

TILES_URL = ("https://overturemaps-extras-us-west-2.s3.us-west-2.amazonaws.com/"
             "tiles/{release}/{theme}.pmtiles")
THEMES = ("base", "transportation", "buildings")


def _tile_range(bbox, z):
    w, s, e, n = bbox

    def xy(lon, lat):
        lat = max(min(lat, 85.0511), -85.0511)
        x = (lon + 180) / 360 * 2 ** z
        y = (1 - math.log(math.tan(math.radians(lat)) + 1 / math.cos(math.radians(lat))) / math.pi) / 2 * 2 ** z
        return int(x), int(y)

    x0, y0 = xy(w, n)
    x1, y1 = xy(e, s)
    return range(max(x0, 0), min(x1, 2 ** z - 1) + 1), range(max(y0, 0), min(y1, 2 ** z - 1) + 1)


def _remote_reader(url: str) -> Reader:
    session = requests.Session()
    session.headers.update(HTTP_HEADERS)

    @functools.lru_cache(maxsize=4096)
    def get_bytes(offset, length):
        r = session.get(url, headers={"Range": f"bytes={offset}-{offset + length - 1}"}, timeout=120)
        r.raise_for_status()
        if r.status_code != 206 and offset:
            raise RuntimeError(f"{url} does not support range requests")
        return r.content[:length]

    return Reader(get_bytes)


def extract(src_reader: Reader, out_path: Path, bbox, max_zoom: int = 15, min_zoom: int = 0) -> int:
    """Copy tiles intersecting bbox (lon/lat) from src_reader into a new PMTiles file."""
    header = dict(src_reader.header())
    metadata = src_reader.metadata()
    zmax = min(max_zoom, header["max_zoom"])
    zmin = max(min_zoom, header["min_zoom"])
    ids = []
    for z in range(zmin, zmax + 1):
        xs, ys = _tile_range(bbox, z)
        ids += [(zxy_to_tileid(z, x, y), z, x, y) for x in xs for y in ys]
    ids.sort()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    tmp = out_path.with_suffix(".partial")
    with open(tmp, "wb") as f:
        w = Writer(f)
        for tid, z, x, y in ids:
            data = src_reader.get(z, x, y)
            if data:
                w.write_tile(tid, data)
                n += 1
        lo_w, lo_s, hi_e, hi_n = bbox
        header.update(min_zoom=zmin, max_zoom=zmax,
                      min_lon_e7=int(lo_w * 1e7), min_lat_e7=int(lo_s * 1e7),
                      max_lon_e7=int(hi_e * 1e7), max_lat_e7=int(hi_n * 1e7),
                      center_zoom=min(13, zmax),
                      center_lon_e7=int((lo_w + hi_e) / 2 * 1e7),
                      center_lat_e7=int((lo_s + hi_n) / 2 * 1e7))
        w.finalize(header, metadata)
    tmp.replace(out_path)
    return n


def extract_overture(bbox, out_dir: Path, release: str, max_zoom: int = 15,
                     themes=THEMES, margin_deg: float = 0.02) -> dict:
    """Extract the study-area tiles for each theme; returns {theme: (path, n_tiles, MB)}."""
    w, s, e, n = bbox
    box = (w - margin_deg, s - margin_deg, e + margin_deg, n + margin_deg)
    done = {}
    for theme in themes:
        url = TILES_URL.format(release=release, theme=theme)
        path = out_dir / f"{theme}.pmtiles"
        log.info("Overture %s: extracting %s", theme, url)
        count = extract(_remote_reader(url), path, box, max_zoom=max_zoom)
        done[theme] = (path, count, path.stat().st_size / 1e6)
        log.info("Overture %s: %d tiles, %.1f MB", theme, count, done[theme][2])
    return done
