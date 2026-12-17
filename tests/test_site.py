"""Web pages and Overture extraction."""

from pathlib import Path

from pmtiles.reader import MmapSource, Reader
from pmtiles.tile import Compression, TileType, zxy_to_tileid
from pmtiles.writer import Writer

from demeval.overture import _tile_range, extract

BBOX = (-94.235, 36.03, -94.115, 36.13)


def _source_archive(path: Path, maxz=16):
    """Fake 'global' archive: every tile in a box larger than BBOX, payload = 'z/x/y'."""
    big = (-95.0, 35.5, -93.5, 36.8)
    tiles = []
    for z in range(0, maxz + 1):
        xs, ys = _tile_range(big, z)
        tiles += [(zxy_to_tileid(z, x, y), z, x, y) for x in xs for y in ys]
    tiles.sort()
    with open(path, "wb") as f:
        w = Writer(f)
        for tid, z, x, y in tiles:
            w.write_tile(tid, f"{z}/{x}/{y}".encode())
        w.finalize({"tile_type": TileType.MVT, "tile_compression": Compression.NONE,
                    "min_zoom": 0, "max_zoom": maxz, "min_lon_e7": -950000000, "min_lat_e7": 355000000,
                    "max_lon_e7": -935000000, "max_lat_e7": 368000000, "center_zoom": 8,
                    "center_lon_e7": -942000000, "center_lat_e7": 361000000},
                   {"vector_layers": [{"id": "segment"}]})


def test_extract_keeps_only_study_area_tiles(tmp_path):
    src = tmp_path / "src.pmtiles"
    _source_archive(src)
    out = tmp_path / "out.pmtiles"
    with open(src, "rb") as f:
        n = extract(Reader(MmapSource(f)), out, BBOX, max_zoom=15)
    expected = sum(len(xs) * len(ys) for xs, ys in (_tile_range(BBOX, z) for z in range(16)))
    assert n == expected
    with open(out, "rb") as f:
        r = Reader(MmapSource(f))
        h = r.header()
        assert h["max_zoom"] == 15 and r.metadata()["vector_layers"][0]["id"] == "segment"
        xs, ys = _tile_range(BBOX, 15)
        assert r.get(15, xs[0], ys[0]) == f"15/{xs[0]}/{ys[0]}".encode()
        far = _tile_range((-93.6, 36.7, -93.55, 36.75), 15)
        assert r.get(15, far[0][0], far[1][0]) is None
    assert out.stat().st_size < src.stat().st_size / 20
