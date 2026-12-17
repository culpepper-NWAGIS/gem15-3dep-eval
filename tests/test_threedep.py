"""3DEP handling: project keys and 0.5 m OPR tiles pooled across 1 km tile seams."""

import numpy as np
import rasterio
from rasterio.transform import from_origin

from demeval.grid import Grid
from demeval.threedep import aggregate_to_grid, project_of

OPR = "Original Product Resolution (OPR) Digital Elevation Model (DEM)"
ONE = "Digital Elevation Model (DEM) 1 meter"


def test_project_keys_from_url():
    opr = {"downloadURL": "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/OPR/Projects/"
                          "AR_Western_B24/AR_Western_2_B24/TIFF/USGS_OPR_AR_Western_B24_15SUV930970.tif",
           "title": "USGS Original Product Resolution AR_Western_B24 15SUV930970"}
    one = {"downloadURL": "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1m/Projects/"
                          "AR_R6_WashingtonCO_2015/TIFF/USGS_one_meter_x39y400_AR_R6_WashingtonCO_2015.tif",
           "title": "USGS 1 Meter 15 x39y400 AR R6-WashingtonCO 2015"}
    assert project_of(opr, OPR) == "AR_Western_B24 [OPR]"
    assert project_of(one, ONE) == "AR_R6_WashingtonCO_2015 [1m]"
    assert project_of({"title": "USGS 1 Meter 15 x39y400 AR R6-WashingtonCO 2015"}, ONE) \
        == "AR R6-WashingtonCO 2015 [1m]"


def test_half_metre_tiles_pool_across_seams(tmp_path):
    """Two adjacent 1 km x 1 km, 0.5 m tiles; 1000 m is not a multiple of 15 m, so
    some 15 m cells straddle the seam and must be filled from both tiles."""
    paths, items = [], []
    for k, x0 in enumerate((393000, 394000)):
        n = 2000
        xs = x0 + (np.arange(n) + 0.5) * 0.5
        z = np.repeat((300 + 0.01 * xs)[None, :], n, 0).astype("float32")
        p = tmp_path / f"t{k}.tif"
        with rasterio.open(p, "w", driver="GTiff", width=n, height=n, count=1, dtype="float32",
                           crs="EPSG:6344", transform=from_origin(x0, 3998000, 0.5, 0.5),
                           nodata=-9999, tiled=True) as d:
            d.write(z, 1)
        paths.append(str(p))
        items.append({"project": "AR_Western_B24 [OPR]", "title": p.name})
    grid = Grid.from_bounds("EPSG:6344", (393100, 3997100, 394900, 3997900), 15, block=40)
    cfg = {"threedep": {"min_valid_fraction": 0.9, "download": True, "keep_raw": True}}
    out, pid = aggregate_to_grid(cfg, grid, items, paths, tmp_path)
    with rasterio.open(out) as s:
        v = s.read(1)
    assert np.isfinite(v).all(), "seam cells were dropped"
    xc = grid.x0 + (np.arange(grid.width) + 0.5) * grid.res
    assert np.allclose(v, 300 + 0.01 * xc[None, :], atol=1e-3)


def test_oversized_project_files_are_skipped(tmp_path, monkeypatch):
    import demeval.threedep as td

    class R:
        def __init__(self, items): self.items = items
        def raise_for_status(self): pass
        def json(self): return {"items": self.items, "total": len(self.items)}

    tiles = [{"title": "USGS Original Product Resolution AR_Western_B24 15SUV930970",
              "downloadURL": "https://x/Elevation/OPR/Projects/AR_Western_B24/WU/TIFF/a.tif",
              "sizeInBytes": 9_000_000, "publicationDate": "2026-04-21"},
             {"title": "USGS OPR FEMA Region 6 Arkansas QL2 LiDAR 1878",
              "downloadURL": "https://x/Elevation/OPR/Projects/FEMA_R6/TIFF/big.tif",
              "sizeInBytes": 8_138_000_000, "publicationDate": "2019-01-01"}]
    monkeypatch.setattr(td.requests, "get", lambda *a, **k: R(tiles))
    cfg = {"threedep": {"dataset": [OPR], "api_url": "u", "prefer": "newest",
                        "title_filter": None, "max_tile_mb": 1000}}
    got = td.query_tnm(cfg, (-94.2, 36.0, -94.1, 36.1), tmp_path / "p.json")
    assert [i["title"] for i in got] == [tiles[0]["title"]]
