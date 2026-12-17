"""End-to-end run on synthetic data with every remote source replaced by a local file.

The synthetic GEM-15 tile is built the way the real one is laid out: WGS 84 /
UTM 15N, EGM2008 heights, 15 m pixels on its own origin, one 6-band COG.  The
terrain is a steep tilted plane, so a missed ~1.2 m WGS84->NAD83 shift or a
missed datum offset would show up as a clear bias.  The `dsm` band carries no
error, so it must come back with ~0 error; the `dtm` band carries a known bias
and noise per land cover.
"""

import json

import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from pyproj import Transformer
from rasterio.transform import from_origin

import demeval.gem15 as gem15
import demeval.landcover as landcover
import demeval.threedep as threedep
from demeval.cli import main
from demeval.datum import DatumChain, horizontal_shift, wgs84_twin

OFFSET = -0.40          # pretend H_NAVD88 - H_EGM2008 (m)
BBOX = [-94.180, 36.050, -94.150, 36.075]
SPLIT_LON = -94.165     # trees west, grass east
BIAS = {"VVA": 1.0, "NVA": 0.2}
SIGMA = {"VVA": 1.5, "NVA": 0.5}


def truth(x, y):
    return 250 + 0.15 * (x - 395000) + 25 * np.cos(y / 700.0)


def _write(path, arr, crs, transform, nodata=None, names=None):
    arr = np.atleast_3d(arr).transpose(2, 0, 1) if arr.ndim == 2 else arr
    with rasterio.open(path, "w", driver="GTiff", width=arr.shape[2], height=arr.shape[1],
                       count=arr.shape[0], dtype=arr.dtype, crs=crs, transform=transform,
                       nodata=nodata, tiled=True, compress="deflate") as d:
        d.write(arr)
        for i, n in enumerate(names or [], 1):
            d.set_band_description(i, n)


@pytest.fixture
def synthetic(tmp_path, monkeypatch):
    frame = Transformer.from_crs("EPSG:9057", "EPSG:6319", always_xy=True)

    def fake_build(cls, geoid="GEOID18", epoch=2023.5, network=True):
        return cls(geoid, epoch, None, frame, None)

    monkeypatch.setattr(DatumChain, "build", classmethod(fake_build))
    monkeypatch.setattr(DatumChain, "offset_egm2008_to_navd88",
                        lambda self, lon, lat: np.full(np.shape(lon), OFFSET))
    monkeypatch.setattr(DatumChain, "describe", lambda self: {"geoid": self.geoid, "epoch": self.epoch})

    to6344 = Transformer.from_crs("EPSG:4326", "EPSG:6344", always_xy=True)
    xs, ys = to6344.transform([BBOX[0], BBOX[2]], [BBOX[1], BBOX[3]])
    L, R = int(min(xs)) - 600, int(max(xs)) + 600
    B, T = int(min(ys)) - 600, int(max(ys)) + 600
    L, T = L + 7, T + 3  # integer metres, deliberately not on a 15 m multiple

    # --- 3DEP: project A (newest) in two tiles with a hole; project B (older, +5 m) below
    tiles, items = [], []
    mid = L + (R - L) // 2 + 4
    for name, (l, r) in [("a1", (L, mid)), ("a2", (mid, R))]:
        h, w = T - B, r - l
        cols = l + np.arange(w) + 0.5
        rows = T - np.arange(h) - 0.5
        z = truth(cols[None, :], rows[:, None]).astype("float32")
        if name == "a1":
            z[800:1100, 800:1100] = -9999  # hole for project B to fill
        p = tmp_path / f"{name}.tif"
        _write(p, z, "EPSG:6344", from_origin(l, T, 1, 1), nodata=-9999)
        tiles.append(str(p))
        items.append({"title": f"USGS 1 Meter 15 x{name}y1 AR_TEST_2023", "project": "AR_TEST_2023",
                      "downloadURL": str(p), "publicationDate": "2024-01-01"})
    h, w = T - B, R - L
    zb = truth((L + np.arange(w) + 0.5)[None, :], (T - np.arange(h) - 0.5)[:, None]) + 5
    pb = tmp_path / "b.tif"
    _write(pb, zb.astype("float32"), "EPSG:6344", from_origin(L, T, 1, 1), nodata=-9999)
    tiles.append(str(pb))
    items.append({"title": "USGS 1 Meter 15 xby1 AR_OLD_2015", "project": "AR_OLD_2015",
                  "downloadURL": str(pb), "publicationDate": "2016-01-01"})
    monkeypatch.setattr(threedep, "query_tnm", lambda cfg, bbox, cache: items)
    monkeypatch.setattr(threedep, "fetch", lambda its, d, dl: tiles)

    # --- GEM-15: WGS84/UTM15N, own 15 m origin, EGM2008, bands named like the real COG
    cx, cy = (L + R) / 2, (B + T) / 2
    dx, dy = horizontal_shift(DatumChain.build(), "EPSG:6344", cx, cy)
    gl, gt = L - 300 + 4.0, T + 300 - 9.0
    n_c, n_r = int((R - L + 600) / 15), int((T - B + 600) / 15)
    gx = gl + (np.arange(n_c) + 0.5) * 15
    gy = gt - (np.arange(n_r) + 0.5) * 15
    GX, GY = np.meshgrid(gx, gy)
    z_navd = truth(GX - float(dx), GY - float(dy))
    lon, _ = Transformer.from_crs(wgs84_twin("EPSG:6344"), "EPSG:4326", always_xy=True).transform(GX, GY)
    rng = np.random.default_rng(7)
    west = lon < SPLIT_LON
    err = np.where(west, rng.normal(BIAS["VVA"], SIGMA["VVA"], GX.shape),
                   rng.normal(BIAS["NVA"], SIGMA["NVA"], GX.shape))
    dsm = z_navd - OFFSET
    dtm = z_navd + err - OFFSET
    # Real v1.1 layout: `dsm` asset = dsm + percentiles + std; `dtm` is a separate asset
    names = ["dsm", "dsm_percentile_5", "dsm_percentile_50", "dsm_percentile_95", "dsm_std"]
    stack = np.stack([dsm, dsm, dsm, dsm, np.zeros_like(dsm)]).astype("float32")
    pg = tmp_path / "gem_dsm.tif"
    _write(pg, stack, "EPSG:32615", from_origin(gl, gt, 15, 15), nodata=np.nan, names=names)
    pt = tmp_path / "gem_dtm.tif"
    _write(pt, dtm.astype("float32"), "EPSG:32615", from_origin(gl, gt, 15, 15), nodata=np.nan,
           names=["dtm"])
    item = {"id": "gem15_test_tile", "bbox": [-95, 35, -93, 37],
            "assets": {"dsm": {"href": str(pg), "raster:bands": [{"name": n} for n in names]},
                       "dtm": {"href": str(pt), "raster:bands": [{"name": "dtm"}]}}}
    monkeypatch.setattr(gem15, "find_items", lambda url, bbox, cache: [item])

    # --- WorldCover: EPSG:4326, ~10 m, trees west / grassland east
    res = 1 / 12000
    wl, wt = BBOX[0] - 0.02, BBOX[3] + 0.02
    nc, nr = int((BBOX[2] - BBOX[0] + 0.04) / res), int((BBOX[3] - BBOX[1] + 0.04) / res)
    lons = wl + (np.arange(nc) + 0.5) * res
    wc = np.where(lons[None, :] < SPLIT_LON, 10, 30).repeat(nr, 0).astype("uint8")
    pw = tmp_path / "wc.tif"
    _write(pw, wc, "EPSG:4326", from_origin(wl, wt, res, res), nodata=0)
    monkeypatch.setattr(landcover, "worldcover_tiles", lambda bbox: [str(pw)])

    # --- GCPs in Arkansas North State Plane (US ft) on the true surface
    pts_ll = [(-94.172, 36.058), (-94.168, 36.068), (-94.158, 36.055), (-94.154, 36.071)]
    x6344, y6344 = to6344.transform(*zip(*pts_ll))
    sp = Transformer.from_crs("EPSG:4326", "EPSG:3433", always_xy=True).transform(*zip(*pts_ll))
    gcp = pd.DataFrame({"point_id": list("ABCD"), "x": sp[0], "y": sp[1], "crs": "EPSG:3433",
                        "height": truth(np.array(x6344), np.array(y6344)) / (1200 / 3937),
                        "height_units": "usft", "vertical_datum": "NAVD88"})
    pgcp = tmp_path / "gcp.csv"
    gcp.to_csv(pgcp, index=False)

    cfg = {"name": "synthetic", "workdir": str(tmp_path / "work"),
           "aoi": {"type": "bbox", "bbox": BBOX},
           "grid": {"crs": "EPSG:6344", "resolution_m": 15, "block_size": 64},
           "sampling": {"per_stratum": 60, "min_spacing_m": 60},
           "stats": {"bootstrap": 200},
           "gcp": {"csv": str(pgcp)}}
    pc = tmp_path / "cfg.yaml"
    pc.write_text(yaml.safe_dump(cfg))
    return pc, tmp_path / "work" / "synthetic"


def test_pipeline_recovers_known_errors(synthetic):
    cfg, out = synthetic
    assert main(["run", str(cfg)]) == 0

    with rasterio.open(out / "ref_3dep_project_id.tif") as s:
        pid = s.read(1)
    with rasterio.open(out / "diff_gem15_dsm_minus_3dep.tif") as s:
        e_dsm = s.read(1)
    with rasterio.open(out / "diff_gem15_dtm_minus_3dep.tif") as s:
        e_dtm = s.read(1)
    with rasterio.open(out / "strata.tif") as s:
        cover = s.read(1) % 10
    newest = (pid == 0) & np.isfinite(e_dsm)
    # error-free band: horizontal shift + datum offset handled -> ~0 error
    assert abs(np.mean(e_dsm[newest])) < 0.005
    assert np.sqrt(np.mean(e_dsm[newest] ** 2)) < 0.01
    # the older (+5 m) project fills only the newer project's hole
    assert (pid == 1).sum() > 0 and (pid == 0).sum() > 10 * (pid == 1).sum()
    assert np.nanmean(e_dsm[pid == 1]) == pytest.approx(-5.0, abs=0.01)
    # known per-cover bias survives the bilinear resampling
    for code, name in ((1, "NVA"), (2, "VVA")):
        m = newest & (cover == code)
        assert np.mean(e_dtm[m]) == pytest.approx(BIAS[name], abs=0.08)
    full = pd.read_csv(out / "stats_full_raster.csv")
    assert {"ALL", "NVA", "VVA"} <= set(full.cover)

    cps = pd.read_csv(out / "checkpoints.csv")
    assert set(cps.cover) == {"NVA", "VVA"}
    assert (cps.groupby("cover").size() >= 30).all()
    xy = cps[["x", "y"]].to_numpy()
    d = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))
    np.fill_diagonal(d, np.inf)
    # spacing is enforced within each stratum
    for c in ("NVA", "VVA"):
        m = (cps.cover == c).to_numpy()
        assert d[np.ix_(m, m)].min() >= 60 - 1e-6

    g = pd.read_csv(out / "stats_gcp.csv").set_index("surface")
    assert g.loc["3dep_1m", "rmse_m"] < 0.01
    assert g.loc["gem15_dsm", "rmse_m"] < 0.1

    meta = json.loads((out / "run_metadata.json").read_text())
    assert meta["gem15_items"] == ["gem15_test_tile"]
    # web pages: both written, numbers filled in, no survey control coordinates anywhere
    from demeval.config import load_config
    from demeval.site import write_site
    site = write_site(load_config(cfg), out_root=out.parent.parent / "docs")
    idx, plain = (site / "index.html").read_text(), (site / "report.html").read_text()
    assert "maplibre-gl" in idx and "maplibre-gl" not in plain
    assert all("Every accuracy figure on this page is <b>vertical</b>" in p and "Typical vertical difference" in p for p in (idx, plain))
    assert (site / "data" / "diff_dtm.png").exists() and (site / "img" / "fig_map_dtm.png").exists()
    gj = json.loads((site / "data" / "checkpoints.geojson").read_text())
    assert len(gj["features"]) == len(cps)
    gcp_pts = pd.read_csv(out / "gcp_qc_points.csv")
    blob = "".join(p.read_text(errors="ignore") for p in site.rglob("*") if p.suffix in (".html", ".geojson"))
    for x in gcp_pts["x"].round(4).astype(str):
        assert x not in blob
    rep = (out / "REPORT.md").read_text()
    assert "Every accuracy figure in this report is **vertical**" in rep
    assert "## Summary" in rep and "open ground" in rep and "under vegetation" in rep
    for f in ["fig_error_histograms.png", "fig_rmse_by_slope.png", "fig_map_dtm.png",
              "checkpoints.gpkg", "cog/diff_gem15_dtm_minus_3dep.tif"]:
        assert (out / f).exists(), f
