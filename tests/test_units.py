import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.transform import from_origin

from demeval.datum import DatumChain, horizontal_shift, wgs84_twin
from demeval.derive import homogeneous3, slope_deg
from demeval.gcp import UNITS, bilinear, read_gcps
from demeval.grid import Grid
from demeval.stats import ErrorAccumulator, exact_summary


def test_streaming_stats_match_exact():
    rng = np.random.default_rng(0)
    e = np.r_[rng.normal(0.3, 1.2, 200_000), rng.normal(-2, 3, 20_000)]
    acc = ErrorAccumulator()
    for part in np.array_split(e, 7):
        acc.add(part)
    s, x = acc.summary(), exact_summary(e)
    for k in ("mean_m", "std_m", "rmse_m", "mae_m"):
        assert s[k] == pytest.approx(x[k], rel=1e-9)
    for k in ("median_m", "nmad_m", "le90_m", "p05_m", "p95_m"):
        assert s[k] == pytest.approx(x[k], abs=0.01)


def test_nmad_of_normal_is_sigma():
    e = np.random.default_rng(1).normal(0, 2.0, 400_000)
    assert exact_summary(e)["nmad_m"] == pytest.approx(2.0, rel=0.01)


def test_grid_snaps_outward_and_blocks_cover():
    g = Grid.from_bounds("EPSG:6344", (391007.0, 3990011.0, 402003.0, 3999998.0), 15, block=100)
    L, B, R, T = g.bounds
    assert L <= 391007 and B <= 3990011 and R >= 402003 and T >= 3999998
    assert L % 15 == 0 and T % 15 == 0
    assert sum(int(w.width * w.height) for w, _ in g.blocks()) == g.width * g.height


def test_slope_of_plane():
    yy, xx = np.mgrid[0:20, 0:20] * 15.0
    z = 0.1 * xx  # 10 % grade
    assert np.allclose(slope_deg(z, 15.0), np.degrees(np.arctan(0.1)))


def test_homogeneous3():
    a = np.ones((5, 5), "uint8")
    a[0, 0] = 2
    h = homogeneous3(a)
    assert h.shape == (3, 3) and not h[0, 0] and h[1, 1]


def test_bilinear_exact_on_plane(tmp_path):
    p = tmp_path / "plane.tif"
    yy, xx = np.mgrid[0:10, 0:10]
    t = from_origin(1000, 2000, 1, 1)
    z = (2 * (1000 + xx + 0.5) + 3 * (2000 - yy - 0.5)).astype("float64")
    with rasterio.open(p, "w", driver="GTiff", width=10, height=10, count=1, dtype="float64",
                       crs="EPSG:6344", transform=t) as d:
        d.write(z, 1)
    with rasterio.open(p) as src:
        x, y = np.array([1003.3, 1007.9]), np.array([1994.2, 1991.6])
        assert np.allclose(bilinear(src, x, y), 2 * x + 3 * y)


def test_gcp_units_and_datum_guard(tmp_path):
    f = tmp_path / "g.csv"
    pd.DataFrame({"point_id": ["A", "B"], "x": [0, 0], "y": [0, 0], "crs": ["EPSG:6344"] * 2,
                  "height": [1000, 300], "height_units": ["usft", "m"],
                  "vertical_datum": ["NAVD88", "NAVD88"]}).to_csv(f, index=False)
    df = read_gcps(f)
    assert df.height_m.iloc[0] == pytest.approx(1000 * UNITS["usft"])
    pd.DataFrame({"point_id": ["A"], "x": [0], "y": [0], "crs": ["EPSG:6344"], "height": [1],
                  "height_units": ["m"], "vertical_datum": ["NGVD29"]}).to_csv(f, index=False)
    with pytest.raises(ValueError):
        read_gcps(f)


def test_wgs84_twin_is_utm15_on_wgs84():
    c = wgs84_twin("EPSG:6344")
    assert "UTM" in c.coordinate_operation.name and c.datum.name.startswith("World Geodetic")


def test_horizontal_shift_fayetteville_about_1m():
    """WGS 84 (G1762) vs NAD83(2011) in NW Arkansas is ~1.2 m; no grids needed."""
    from pyproj import Transformer
    chain = DatumChain(geoid="GEOID18", epoch=2023.5, t_egm=None, t_geoid=None,
                       t_frame=Transformer.from_crs("EPSG:9057", "EPSG:6319", always_xy=True))
    x, y = Transformer.from_crs("EPSG:4326", "EPSG:6344", always_xy=True).transform(-94.16, 36.06)
    dx, dy = horizontal_shift(chain, "EPSG:6344", x, y)
    assert 0.8 < float(np.hypot(dx, dy)) < 1.6


def test_locate_band_across_assets():
    from demeval.gem15 import locate_band
    item = {"id": "t", "assets": {
        "dsm": {"raster:bands": [{"name": n} for n in ["dsm", "dsm_percentile_5", "dsm_std"]]},
        "dtm": {"raster:bands": [{"name": "dtm"}]},
        "thumb": {}}}
    assert locate_band(item, "dsm") == ("dsm", 1)
    assert locate_band(item, "dsm_std") == ("dsm", 3)
    assert locate_band(item, "dtm") == ("dtm", 1)
    item["assets"]["dtm"] = {}  # no band metadata: fall back to the asset named like the band
    assert locate_band(item, "dtm") == ("dtm", 1)
    with pytest.raises(KeyError):
        locate_band(item, "nope")


def test_publish_never_copies_control_points(tmp_path, monkeypatch):
    from demeval.cli import cmd_publish
    run = tmp_path / "work" / "pilot"
    run.mkdir(parents=True)
    for f in ["REPORT.md", "fig_map_dtm.png", "stats_gcp.csv", "gcp_qc_points.csv", "ref_3dep_15m.tif"]:
        (run / f).write_text("x")
    monkeypatch.chdir(tmp_path)
    assert cmd_publish({"name": "pilot", "workdir": "work"}, with_rasters=False) == 0
    got = sorted(p.name for p in (tmp_path / "results" / "pilot").iterdir())
    assert got == ["REPORT.md", "fig_map_dtm.png", "stats_gcp.csv"]
