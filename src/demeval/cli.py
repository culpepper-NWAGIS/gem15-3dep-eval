"""Command line: `demeval check|run CONFIG`."""

from __future__ import annotations

import argparse
import json
import logging
import platform
import subprocess
import sys
import time
from pathlib import Path

from . import __version__

log = logging.getLogger("demeval")


def _versions() -> dict:
    import geopandas
    import numpy
    import pyproj
    import rasterio
    return {"python": platform.python_version(), "numpy": numpy.__version__,
            "rasterio": rasterio.__version__, "gdal": rasterio.__gdal_version__,
            "pyproj": pyproj.__version__, "proj": pyproj.proj_version_str,
            "geopandas": geopandas.__version__, "platform": platform.platform()}


def _git() -> str | None:
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], stderr=subprocess.DEVNULL,
                                       cwd=Path(__file__).parent).decode().strip()
    except Exception:
        return None


def cmd_check(cfg) -> int:
    """Pre-flight: geoid grids and every remote endpoint, without downloading data."""
    import requests

    from .datum import DatumChain, DatumGridMissing
    from .landcover import worldcover_tiles

    ok = True
    try:
        ch = DatumChain.build(cfg["datum"]["reference_geoid"], cfg["gem15"]["epoch"],
                              cfg["datum"]["proj_network"])
        off = ch.offset_egm2008_to_navd88([-94.16], [36.06])[0]
        print(f"[ok]   datum chain ready; EGM2008->NAVD88 offset at Fayetteville = {off:+.3f} m")
    except DatumGridMissing as e:
        ok = False
        print(f"[FAIL] {e}")
    gem = cfg["gem15"]["catalog_url"]
    tests = [("GEM-15 STAC catalog", gem),
             ("3DEP TNM API", cfg["threedep"]["api_url"] + "?max=1&datasets=" +
              requests.utils.quote(cfg["threedep"]["dataset"][0]
                                   if isinstance(cfg["threedep"]["dataset"], list)
                                   else cfg["threedep"]["dataset"])),
             ("ESA WorldCover tile", worldcover_tiles((-94.2, 36.05, -94.1, 36.1))[0])]
    from . import HTTP_HEADERS
    for name, url in tests:
        try:
            # same kind of request the run makes: a GET, read only the first bytes
            with requests.get(url, timeout=60, stream=True, headers=HTTP_HEADERS) as r:
                code = r.status_code
            good = code in (200, 206)
            ok &= good
            print(f"[{'ok' if good else 'FAIL'}]{'   ' if good else ' '}{name}: HTTP {code}")
            if not good:
                print(f"       URL: {url}")
            if name.startswith("GEM") and code in (401, 403):
                print("       bucket needs credentials: see README 'If GEM-15 needs a Google login'")
        except Exception as e:  # noqa: BLE001
            ok = False
            print(f"[FAIL] {name}: {e}")
    return 0 if ok else 1


REDO_FILES = {
    "aoi": ["aoi.gpkg"],
    "gem15": ["gem15_items.json", "gem15_*_navd88.tif"],
    "threedep": ["threedep_products.json", "ref_3dep_15m.tif", "ref_3dep_project_id.tif"],
    "landcover": ["landcover_worldcover2021.tif"],
    "derive": ["slope_deg.tif", "strata.tif", "diff_gem15_*.tif"],
}


def cmd_run(cfg, redo: list[str]) -> int:
    import numpy as np
    import pandas as pd
    import rasterio

    from .aoi import bbox_wgs84, build_aoi
    from .config import run_dir
    from .datum import DatumChain
    from .derive import derive
    from .evaluate import checkpoint_stats, full_raster_stats, sample_checkpoints
    from .gcp import run_gcp_qc
    from .gem15 import find_items, resample_to_grid
    from .grid import Grid, to_cog
    from .landcover import landcover_to_grid
    from . import coreg, report, screening, threedep

    t0 = time.time()
    out = run_dir(cfg)
    cache = Path(cfg["workdir"]) / "_cache"
    for step in redo:
        for pat in REDO_FILES.get(step, []):
            for f in out.glob(pat):
                f.unlink()
        if step in ("gem15", "threedep", "landcover", "derive", "aoi"):
            for f in (out / "cog").glob("*.tif"):
                f.unlink()
    meta_path = out / "run_metadata.json"
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
    meta.update({"package_version": __version__, "git_commit": _git(), "versions": _versions(),
                 "config": {k: v for k, v in cfg.items() if not k.startswith("_")},
                 "config_sha256": cfg["_config_sha256"]})

    aoi = build_aoi(cfg, out)
    g = cfg["grid"]
    grid = Grid.from_bounds(g["crs"], aoi.total_bounds, g["resolution_m"], g["block_size"])
    bbox = bbox_wgs84(aoi, 0.002)
    meta.update(grid=grid.to_dict(), aoi_area_km2=float(aoi.area.iloc[0] / 1e6), bbox_wgs84=bbox)
    log.info("Grid %s: %d x %d cells", grid.crs, grid.width, grid.height)
    bands = cfg["gem15"]["bands"]
    chain = DatumChain.build(cfg["datum"]["reference_geoid"], cfg["gem15"]["epoch"],
                             cfg["datum"]["proj_network"])
    meta["datum"] = chain.describe()

    items = find_items(cfg["gem15"]["catalog_url"], bbox, out / "gem15_items.json")
    meta["gem15_items"] = [i["id"] for i in items]
    tnm = threedep.query_tnm(cfg, bbox, out / "threedep_products.json")
    meta["threedep_projects"] = list(dict.fromkeys(i["project"] for i in tnm))
    meta["threedep_tiles"] = [{k: i.get(k) for k in ("title", "dataset", "project", "downloadURL",
                                                     "publicationDate", "lastUpdated", "metaUrl",
                                                     "sourceId")} for i in tnm]

    layers = {}
    gem = resample_to_grid(cfg, grid, items, chain, out)
    layers.update({f"gem_{b}": p for b, p in gem.items()})
    tiles = threedep.fetch(tnm, cache / "3dep_1m", cfg["threedep"]["download"])
    layers["ref"], layers["ref_project"] = threedep.aggregate_to_grid(cfg, grid, tnm, tiles, out)

    with rasterio.open(layers["ref_project"]) as src_pid:
        pid = src_pid.read(1)
    counts = np.bincount(pid[pid != 255].ravel(), minlength=len(meta["threedep_projects"]))
    total = int(counts.sum()) or 1
    meta["threedep_usage"] = [{"project": p, "cells": int(c), "percent": round(100 * c / total, 2)}
                              for p, c in zip(meta["threedep_projects"], counts)]
    layers["landcover"] = landcover_to_grid(grid, bbox, out)
    layers.update(derive(cfg, grid, aoi, layers["ref"], layers["landcover"], gem, out))

    full_df, acc = full_raster_stats(cfg, grid, layers, bands)
    full_df.to_csv(out / "stats_full_raster.csv", index=False)
    cps = sample_checkpoints(cfg, grid, layers, bands)
    band = "dtm" if "dtm" in bands else bands[0]
    cps = screening.flag(cps, band, float(cfg["flags"]["k_nmad"]))
    cps.to_file(out / "checkpoints.gpkg", driver="GPKG")
    pd.DataFrame(cps.drop(columns="geometry")).to_csv(out / "checkpoints.csv", index=False)
    cps[cps[f"flag_{band}"]].to_file(out / "checkpoints_flagged.gpkg", driver="GPKG")
    review = screening.write_review_file(cps, band, out)
    exclude, basis = screening.decisions(cps, band, review)
    cp_df = checkpoint_stats(cfg, cps, bands)
    cp_df.to_csv(out / "stats_checkpoints.csv", index=False)
    scr_df = screening.screened_stats(cfg, cps, band, exclude)
    scr_df.to_csv(out / "stats_checkpoints_screened.csv", index=False)
    log.info("Change flags: %d of %d checkpoints flagged (%s)", int(cps[f"flag_{band}"].sum()),
             len(cps), basis)
    co = coreg.coregister(cfg, grid, layers, band)
    (out / "coregistration.json").write_text(json.dumps(co, indent=1))
    if co.get("ok"):
        log.info("Co-registration: GEM-15 %s offset %.2f m east, %.2f m north (+/- %.2f, %.2f)",
                 band, co["shift_east_m"], co["shift_north_m"], co["se_east_m"], co["se_north_m"])

    gcp_sum = None
    res = run_gcp_qc(cfg, grid.crs, layers, bands, tiles, out)
    if res:
        gcp_pts, gcp_sum = res
        gcp_pts.to_csv(out / "gcp_qc_points.csv", index=False)
        gcp_sum.to_csv(out / "stats_gcp.csv", index=False)

    figs = {"histograms": report.fig_histograms(acc, bands, out / "fig_error_histograms.png"),
            "slope": report.fig_slope(full_df, bands, out / "fig_rmse_by_slope.png")}
    for b in bands:
        figs[f"map_{b}"] = report.fig_map(layers["ref"], layers[f"diff_{b}"], b, out / f"fig_map_{b}.png")

    cog = out / "cog"
    cog.mkdir(exist_ok=True)
    for key in ["ref", "landcover", "slope"] + [f"gem_{b}" for b in bands] + [f"diff_{b}" for b in bands]:
        dst = cog / Path(layers[key]).name
        if not dst.exists():
            to_cog(layers[key], dst)
    meta["runtime_s"] = round(time.time() - t0, 1)
    meta_path.write_text(json.dumps(meta, indent=1, default=str))
    report.write_report(cfg, meta, full_df, cp_df, gcp_sum, figs, out / "REPORT.md",
                        screened=scr_df, screen_basis=basis, coreg=co, band=band,
                        n_flagged=int(cps[f"flag_{band}"].sum()))
    log.info("Done in %.0f s -> %s", time.time() - t0, out)
    return 0


def cmd_opus(inputs: list[str], out: str, config: str | None) -> int:
    from .opus import opus_to_gcp

    gcp = opus_to_gcp(inputs)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    gcp.to_csv(out, index=False)
    print(f"{len(gcp)} OPUS point(s) -> {out}")
    print(gcp[["point_id", "y", "x", "height", "v_acc_m", "geoid_model", "survey_date"]]
          .rename(columns={"y": "lat", "x": "lon", "height": "navd88_m"}).to_string(index=False))
    if config:
        from .config import load_config
        cfg = load_config(config)
        if cfg["aoi"]["type"] == "bbox":
            w, s_, e, n = cfg["aoi"]["bbox"]
            outside = gcp[~gcp.x.between(w, e) | ~gcp.y.between(s_, n)]
            if len(outside):
                print(f"\nWARNING: {len(outside)} point(s) fall outside {config} bbox: "
                      f"{', '.join(outside.point_id)}")
    return 0


# Shareable outputs copied by `demeval publish`. Per-point control results (gcp_qc_points.csv)
# are never copied; stats_gcp.csv holds only summary statistics.
PUBLISH = ["REPORT.md", "fig_*.png", "stats_full_raster.csv", "stats_checkpoints.csv",
           "stats_checkpoints_screened.csv", "stats_gcp.csv", "checkpoints.csv",
           "checkpoints.gpkg", "checkpoints_review.csv", "coregistration.json",
           "run_metadata.json", "aoi.gpkg"]
NEVER = ["gcp_qc_points.csv"]


def cmd_publish(cfg, with_rasters: bool) -> int:
    import shutil

    from .config import run_dir
    src = run_dir(cfg)
    dst = Path("results") / cfg["name"]
    dst.mkdir(parents=True, exist_ok=True)
    copied = []
    for pat in PUBLISH + (["cog/*.tif"] if with_rasters else []):
        for f in sorted(src.glob(pat)):
            if f.name in NEVER:
                continue
            target = dst / f.relative_to(src)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, target)
            copied.append(target)
    big = [f for f in copied if f.stat().st_size > 50e6]
    print(f"Copied {len(copied)} file(s) to {dst}/ (control-point coordinates excluded)")
    for f in big:
        print(f"  note: {f} is {f.stat().st_size / 1e6:.0f} MB; GitHub rejects files over 100 MB")
    return 0


def cmd_overture(cfg, release: str | None) -> int:
    from .config import run_dir
    from .overture import extract_overture
    meta = json.loads((run_dir(cfg) / "run_metadata.json").read_text())
    s = cfg["site"]
    out = Path(s["out_dir"]) / cfg["name"] / "tiles"
    done = extract_overture(meta["bbox_wgs84"], out, release or s["overture_release"],
                            max_zoom=int(s["overture_max_zoom"]))
    for theme, (path, n, mb) in done.items():
        print(f"  {theme:15s} {n:5d} tiles  {mb:6.1f} MB  -> {path}")
    print("Basemap: (c) OpenStreetMap contributors, Overture Maps Foundation")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="demeval", description="GEM-15 vs 3DEP accuracy evaluation")
    sub = p.add_subparsers(dest="command", required=True)
    pc = sub.add_parser("check", help="check geoid grids and data endpoints")
    pc.add_argument("config")
    pr = sub.add_parser("run", help="run the evaluation")
    pr.add_argument("config")
    pr.add_argument("--redo", nargs="*", default=[], choices=list(REDO_FILES),
                    help="delete these steps' cached outputs and recompute them (list later "
                         "dependent steps too, e.g. --redo threedep derive)")
    ps = sub.add_parser("site", help="write docs/<name>/index.html (map) and report.html (no map)")
    ps.add_argument("config")
    pv = sub.add_parser("overture", help="extract Overture basemap tiles for the study area page")
    pv.add_argument("config")
    pv.add_argument("--release", help="Overture release, e.g. 2026-11-18.0 (default from config)")
    pp = sub.add_parser("publish", help="copy shareable results into results/<name>/ for GitHub")
    pp.add_argument("config")
    pp.add_argument("--with-rasters", action="store_true",
                    help="also copy the Cloud-Optimized GeoTIFFs (large; better on Zenodo)")
    po = sub.add_parser("opus2gcp", help="convert NGS OPUS reports (PDF/TXT) to a GCP CSV")
    po.add_argument("inputs", nargs="+", help="PDF or text files, or folders of them")
    po.add_argument("-o", "--out", required=True, help="output CSV, e.g. data/gcp/local_control.csv")
    po.add_argument("--config", help="warn if points fall outside this config's bbox")
    for sp in (pc, pr, pp, po, ps, pv):
        sp.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    if a.command == "opus2gcp":
        return cmd_opus(a.inputs, a.out, a.config)
    from .config import load_config
    cfg = load_config(a.config)
    if a.command == "check":
        return cmd_check(cfg)
    if a.command == "publish":
        return cmd_publish(cfg, a.with_rasters)
    if a.command == "site":
        from .site import write_site
        out = write_site(cfg)
        print(f"Wrote {out}/index.html (with map) and {out}/report.html (no map)")
        return 0
    if a.command == "overture":
        return cmd_overture(cfg, a.release)
    return cmd_run(cfg, a.redo)


if __name__ == "__main__":
    sys.exit(main())
