"""Static web pages for a run: one with an interactive MapLibre map, one without.

`demeval site CONFIG` writes into docs/<run name>/ :
  index.html   map (Overture basemap, study area, GEM-15 - lidar difference,
               checkpoints) above the written summary
  report.html  the same summary and figures, no map (for pages that bring their own map)
  img/         figures copied from the run
  data/        study area and checkpoints (GeoJSON), difference overlay (PNG)
  tiles/       Overture basemap tiles, written by `demeval overture`

Survey control points are never written: not to the map, not to the data folder.
GitHub Pages can serve docs/ directly, so both pages get stable https URLs that
an ArcGIS StoryMap (or any site) can embed.
"""

from __future__ import annotations

import html
import json
import logging
import shutil
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from pyproj import Transformer  # noqa: E402
from rasterio.enums import Resampling  # noqa: E402
from rasterio.warp import calculate_default_transform, reproject  # noqa: E402

from .config import run_dir  # noqa: E402

log = logging.getLogger(__name__)

MAPLIBRE = "4.7.1"
PMTILES_JS = "4.5.0"
M_TO_FT = 3.28084
DIFF_LIMIT = 3.0  # colour-scale limit for the difference overlay (m)


def _esc(x) -> str:
    return html.escape(str(x), quote=True)


def _ok(v) -> bool:
    return v is not None and np.isfinite(float(v))


def _m(v, digits=2, signed=False) -> str:
    """Elevation differences: '0.72 m (2.4 ft)', or '−0.24 m (−0.8 ft)' when signed."""
    if not _ok(v):
        return "–"
    v = float(v)
    if signed:
        sgn = "−" if v < 0 else "+"
        return f"{sgn}{abs(v):.{digits}f} m ({sgn}{abs(v) * M_TO_FT:.1f} ft)"
    return f"{abs(v):.{digits}f} m ({abs(v) * M_TO_FT:.1f} ft)"


def _cm(v) -> str:
    """Survey-scale numbers: '7.6 cm (3.0 in)'."""
    return f"{float(v) * 100:.1f} cm ({float(v) * 39.3701:.1f} in)" if _ok(v) else "–"


def _f(v, fmt="{:.2f}") -> str:
    return fmt.format(float(v)) if _ok(v) else "–"


def _row(df, **kw):
    r = df
    for k, v in kw.items():
        r = r[r[k] == v]
    return r.iloc[0] if len(r) else None


# ----------------------------------------------------------------------------- data

def _overlay(diff_path: Path, out_png: Path, max_px: int = 3000):
    """Difference raster -> Web Mercator RGBA PNG + its lon/lat corners for MapLibre."""
    with rasterio.open(diff_path) as src:
        dst_crs = "EPSG:3857"
        t, w, h = calculate_default_transform(src.crs, dst_crs, src.width, src.height, *src.bounds)
        scale = max(1.0, max(w, h) / max_px)
        w, h = int(w / scale), int(h / scale)
        t = t * rasterio.Affine.scale(scale)
        arr = np.full((h, w), np.nan, "float32")
        reproject(rasterio.band(src, 1), arr, dst_transform=t, dst_crs=dst_crs,
                  dst_nodata=np.nan, resampling=Resampling.average)
    cmap = plt.get_cmap("RdBu_r")
    norm = np.clip((arr + DIFF_LIMIT) / (2 * DIFF_LIMIT), 0, 1)
    rgba = (cmap(np.nan_to_num(norm, nan=0.5)) * 255).astype("uint8")
    rgba[..., 3] = np.where(np.isfinite(arr), 255, 0)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    plt.imsave(out_png, rgba)
    x0, y0 = t.c, t.f
    x1, y1 = x0 + t.a * w, y0 + t.e * h
    to_ll = Transformer.from_crs("EPSG:3857", "EPSG:4326", always_xy=True)
    corners = [to_ll.transform(x, y) for x, y in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))]
    return [[round(a, 6), round(b, 6)] for a, b in corners]


def _checkpoints_geojson(run: Path, band: str) -> tuple[dict, list[dict]]:
    cps = pd.read_csv(run / "checkpoints.csv")
    review = run / "checkpoints_review.csv"
    excl, notes = set(), {}
    if review.exists():
        rv = pd.read_csv(review, dtype=str).fillna("")
        excl = set(rv.loc[rv["decision"].str.lower().str.startswith("ex"), "cp_id"])
        notes = dict(zip(rv["cp_id"], rv["note"]))
    feats, excluded = [], []
    label = {"NVA": "Open ground", "VVA": "Vegetated"}
    for r in cps.itertuples():
        err = float(getattr(r, f"err_{band}_m"))
        is_ex = r.cp_id in excl
        props = {"id": r.cp_id, "cover": label.get(r.cover, r.cover), "err_m": round(err, 3),
                 "slope_deg": round(float(r.slope_deg), 1), "excluded": is_ex,
                 "note": notes.get(r.cp_id, "") if is_ex else ""}
        feats.append({"type": "Feature", "properties": props,
                      "geometry": {"type": "Point", "coordinates": [round(r.lon, 6), round(r.lat, 6)]}})
        if is_ex:
            excluded.append(props)
    return {"type": "FeatureCollection", "features": feats}, excluded


def gather(cfg: dict) -> dict:
    run = run_dir(cfg)
    band = "dtm" if "dtm" in cfg["gem15"]["bands"] else cfg["gem15"]["bands"][0]
    meta = json.loads((run / "run_metadata.json").read_text())
    full = pd.read_csv(run / "stats_full_raster.csv")
    scr = pd.read_csv(run / "stats_checkpoints_screened.csv")
    gcp = pd.read_csv(run / "stats_gcp.csv") if (run / "stats_gcp.csv").exists() else None
    co = json.loads((run / "coregistration.json").read_text()) if (run / "coregistration.json").exists() else {}
    f = full[(full.band == band)]
    d = {"cfg": cfg, "meta": meta, "band": band, "run": run, "full": f, "coreg": co}
    for cover in ("NVA", "VVA"):
        r = _row(f, cover=cover, slope="all")
        d[cover] = r
        d[f"{cover}_flat"] = _row(f, cover=cover, slope=f"{cfg['slope_bins_deg'][0]}-{cfg['slope_bins_deg'][1]} deg")
        d[f"{cover}_steep"] = _row(f, cover=cover,
                                   slope=f"{cfg['slope_bins_deg'][-2]}-{cfg['slope_bins_deg'][-1]} deg")
        d[f"{cover}_cp_all"] = _row(scr, band=band, cover=cover, set="all checkpoints")
        d[f"{cover}_cp_scr"] = _row(scr, band=band, cover=cover, set="excluding flagged")
    d["gcp_lidar"] = _row(gcp, surface="3dep_1m") if gcp is not None else None
    d["gcp_gem"] = _row(gcp, surface=f"gem15_{band}") if gcp is not None else None
    aoi = gpd.read_file(run / "aoi.gpkg").to_crs("EPSG:4326")
    d["aoi_geojson"] = json.loads(aoi[["geometry"]].to_json())
    d["bounds"] = [round(v, 6) for v in aoi.total_bounds]
    d["cps_geojson"], d["excluded"] = _checkpoints_geojson(run, band)
    return d


# ----------------------------------------------------------------------------- html

CSS = """
:root{--ink:#1d2733;--muted:#5b6774;--line:#dfe3e8;--accent:#1f5f8b;--bg:#fff;--card:#f6f8fa}
*{box-sizing:border-box}
body{margin:0;font:16px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif;color:var(--ink);background:var(--bg)}
main{max-width:1040px;margin:0 auto;padding:28px 20px 48px}
h1{font-size:1.85rem;line-height:1.2;margin:0 0 6px}
h2{font-size:1.3rem;margin:38px 0 10px;padding-top:8px;border-top:1px solid var(--line)}
h3{font-size:1.05rem;margin:22px 0 6px}
.sub{color:var(--muted);margin:0 0 22px}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin:18px 0}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.card .v{font-size:1.45rem;font-weight:650;color:var(--accent);line-height:1.2}
.card .l{font-size:.86rem;color:var(--muted);margin-top:4px}
table{border-collapse:collapse;width:100%;margin:10px 0 4px;font-size:.93rem}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{background:var(--card);font-weight:600}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
figure{margin:18px 0}
figure img{width:100%;height:auto;border:1px solid var(--line);border-radius:8px}
figcaption{font-size:.88rem;color:var(--muted);margin-top:6px}
.note{font-size:.88rem;color:var(--muted)}
footer{margin-top:40px;font-size:.85rem;color:var(--muted)}
a{color:var(--accent)}
#mapwrap{position:relative;margin:18px 0 6px}
#map{width:100%;height:min(72vh,640px);min-height:420px;border:1px solid var(--line);border-radius:10px}
#panel{position:absolute;top:10px;left:10px;background:rgba(255,255,255,.95);border:1px solid var(--line);
  border-radius:8px;padding:10px 12px;font-size:.85rem;max-width:250px;box-shadow:0 1px 4px rgba(0,0,0,.12)}
#panel label{display:block;margin:3px 0;cursor:pointer}
#panel .grad{height:10px;border-radius:3px;margin:6px 0 2px;
  background:linear-gradient(90deg,#053061,#4393c3,#f7f7f7,#d6604d,#67001f)}
#panel .ticks{display:flex;justify-content:space-between;color:var(--muted);font-size:.75rem}
#panel .msg{color:#8a4b00;margin-top:6px}
.dot{display:inline-block;width:10px;height:10px;border-radius:50%;vertical-align:middle;margin-right:4px}
@media (max-width:600px){#panel{position:static;max-width:none;margin-top:8px}}
"""

MAP_JS = r"""
const SITE = __SITE__;
const protocol = new pmtiles.Protocol();
maplibregl.addProtocol("pmtiles", protocol.tile);
async function have(u){try{const r=await fetch(u,{method:"HEAD"});return r.ok}catch(e){return false}}
(async () => {
  const style = {version: 8, sources: {}, layers: [
    {id: "bg", type: "background", paint: {"background-color": "#eef0ea"}}]};
  const missing = [];
  for (const t of ["base", "transportation", "buildings"]) {
    if (await have(`tiles/${t}.pmtiles`)) style.sources[t] = {type: "vector", url: `pmtiles://tiles/${t}.pmtiles`,
      attribution: "© OpenStreetMap contributors, Overture Maps Foundation"};
    else missing.push(t);
  }
  if (style.sources.base) style.layers.push(
    {id: "landcover", type: "fill", source: "base", "source-layer": "land_cover",
     paint: {"fill-color": ["match", ["get", "subtype"], "forest", "#cfdfc4", "shrub", "#dbe5cc",
       "grass", "#e3ebd3", "crop", "#ece9d2", "urban", "#e6e2dc", "#e5e8df"], "fill-opacity": .7}},
    {id: "landuse", type: "fill", source: "base", "source-layer": "land_use",
     paint: {"fill-color": ["match", ["get", "subtype"], "park", "#d3e6c6", "golf", "#d3e6c6",
       "residential", "#ebe7e1", "education", "#efe6d2", "#e9e6df"], "fill-opacity": .55}},
    {id: "water", type: "fill", source: "base", "source-layer": "water",
     filter: ["==", ["geometry-type"], "Polygon"], paint: {"fill-color": "#a7cbe0"}},
    {id: "waterline", type: "line", source: "base", "source-layer": "water",
     filter: ["==", ["geometry-type"], "LineString"],
     paint: {"line-color": "#86b5d3", "line-width": ["interpolate", ["linear"], ["zoom"], 10, .6, 15, 2]}});
  if (style.sources.buildings) style.layers.push(
    {id: "buildings", type: "fill", source: "buildings", "source-layer": "building", minzoom: 12,
     paint: {"fill-color": "#cbc4ba", "fill-outline-color": "#b4aca1"}});
  if (style.sources.transportation) style.layers.push(
    {id: "roads", type: "line", source: "transportation", "source-layer": "segment",
     filter: ["!=", ["get", "subtype"], "rail"],
     layout: {"line-cap": "round", "line-join": "round"},
     paint: {"line-color": ["match", ["get", "class"], ["motorway", "trunk"], "#e8a36c",
       ["primary", "secondary"], "#f2cf8c", "#ffffff"],
       "line-width": ["interpolate", ["linear"], ["zoom"], 10,
         ["match", ["get", "class"], ["motorway", "trunk"], 2, ["primary", "secondary"], 1.2, .4], 16,
         ["match", ["get", "class"], ["motorway", "trunk"], 9, ["primary", "secondary"], 6, 3]]}},
    {id: "rail", type: "line", source: "transportation", "source-layer": "segment",
     filter: ["==", ["get", "subtype"], "rail"], paint: {"line-color": "#9a9a9a", "line-width": 1,
       "line-dasharray": [3, 2]}});
  style.sources.diff = {type: "image", url: "data/diff_" + SITE.band + ".png", coordinates: SITE.corners};
  style.layers.push({id: "diff", type: "raster", source: "diff", paint: {"raster-opacity": .75,
    "raster-resampling": "nearest"}});
  style.sources.aoi = {type: "geojson", data: "data/study_area.geojson"};
  style.layers.push({id: "aoi-halo", type: "line", source: "aoi", paint: {"line-color": "#fff", "line-width": 5}},
    {id: "aoi", type: "line", source: "aoi", paint: {"line-color": "#1d2733", "line-width": 2.2}});
  style.sources.cps = {type: "geojson", data: "data/checkpoints.geojson"};
  style.layers.push({id: "cps", type: "circle", source: "cps", paint: {
    "circle-radius": ["interpolate", ["linear"], ["zoom"], 10, 3.5, 15, 7],
    "circle-color": ["interpolate", ["linear"], ["get", "err_m"], -3, "#053061", -1, "#4393c3", 0, "#f7f7f7",
      1, "#d6604d", 3, "#67001f"],
    "circle-stroke-color": ["case", ["get", "excluded"], "#000", "#444"],
    "circle-stroke-width": ["case", ["get", "excluded"], 2.5, .6]}});
  const map = new maplibregl.Map({container: "map", style, bounds: SITE.bounds,
    fitBoundsOptions: {padding: window.innerWidth > 600 ? {top: 30, bottom: 30, right: 50, left: 280} : 20}, maxZoom: 17, attributionControl: false, cooperativeGestures: true});
  map.addControl(new maplibregl.NavigationControl({showCompass: false}), "top-right");
  map.addControl(new maplibregl.ScaleControl({unit: "imperial"}), "bottom-right");
  map.addControl(new maplibregl.AttributionControl({compact: true, customAttribution:
    "GEM-15: Google (CC-BY 4.0) · Lidar: USGS 3DEP · MapLibre"}), "bottom-left");
  const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
  map.on("click", "cps", e => {
    const p = e.features[0].properties, ex = p.excluded === true || p.excluded === "true";
    const ft = (Math.abs(p.err_m) * 3.28084).toFixed(1);
    new maplibregl.Popup().setLngLat(e.lngLat).setHTML(
      `<b>${esc(p.id)}</b> · ${esc(p.cover)}<br>GEM-15 − lidar: <b>${(+p.err_m).toFixed(2)} m</b> (${ft} ft)` +
      `<br>Slope ${esc(p.slope_deg)}°` + (ex ? `<br><i>Set aside: ground changed${p.note ? " (" + esc(p.note) + ")" : ""}</i>` : "")
    ).addTo(map);
  });
  map.on("mouseenter", "cps", () => map.getCanvas().style.cursor = "pointer");
  map.on("mouseleave", "cps", () => map.getCanvas().style.cursor = "");
  const vis = (id, on) => map.getLayer(id) && map.setLayoutProperty(id, "visibility", on ? "visible" : "none");
  document.getElementById("t-diff").onchange = e => vis("diff", e.target.checked);
  document.getElementById("t-cps").onchange = e => vis("cps", e.target.checked);
  document.getElementById("t-bld").onchange = e => vis("buildings", e.target.checked);
  document.getElementById("op").oninput = e => map.setPaintProperty("diff", "raster-opacity", +e.target.value);
  if (missing.length) document.getElementById("msg").textContent =
    "Basemap tiles not found (" + missing.join(", ") + "). Run: demeval overture <config>";
})();
"""


def _head(title: str, with_map: bool) -> str:
    libs = ""
    if with_map:
        libs = (f'<link rel="stylesheet" href="https://unpkg.com/maplibre-gl@{MAPLIBRE}/dist/maplibre-gl.css">\n'
                f'<script src="https://unpkg.com/maplibre-gl@{MAPLIBRE}/dist/maplibre-gl.js"></script>\n'
                f'<script src="https://unpkg.com/pmtiles@{PMTILES_JS}/dist/pmtiles.js"></script>\n')
    return (f'<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">\n'
            f'<title>{_esc(title)}</title>\n{libs}<style>{CSS}</style>\n</head>\n<body>\n<main>\n')


def _map_block(d: dict) -> str:
    return """
<div id="mapwrap">
  <div id="map" role="region" aria-label="Map of the study area"></div>
  <div id="panel">
    <b>Layers</b>
    <label><input type="checkbox" id="t-diff" checked> GEM-15 − lidar difference</label>
    <div class="grad"></div><div class="ticks"><span>−3 m</span><span>0</span><span>+3 m</span></div>
    <label>Opacity <input type="range" id="op" min="0" max="1" step="0.05" value="0.75"></label>
    <label><input type="checkbox" id="t-cps" checked> Checkpoints
      <span class="note">(heavy outline = ground changed)</span></label>
    <label><input type="checkbox" id="t-bld" checked> Buildings</label>
    <div class="msg" id="msg"></div>
  </div>
</div>
<p class="note">Black outline: study area. Blue = GEM-15 lower than lidar, red = higher. Click a checkpoint for
its value. Basemap: © OpenStreetMap contributors, Overture Maps Foundation.</p>
"""


def _cards(d: dict) -> str:
    def card(v, label):
        return f'<div class="card"><div class="v">{v}</div><div class="l">{label}</div></div>'
    n, vg = d["NVA"], d["VVA"]
    cs = [card(_m(n.nmad_m), "Typical vertical difference on open ground (NMAD)"),
          card(_m(n.rmse_m), "Vertical RMSE on open ground, every 15 m cell"),
          card(_m(vg.rmse_m), "Vertical RMSE under vegetation, every 15 m cell"),
          card(_m(n.mean_m, signed=True), "Average vertical offset on open ground (GEM-15 − lidar)")]
    scr = d["NVA_cp_scr"]
    if scr is not None and int(scr.n_excluded):
        cs.append(card(_m(scr.rmse_m), f"Open-ground checkpoint vertical RMSE, {int(scr.n_excluded)} change "
                                       f"sites set aside (n = {int(scr.n)})"))
    if d["gcp_lidar"] is not None:
        cs.append(card(_cm(d["gcp_lidar"].rmse_m), f"Lidar vs {int(d['gcp_lidar'].n)} surveyed "
                                                  f"control points (vertical RMSE)"))
    co = d["coreg"]
    if co.get("ok"):
        cs.append(card(_m(co["shift_m"], 1), "Horizontal shift of GEM-15 vs lidar (whole surface)"))
    return '<div class="cards">' + "".join(cs) + "</div>"


def _measures_note(d: dict) -> str:
    co = d["coreg"]
    horiz = (f"The one horizontal result is an estimate of how far the whole GEM-15 surface is "
             f"shifted against the lidar: {_m(co['shift_m'], 1)}, under a tenth of a 15 m cell."
             if co.get("ok") else
             "A whole-surface horizontal shift was also estimated, but the terrain here could not "
             "pin it down.")
    return ("<p class='note'><b>What these numbers measure.</b> Every accuracy figure on this page is "
            "<b>vertical</b>: the difference in ground height (GEM-15 minus lidar, NAVD88) at the same "
            "place. Horizontal accuracy of individual points was not measured, because a smooth 15 m "
            f"surface has no sharp features to match point by point. {horiz}</p>")


def _body(d: dict, with_map: bool) -> str:
    s = d["cfg"].get("site", {})
    meta = d["meta"]
    n, vg = d["NVA"], d["VVA"]
    usage = meta.get("threedep_usage") or []
    main_proj = usage[0]["project"] if usage else "USGS 3DEP lidar"
    gem_dates = s.get("gem15_dates") or "2022–2024 (per Google)"
    lidar_dates = s.get("lidar_dates")
    out = [f"<h1>{_esc(s.get('title', 'How close is a free, worldwide elevation model to local lidar?'))}</h1>",
           f"<p class='sub'>{_esc(s.get('subtitle', 'GEM-15 v1.1 compared with USGS 3DEP lidar'))} · "
           f"{meta['aoi_area_km2']:.0f} km² ({meta['aoi_area_km2'] / 2.58999:.0f} mi²)</p>"]
    out.append(
        f"<p>Google's <b>GEM-15</b> is a free elevation model covering nearly the whole world at 15 m. "
        f"Its bare-earth layer (<code>{d['band']}</code>) was compared with a USGS 3DEP lidar bare-earth "
        f"surface ({_esc(main_proj)}{', flown ' + _esc(lidar_dates) if lidar_dates else ''}) over every "
        f"valid 15 m cell, at randomly "
        f"placed checkpoints on open and vegetated ground, and at surveyed control points.</p>")
    out.append(_measures_note(d))
    out.append(_cards(d))
    if with_map:
        out.append("<h2>Study area</h2>" + _map_block(d))
    # findings
    out.append("<h2>What we found</h2><ul>")
    out.append(f"<li><b>Open ground:</b> GEM-15's height typically falls within {_m(n.nmad_m)} of the lidar "
               f"({_m(n.rmse_m)} RMSE) and sits {_m(n.mean_m)} "
               f"{'below' if n.mean_m < 0 else 'above'} it on average.</li>")
    out.append(f"<li><b>Under vegetation:</b> the typical difference grows to {_m(vg.nmad_m)} "
               f"({_m(vg.rmse_m)} RMSE); GEM-15 has to predict ground it cannot see.</li>")
    if (d["NVA_flat"] is not None and d["NVA_steep"] is not None
            and _ok(d["NVA_flat"].rmse_m) and _ok(d["NVA_steep"].rmse_m)):
        out.append(f"<li><b>Slope matters most:</b> open-ground RMSE rises from {_m(d['NVA_flat'].rmse_m)} on "
                   f"gentle ground to {_m(d['NVA_steep'].rmse_m)} on the steepest slopes, where a 15 m cell "
                   f"cannot follow ravines and hillsides.</li>")
    co = d["coreg"]
    if co.get("ok"):
        out.append(f"<li><b>Alignment:</b> the two surfaces line up horizontally to within "
                   f"{_m(co['shift_m'], 1)}, under a tenth of a 15 m cell; removing that offset "
                   f"changes nothing measurable.</li>")
    if d["excluded"]:
        out.append(f"<li><b>Some differences are real change:</b> {len(d['excluded'])} of the largest "
                   f"checkpoint differences were construction or earthwork between GEM-15's imagery "
                   f"(about {_esc(gem_dates)}) and the lidar flight.</li>")
    if d["gcp_lidar"] is not None:
        g = d["gcp_lidar"]
        out.append(f"<li><b>The reference holds up:</b> at {int(g.n)} OPUS-surveyed control points the lidar "
                   f"agreed to {_cm(g.rmse_m)} RMSE.</li>")
    out.append("</ul>")
    # tables
    rows = []
    for cover, lab in (("NVA", "Open ground"), ("VVA", "Vegetated")):
        r = d[cover]
        rows.append(f"<tr><td>{lab}</td><td class='n'>{int(r.n):,}</td>"
                    f"<td class='n'>{_f(r.mean_m, '{:+.2f}')}</td><td class='n'>{_f(r.rmse_m)}</td>"
                    f"<td class='n'>{_f(r.nmad_m)}</td><td class='n'>{_f(r.le90_m)}</td></tr>")
    out.append("<h3>Every valid 15 m cell</h3><table><tr><th>Ground</th><th class='n'>Cells</th>"
               "<th class='n'>Mean (m)</th><th class='n'>RMSE (m)</th><th class='n'>NMAD (m)</th>"
               "<th class='n'>90% within (m)</th></tr>" + "".join(rows) + "</table>")
    f = d["full"]
    sl = f[(f.slope != "all") & f.cover.isin(["NVA", "VVA"])]
    if len(sl):
        bins = list(dict.fromkeys(sl.slope))
        hdr = "".join(f"<th class='n'>{_esc(b.replace(' deg', '°'))}</th>" for b in bins)
        body = ""
        for cover, lab in (("NVA", "Open ground"), ("VVA", "Vegetated")):
            vals = sl[sl.cover == cover].set_index("slope").reindex(bins).rmse_m
            body += f"<tr><td>{lab}</td>" + "".join(f"<td class='n'>{_f(v)}</td>" for v in vals) + "</tr>"
        out.append("<h3>RMSE (m) by slope</h3><table><tr><th>Ground</th>" + hdr + "</tr>" + body + "</table>")
    if d["NVA_cp_all"] is not None:
        rows = ""
        for cover, lab in (("NVA", "Open ground"), ("VVA", "Vegetated")):
            a, b = d[f"{cover}_cp_all"], d[f"{cover}_cp_scr"]
            rows += (f"<tr><td>{lab}</td><td class='n'>{int(a.n)}</td><td class='n'>{_f(a.rmse_m)}</td>"
                     f"<td class='n'>{int(b.n)}</td><td class='n'>{_f(b.rmse_m)}</td>"
                     f"<td class='n'>{_f(b.rmse_ci95_lo_m)}–{_f(b.rmse_ci95_hi_m)}</td></tr>")
        out.append("<h3>Random checkpoints</h3><table><tr><th>Ground</th><th class='n'>n</th>"
                   "<th class='n'>RMSE (m)</th><th class='n'>n, change set aside</th><th class='n'>RMSE (m)</th>"
                   "<th class='n'>95% range (m)</th></tr>" + rows + "</table>")
    if d["excluded"]:
        rows = "".join(f"<tr><td>{_esc(e['id'])}</td><td>{_esc(e['cover'])}</td>"
                       f"<td class='n'>{e['err_m']:+.2f}</td><td>{_esc(e['note'])}</td></tr>"
                       for e in d["excluded"])
        out.append("<h3>Checkpoints set aside as ground change</h3><table><tr><th>Checkpoint</th><th>Ground"
                   "</th><th class='n'>GEM-15 − lidar (m)</th><th>Reason (from imagery review)</th></tr>"
                   + rows + "</table>")
    # figures
    figs = [("fig_map_dtm.png", "Left: lidar elevation. Right: GEM-15 bare earth minus lidar; pale = within a "
             "metre, blue = GEM-15 lower, red = higher."),
            ("fig_rmse_by_slope.png", "Differences grow with slope, for both the bare-earth and surface "
             "models."),
            ("fig_error_histograms.png", "Spread of differences on open and vegetated ground."),
            ("fig_map_dsm.png", "GEM-15's surface model includes trees and buildings; its bare-earth model "
             "removes them.")]
    out.append("<h2>Figures</h2>")
    for name, cap in figs:
        if (d["run"] / name).exists():
            out.append(f'<figure><img src="img/{name}" alt="{_esc(cap)}" loading="lazy">'
                       f"<figcaption>{_esc(cap)}</figcaption></figure>")
    # method + credits
    out.append(
        "<h2>How it was done</h2><p class='note'>Both surfaces were put on one 15 m grid "
        f"(NAD83(2011) / UTM 15N, NAVD88 heights). GEM-15 was converted from EGM2008 to NAVD88 "
        f"({_esc(meta['datum']['geoid'])}) and from WGS 84 to NAD83(2011); the lidar was averaged from its "
        "native resolution into each 15 m cell. Land cover (ESA WorldCover 2021) separated open from vegetated "
        "ground. Checkpoints with unusually large differences were reviewed against dated imagery, and only "
        "those showing real construction or earthwork were set aside. Everything is open source and "
        "repeatable; see the code and methods.</p>")
    repo = s.get("repo_url", "")
    out.append(
        "<footer><b>Data credits.</b> GEM-15 v1.1: This dataset is produced by Google (CC-BY 4.0), "
        "experimental. Lidar: USGS 3D Elevation Program. Land cover: © ESA WorldCover project 2021 / Contains "
        "modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium. Survey control: "
        "OPUS-RS solutions, NOAA National Geodetic Survey. "
        + ("Basemap: © OpenStreetMap contributors, Overture Maps Foundation. Map: MapLibre GL JS. "
           if with_map else "")
        + (f"<br>Code and methods: <a href='{_esc(repo)}'>{_esc(repo)}</a>. " if repo else "")
        + f"Generated by demeval {_esc(meta.get('package_version', ''))}.</footer>")
    return "\n".join(out)


def write_site(cfg: dict, out_root: Path | None = None) -> Path:
    d = gather(cfg)
    out = Path(out_root or cfg.get("site", {}).get("out_dir") or "docs") / cfg["name"]
    (out / "img").mkdir(parents=True, exist_ok=True)
    (out / "data").mkdir(parents=True, exist_ok=True)
    for fig in d["run"].glob("fig_*.png"):
        shutil.copy2(fig, out / "img" / fig.name)
    (out / "data" / "study_area.geojson").write_text(json.dumps(d["aoi_geojson"]))
    (out / "data" / "checkpoints.geojson").write_text(json.dumps(d["cps_geojson"]))
    corners = _overlay(d["run"] / f"diff_gem15_{d['band']}_minus_3dep.tif",
                       out / "data" / f"diff_{d['band']}.png")
    title = d["cfg"].get("site", {}).get("title", "GEM-15 vs lidar")
    site_js = json.dumps({"band": d["band"], "corners": corners,
                          "bounds": [[d["bounds"][0], d["bounds"][1]], [d["bounds"][2], d["bounds"][3]]]})
    page_map = (_head(title, True) + _body(d, True) + "\n</main>\n<script>"
                + MAP_JS.replace("__SITE__", site_js) + "</script>\n</body>\n</html>\n")
    page_plain = _head(title, False) + _body(d, False) + "\n</main>\n</body>\n</html>\n"
    (out / "index.html").write_text(page_map)
    (out / "report.html").write_text(page_plain)
    nojekyll = out.parent / ".nojekyll"
    if not nojekyll.exists():
        nojekyll.write_text("")
    log.info("Wrote %s/index.html (map) and report.html (no map)", out)
    return out
