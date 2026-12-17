"""Figures (PNG, StoryMap-ready) and a Markdown report."""

from __future__ import annotations

import datetime as dt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from rasterio.enums import Resampling  # noqa: E402

COLORS = {"NVA": "#3b6ea8", "VVA": "#4f8a3c", "ALL": "#555555"}


def _md(df: pd.DataFrame, cols: list[str]) -> str:
    cols = [c for c in cols if c in df.columns]
    if "cover" in df.columns:
        df = df.assign(cover=df["cover"].map(lambda v: COVER_LABEL.get(v, v)))
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df[cols].iterrows():
        lines.append("| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |")
    return "\n".join(lines)


def fig_histograms(acc: dict, bands: list[str], out: Path) -> Path:
    fig, axes = plt.subplots(1, len(bands), figsize=(6 * len(bands), 4), squeeze=False)
    for ax, b in zip(axes[0], bands):
        for cover in ("NVA", "VVA"):
            a = acc.get((b, cover, "all"))
            if a is None or a.n == 0:
                continue
            k = int(round(0.1 / a.bin))  # regroup 1 cm bins to 10 cm
            h = a.hist[: len(a.hist) // k * k].reshape(-1, k).sum(1)
            x = a.edges[: len(h) * k: k] + 0.05
            ax.plot(x, h / h.sum() / 0.1, color=COLORS[cover],
                    label=f"{COVER_LABEL[cover]} (n={a.n:,})")
        ax.axvline(0, color="k", lw=0.6)
        ax.set_xlim(-10, 10)
        ax.set_xlabel(f"GEM-15 {b} − 3DEP (m)")
        ax.set_ylabel("density")
        ax.set_title(f"{b.upper()} error distribution")
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def fig_slope(df: pd.DataFrame, bands: list[str], out: Path) -> Path:
    fig, axes = plt.subplots(1, len(bands), figsize=(6 * len(bands), 4), squeeze=False)
    for ax, b in zip(axes[0], bands):
        sub = df[(df.band == b) & (df.slope != "all") & df.cover.isin(["NVA", "VVA"])]
        labels = list(dict.fromkeys(sub.slope))
        xs = np.arange(len(labels))
        for j, cover in enumerate(("NVA", "VVA")):
            s = sub[sub.cover == cover].set_index("slope").reindex(labels)
            ax.bar(xs + (j - 0.5) * 0.38, s.rmse_m, 0.38, color=COLORS[cover], label=COVER_LABEL[cover])
        ax.set_xticks(xs, labels)
        ax.set_ylabel("RMSE (m)")
        ax.set_title(f"{b.upper()} RMSE by slope")
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def fig_map(ref: Path, diff: Path, band: str, out: Path, max_px: int = 1600, lim: float = 5.0) -> Path:
    with rasterio.open(ref) as r, rasterio.open(diff) as d:
        f = max(1, int(np.ceil(max(r.width, r.height) / max_px)))
        shape = (r.height // f, r.width // f)
        dem = r.read(1, out_shape=shape, resampling=Resampling.average)
        err = d.read(1, out_shape=shape, resampling=Resampling.average)
        res = r.res[0] * f
    gy, gx = np.gradient(dem, res)
    slope = np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    az, alt = np.radians(315), np.radians(45)
    hs = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2))
    axes[0].imshow(hs, cmap="gray")
    im0 = axes[0].imshow(dem, cmap="terrain", alpha=0.55)
    axes[0].set_title("3DEP 1 m → 15 m (NAVD88)")
    fig.colorbar(im0, ax=axes[0], fraction=0.04, label="m")
    axes[1].imshow(hs, cmap="gray")
    im1 = axes[1].imshow(err, cmap="RdBu_r", vmin=-lim, vmax=lim, alpha=0.85)
    axes[1].set_title(f"GEM-15 {band} − 3DEP")
    fig.colorbar(im1, ax=axes[1], fraction=0.04, label="m (red = GEM-15 higher)")
    for a in axes:
        a.set_axis_off()
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


COVER_LABEL = {"NVA": "Open ground", "VVA": "Vegetated", "ALL": "All"}


def _rmse_cm(df, band, cover, extra=None):
    r = df[(df.band == band) & (df.cover == cover)]
    if extra:
        r = r[r["set"] == extra]
    return (f"{r.rmse_m.iloc[0] * 100:.0f} cm (n = {int(r.n.iloc[0])})"
            if len(r) and r.n.iloc[0] else "n/a")


def _val(df, band, cover, col, slope=None):
    r = df[(df.band == band) & (df.cover == cover)]
    if slope is not None:
        r = r[r.slope == slope]
    return float(r[col].iloc[0]) if len(r) else float("nan")


def summary_sentences(full: pd.DataFrame, cp: pd.DataFrame, band: str,
                      screened: pd.DataFrame | None = None, basis: str = "") -> str:
    """Plain-language summary of how GEM-15 compares with the lidar reference."""
    txt = (f"This investigation compares the GEM-15 v1.1 `{band}` (Google's near-global 15 m "
           f"elevation model) with a USGS 3DEP lidar bare-earth surface, to see how closely a "
           f"freely available worldwide dataset matches high-quality local lidar. "
           f"Over every valid 15 m cell, GEM-15 differs from the lidar by "
           f"{_val(full, band, 'NVA', 'rmse_m', 'all'):.2f} m RMSE on open ground and "
           f"{_val(full, band, 'VVA', 'rmse_m', 'all'):.2f} m under vegetation; the typical "
           f"difference (NMAD) is {_val(full, band, 'NVA', 'nmad_m', 'all'):.2f} m and "
           f"{_val(full, band, 'VVA', 'nmad_m', 'all'):.2f} m, with GEM-15 sitting "
           f"{abs(_val(full, band, 'NVA', 'mean_m', 'all')):.2f} m "
           f"{'below' if _val(full, band, 'NVA', 'mean_m', 'all') < 0 else 'above'} the lidar "
           f"on open ground. At {int(_val(cp, band, 'NVA', 'n'))} + {int(_val(cp, band, 'VVA', 'n'))} "
           f"randomly placed checkpoints the RMSE is {_rmse_cm(cp, band, 'NVA')} on open ground "
           f"and {_rmse_cm(cp, band, 'VVA')} under vegetation.")
    if screened is not None and len(screened):
        n_ex = int(screened[(screened.cover == "ALL") & (screened.set == "excluding flagged")]
                   .n_excluded.iloc[0])
        if n_ex:
            txt += (f" Setting aside {n_ex} checkpoint(s) where the ground itself changed between "
                    f"the two acquisitions ({basis}), the checkpoint RMSE is "
                    f"{_rmse_cm(screened, band, 'NVA', 'excluding flagged')} on open ground and "
                    f"{_rmse_cm(screened, band, 'VVA', 'excluding flagged')} under vegetation.")
    return txt


def coreg_section(co: dict) -> list[str]:
    if not co or not co.get("ok"):
        return ["## Horizontal alignment (co-registration)",
                f"_Not estimated: {co.get('reason', 'no result') if co else 'no result'}._"]
    ew = f"{abs(co['shift_east_m']):.2f} m {'east' if co['shift_east_m'] >= 0 else 'west'}"
    ns = f"{abs(co['shift_north_m']):.2f} m {'north' if co['shift_north_m'] >= 0 else 'south'}"
    se = float(np.hypot(co["se_east_m"], co["se_north_m"]))
    if co["meaningful"]:
        verdict = ("This is larger than its uncertainty and than 10% of a 15 m cell, so it is a "
                   "real offset; statistics after removing it are shown below.")
    elif co["shift_m"] > 3 * se:
        verdict = ("The offset is statistically detectable but small: under 10% of a 15 m cell "
                   "(1.5 m), and removing it barely changes the error statistics (below). "
                   "The growth of error with slope is therefore mainly the effect of 15 m "
                   "resolution on steep terrain, not misalignment.")
    else:
        verdict = ("This is within its uncertainty: no detectable horizontal offset. The growth "
                   "of error with slope is therefore mainly the effect of 15 m resolution.")
    ba = pd.DataFrame(co["before_after"])
    return ["## Horizontal alignment (co-registration)",
            f"Estimated from {co['n_cells']:,} non-vegetated cells on 2–45° slopes "
            f"(gradient least squares after Nuth & Kääb, 2011; {co['iterations']} iterations). "
            f"GEM-15 `{co['band']}` sits **{ew} and {ns}** of the 3DEP surface "
            f"(total {co['shift_m']:.2f} m, ± {co['se_east_m']:.2f} m E, "
            f"± {co['se_north_m']:.2f} m N; direction {co['direction_deg']:.0f}°), with a "
            f"vertical bias of {co['bias_m']:+.2f} m. {verdict}",
            _md(ba.round(3), ["cover", "set", "n", "mean_m", "rmse_m", "nmad_m", "le90_m"])]


def write_report(cfg, meta, full_df, cp_df, gcp_sum, figs: dict, out: Path, screened=None,
                 screen_basis: str = "", coreg=None, band: str = "dtm", n_flagged: int = 0) -> Path:
    bands = cfg["gem15"]["bands"]
    cols = ["band", "cover", "n", "mean_m", "std_m", "rmse_m", "median_m", "nmad_m", "le90_m",
            "p05_m", "p95_m"]
    allslope = full_df[full_df.slope == "all"]
    parts = [
        f"# How does GEM-15 compare with lidar? — {cfg['name']}",
        f"_Generated {dt.datetime.now().isoformat(timespec='minutes')} by demeval "
        f"{meta.get('package_version', '')}_",
        "## Area and data",
        "\n".join([
        f"- AOI: {cfg['aoi']['type']} ({meta['aoi_area_km2']:.1f} km², buffer {cfg['aoi'].get('buffer_m', 0)} m)",
        f"- Grid: {meta['grid']['crs']}, {meta['grid']['res']} m, {meta['grid']['width']} × {meta['grid']['height']} cells",
        f"- GEM-15 items: {', '.join(meta['gem15_items'])}",
        ("- Lidar reference (share of valid 15 m cells): " + "; ".join(
            f"{u['project']} {u['percent']:.1f}%" for u in meta["threedep_usage"])
         + ". Where projects overlap, the newest is used; older ones only fill gaps."
         if meta.get("threedep_usage") else
         f"- 3DEP projects (priority order): {'; '.join(meta['threedep_projects'])}"),
        f"- Datum: EGM2008 → NAVD88 ({meta['datum']['geoid']}), WGS 84 (G1762) → NAD83(2011) at epoch {meta['datum']['epoch']}"]),
        "## Summary",
        ("**What these numbers measure.** Every accuracy figure in this report is **vertical**: "
         "the difference in ground height (GEM-15 minus lidar, NAVD88) at the same place. Horizontal "
         "accuracy of individual points was not measured, because a smooth 15 m surface has no sharp "
         "features to match point by point. The one horizontal result is the whole-surface shift "
         "estimated in *Horizontal alignment* below."),
        *([summary_sentences(full_df, cp_df, band, screened, screen_basis)] if band in bands else []),
        ("_`dsm` is a surface model (canopy, buildings). Against a bare-earth reference its "
         "\"error\" under trees is mostly vegetation height, so it is reported for information only._"
         if "dsm" in bands else ""),
        "## Stratified random checkpoints",
        _md(cp_df, cols + ["rmse_ci95_lo_m", "rmse_ci95_hi_m"]),
        "## Change flags (checkpoints)",
        ("Open ground = non-vegetated land cover (grass, crops, built-up, bare); "
         "Vegetated = trees, shrubs, wetland."),
        (f"{n_flagged} checkpoint(s) have errors more than {cfg['flags']['k_nmad']:g} × NMAD from "
         f"the median of their stratum and are flagged as possible terrain change. Basis: "
         f"{screen_basis}. Review them in `checkpoints_review.csv` (open "
         f"`checkpoints_flagged.gpkg` over imagery in QGIS) and set `decision` to `exclude` or "
         f"`keep`; the next run uses those decisions."),
        (_md(screened, ["band", "cover", "set", "n", "n_excluded", "mean_m", "rmse_m", "nmad_m",
                        "rmse_ci95_lo_m", "rmse_ci95_hi_m"]) if screened is not None else ""),
        *coreg_section(coreg),
        "## Every valid 15 m cell (all slopes)",
        _md(allslope, cols),
        "## By slope class",
        _md(full_df[full_df.slope != "all"], ["band", "cover", "slope", "n", "mean_m", "rmse_m", "nmad_m"]),
    ]
    if gcp_sum is not None:
        parts += ["## Ground control QC (surveyed points, NAVD88)",
                  _md(gcp_sum, ["surface", "n", "mean_m", "std_m", "rmse_m", "nmad_m", "min_m", "max_m"])]
        n_gcp = int(gcp_sum["n"].max()) if len(gcp_sum) else 0
        if n_gcp < 30:
            parts.append(f"_{n_gcp} surveyed points: a quality check on the lidar reference and a "
                         "spot check of GEM-15, too few to stand alone as an accuracy sample. "
                         "Compare `3dep_1m` to the survey first: if it agrees within a few cm, "
                         "the lidar reference is confirmed at these sites._")
    parts += ["## Figures"] + [f"![{k}]({Path(v).name})" for k, v in figs.items()]
    parts += ["## Caveats", "\n".join([
              "- 3DEP is a reference surface, not independent surveyed checkpoints; its own error "
              "(typically ≤ 10 cm on open ground for QL1/QL2 lidar) is small next to a 15 m satellite product but not zero.",
              "- GEM-15 is labelled experimental by Google; results apply to version 1.1 only.",
              "- Imagery dates differ (GEM-15 stereo through 2024; 3DEP per project). Real change "
              "(construction, quarries, ponds) shows up as error.",
              "- Land cover is ESA WorldCover 2021 at 10 m, reduced to 15 m by majority."])]
    out.write_text("\n\n".join(p for p in parts if p) + "\n")
    return out
