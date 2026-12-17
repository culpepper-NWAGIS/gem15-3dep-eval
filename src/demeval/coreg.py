"""Co-registration check: is GEM-15 shifted sideways relative to 3DEP?

A horizontal offset s between two DEMs produces a height difference that
depends on slope and aspect:  dh(x) = GEM(x) - REF(x) ~ grad REF(x) . s + c.
This is the relation behind Nuth & Kääb (2011).  Here it is solved directly by
least squares on the gradient components, iterating with GEM-15 resampled at
the updated shift until the change is below 0.01 pixel.  Only stable,
non-vegetated cells on moderate slopes are used, with gross outliers trimmed
at each iteration (3 x NMAD).

Reported:
- the displacement of GEM-15 relative to 3DEP (east, north, m) and its standard
  error, e.g. "GEM-15 sits 2.1 m east and 0.4 m south of the lidar";
- whether it is meaningful (larger than 3 standard errors and 10% of a cell);
- the vertical bias c;
- NVA/VVA statistics before and after applying the shift.
Moving GEM-15 back by that displacement is what "after shift" means.
"""

from __future__ import annotations

import numpy as np
import rasterio
from scipy.ndimage import map_coordinates

from .stats import NMAD_K, exact_summary


def _interp(a: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """Bilinear sample; NaN if any neighbour is NaN or outside."""
    valid = np.isfinite(a)
    filled = np.where(valid, a, 0.0)
    v = map_coordinates(filled, [rows, cols], order=1, mode="constant", cval=np.nan)
    w = map_coordinates(valid.astype("float32"), [rows, cols], order=1, mode="constant", cval=0)
    v[w < 0.999] = np.nan
    return v


def estimate_shift(ref: np.ndarray, gem: np.ndarray, use: np.ndarray, res: float,
                   max_points: int = 300_000, seed: int = 0, max_iter: int = 10) -> dict:
    """Shift s (pixels: row, col) with GEM(r - s_r, c - s_c) ~ REF(r, c).

    `use` marks candidate cells.  Returns shift in metres east/north too.
    """
    gr, gc = np.gradient(ref)  # per pixel; rows increase southward
    rr, cc = np.nonzero(use & np.isfinite(gr) & np.isfinite(gc) & np.isfinite(gem))
    if rr.size < 1000:
        return {"ok": False, "reason": f"only {rr.size} usable cells"}
    rng = np.random.default_rng(seed)
    if rr.size > max_points:
        k = rng.choice(rr.size, max_points, replace=False)
        rr, cc = rr[k], cc[k]
    g_r, g_c, z = gr[rr, cc], gc[rr, cc], ref[rr, cc]
    # The shift is only determined if slopes face many directions; a uniform tilt cannot
    # separate "shifted" from "biased".  Check the spread of gradient directions first.
    G = np.column_stack([g_r - g_r.mean(), g_c - g_c.mean()])
    ev = np.linalg.eigvalsh(G.T @ G / len(G))
    mean_g2 = float(np.mean(g_r ** 2 + g_c ** 2))
    if ev.min() < 0.05 * max(mean_g2, 1e-12):
        return {"ok": False, "reason": "terrain slopes face too few directions to resolve a "
                                       "horizontal shift"}
    s = np.zeros(2)
    history = []
    for it in range(max_iter):
        dh = _interp(gem, rr - s[0], cc - s[1]) - z
        ok = np.isfinite(dh)
        med = np.median(dh[ok])
        nmad = NMAD_K * np.median(np.abs(dh[ok] - med))
        ok &= np.abs(dh - med) <= 3 * max(nmad, 1e-6)
        X = np.column_stack([g_r[ok], g_c[ok], np.ones(ok.sum())])
        beta, *_ = np.linalg.lstsq(X, dh[ok], rcond=None)
        s = s + beta[:2]
        if np.hypot(*s) > 5:  # > 5 cells: not a small misregistration; stop rather than diverge
            return {"ok": False, "reason": f"solution diverged (|shift| > 5 cells at iteration {it + 1})"}
        history.append({"iter": it + 1, "shift_row_px": float(s[0]), "shift_col_px": float(s[1]),
                        "bias_m": float(beta[2]), "n": int(ok.sum())})
        if np.hypot(*beta[:2]) < 0.01:
            break
    resid = dh[ok] - X @ beta
    sigma2 = resid.var(ddof=3)
    cov = sigma2 * np.linalg.inv(X.T @ X)
    se_r, se_c = np.sqrt(np.diag(cov))[:2]
    # GEM(p - s) = REF(p): a feature at p in 3DEP appears at p - s in GEM-15, so GEM-15 is
    # displaced by -s.  In metres (rows increase southward): east = -s_col, north = +s_row.
    east, north = -s[1] * res, s[0] * res
    se_e, se_n = se_c * res, se_r * res
    mag = float(np.hypot(east, north))
    se_mag = float(np.hypot(se_e, se_n))
    return {
        "ok": True,
        "shift_row_px": float(s[0]), "shift_col_px": float(s[1]),
        "shift_east_m": float(east), "shift_north_m": float(north),
        "shift_m": mag, "se_east_m": float(se_e), "se_north_m": float(se_n),
        "direction_deg": float(np.degrees(np.arctan2(east, north)) % 360),
        "bias_m": float(beta[2]), "n_cells": int(ok.sum()), "iterations": len(history),
        "meaningful": bool(mag > 3 * se_mag and mag > 0.1 * res),
        "history": history,
    }


def coregister(cfg: dict, grid, layers: dict, band: str = "dtm") -> dict:
    """Estimate the shift on NVA cells (2-45 deg slope) and report before/after stats."""
    with rasterio.open(layers["ref"]) as s:
        ref = s.read(1).astype("float64")
    with rasterio.open(layers[f"gem_{band}"]) as s:
        gem = s.read(1).astype("float64")
    with rasterio.open(layers["strata"]) as s:
        strata = s.read(1)
    with rasterio.open(layers["slope"]) as s:
        slope = s.read(1)
    cover = np.where(strata == 255, 0, strata % 10)
    use = (cover == 1) & (slope >= 2) & (slope <= 45)
    seed = int(cfg["sampling"]["seed"])
    out = estimate_shift(ref, gem, use, grid.res, seed=seed)
    out["band"] = band
    if not out["ok"]:
        return out
    rng = np.random.default_rng(seed + 1)
    before_after = []
    for code, name in ((1, "NVA"), (2, "VVA")):
        rr, cc = np.nonzero((cover == code) & np.isfinite(ref) & np.isfinite(gem))
        if rr.size > 1_000_000:
            k = rng.choice(rr.size, 1_000_000, replace=False)
            rr, cc = rr[k], cc[k]
        before = gem[rr, cc] - ref[rr, cc]
        after = _interp(gem, rr - out["shift_row_px"], cc - out["shift_col_px"]) - ref[rr, cc]
        for label, e in (("as delivered", before), ("after shift", after)):
            st = exact_summary(e)
            before_after.append({"cover": name, "set": label, **{k: st[k] for k in
                                 ("n", "mean_m", "rmse_m", "nmad_m", "le90_m")}})
    out["before_after"] = before_after
    return out
