"""Change flags: separate likely terrain change from GEM-15 error at checkpoints.

A checkpoint is *flagged* when its error is far outside the typical spread of
its stratum:  |e - median(e)| > k * NMAD  (k = 3 by default).  Flags are only
candidates.  You can confirm or reject each one in a review file
(`checkpoints_review.csv`, column `decision` = exclude / keep), for example
after looking at it on imagery in QGIS.  Statistics are always reported both
ways: every checkpoint, and with excluded points removed, plus how many were
removed and on what basis.  Nothing is dropped silently.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

from .stats import NMAD_K, exact_summary, table

log = logging.getLogger(__name__)
REVIEW_COLS = ["cp_id", "decision", "note"]


def flag(cps: pd.DataFrame, band: str, k: float) -> pd.DataFrame:
    """Add flag_<band> (bool) and flag_score_<band> (|e - median| / NMAD) per cover."""
    e = cps[f"err_{band}_m"]
    score = pd.Series(np.nan, index=cps.index)
    for _, idx in cps.groupby("cover").groups.items():
        sub = e.loc[idx]
        med = sub.median()
        nmad = NMAD_K * (sub - med).abs().median()
        score.loc[idx] = (sub - med).abs() / nmad if nmad > 0 else 0.0
    out = cps.copy()
    out[f"flag_score_{band}"] = score.round(2)
    out[f"flag_{band}"] = score > k
    return out


def decisions(cps: pd.DataFrame, band: str, review_csv: Path) -> tuple[pd.Series, str]:
    """Which checkpoints to exclude, and how that was decided."""
    auto = cps[f"flag_{band}"].astype(bool)
    if review_csv.exists():
        rv = pd.read_csv(review_csv, dtype=str).fillna("")
        rv = rv[rv["decision"].str.strip() != ""]
        if len(rv):
            ex = set(rv.loc[rv["decision"].str.lower().str.startswith("ex"), "cp_id"])
            keep = set(rv.loc[rv["decision"].str.lower().str.startswith("ke"), "cp_id"])
            unreviewed = auto & ~cps["cp_id"].isin(ex | keep)
            excl = cps["cp_id"].isin(ex) | unreviewed
            basis = (f"reviewed: {len(ex)} excluded, {len(keep)} kept"
                     + (f", {int(unreviewed.sum())} flagged but not yet reviewed (excluded)"
                        if unreviewed.any() else ""))
            return excl, basis
    return auto, "automatic flags (not yet reviewed)"


def previous_decisions(out_dir: Path) -> pd.DataFrame:
    """Earlier decisions, from checkpoints_review.csv or from a review workbook (*review*.xlsx,
    sheet 'Review') in the run folder, whichever was saved most recently."""
    sources = [p for p in [out_dir / "checkpoints_review.csv", *out_dir.glob("*review*.xlsx")]
               if p.exists() and not p.name.startswith("~$")]
    if not sources:
        return pd.DataFrame(columns=REVIEW_COLS)
    newest = max(sources, key=lambda p: p.stat().st_mtime)
    if newest.suffix == ".xlsx":
        df = pd.read_excel(newest, sheet_name="Review", dtype=str)
        log.info("Review decisions taken from %s", newest.name)
    else:
        df = pd.read_csv(newest, dtype=str)
    for c in REVIEW_COLS:
        if c not in df.columns:
            df[c] = ""
    return df[REVIEW_COLS].fillna("")


def write_review_file(cps: pd.DataFrame, band: str, out_dir: Path) -> Path:
    """Flagged points, worst first, ready to check in QGIS; keeps earlier decisions."""
    path = out_dir / "checkpoints_review.csv"
    flagged = cps[cps[f"flag_{band}"]].copy()
    flagged["abs_err"] = flagged[f"err_{band}_m"].abs()
    flagged = flagged.sort_values("abs_err", ascending=False)
    cols = ["cp_id", "cover", "lon", "lat", f"err_{band}_m", f"flag_score_{band}", "slope_deg",
            "worldcover", "ref_3dep_m", f"gem15_{band}_m"]
    flagged = flagged[cols].copy()
    # one-click satellite view for review (current imagery; use historical imagery to date change)
    flagged["map_link"] = [f"https://www.google.com/maps/@{la:.6f},{lo:.6f},19z/data=!3m1!1e3"
                           for la, lo in zip(flagged["lat"], flagged["lon"])]
    old = previous_decisions(out_dir)
    merged = flagged.merge(old, on="cp_id", how="left").fillna({"decision": "", "note": ""})
    merged.to_csv(path, index=False)
    return path


def screened_stats(cfg: dict, cps: pd.DataFrame, band: str, exclude: pd.Series) -> pd.DataFrame:
    boot = int(cfg["stats"]["bootstrap"])
    rows = []
    for name, sub in [("ALL", cps)] + [(c, cps[cps.cover == c]) for c in ("NVA", "VVA")]:
        ex = exclude.loc[sub.index]
        for label, part in (("all checkpoints", sub), ("excluding flagged", sub[~ex])):
            rows.append({"band": band, "cover": name, "set": label, "n_excluded": int(ex.sum())
                         if label != "all checkpoints" else 0,
                         **exact_summary(part[f"err_{band}_m"], boot, 1)})
    return table(rows)
