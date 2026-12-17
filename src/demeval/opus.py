"""Parse NGS OPUS / OPUS-RS solution reports into the GCP table.

Accepts PDF (e.g. a field report with OPUS e-mails pasted in), plain-text
OPUS e-mails, or a folder of them.  Each report block starts at its
"NGS OPUS ... SOLUTION REPORT" header; a "Monument ID:" line before it (a
common field-report convention) names the point, otherwise the RINEX file
name does.  The NAD83(2011) column and NAVD88 orthometric height are used,
because that is what 3DEP is referenced to.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

HEADER = re.compile(r"NGS\s+OPUS(?:-RS)?\s+SOLUTION\s+REPORT", re.I)
MONUMENT = re.compile(r"Monument\s+ID:\s*([^(\n]+)", re.I)
NUM = r"(-?\d+(?:\.\d+)?)"
DMS = r"(\d+)\s+(\d+)\s+(\d+(?:\.\d+)?)"

FIELDS = {
    "rinex_file": re.compile(r"RINEX FILE:\s*(\S+)"),
    "software": re.compile(r"SOFTWARE:\s*(.+?)\s{2,}START", re.S),
    "start_utc": re.compile(r"START:\s*([\d/]+\s+[\d:]+)"),
    "stop_utc": re.compile(r"STOP:\s*([\d/]+\s+[\d:]+)"),
    "ephemeris": re.compile(r"EPHEMERIS:\s*(\S+\s*\[\w+\])"),
    "obs_used_pct": re.compile(r"OBS USED:.*?:\s*(\d+)%"),
    "arp_height_m": re.compile(r"ARP HEIGHT:\s*" + NUM),
    "antenna": re.compile(r"ANT NAME:\s*(.+?)\s{2,}"),
    "normalized_rms": re.compile(r"NORMALIZED RMS:\s*" + NUM),
    "overall_rms_m": re.compile(r"OVERALL RMS:\s*" + NUM),
    "quality_ind": re.compile(r"QUALITY IND\.\s*([\d.]+\s*/\s*[\d.]+)"),
    "ref_frame": re.compile(r"REF FRAME:\s*(NAD_83\S*?\(EPOCH:[\d.]+\))"),
}
LAT = re.compile(r"LAT:\s*" + DMS + r"\s+" + NUM + r"\(m\)")
WLON = re.compile(r"W LON:\s*" + DMS + r"\s+" + NUM + r"\(m\)")
ELH = re.compile(r"EL HGT:\s*" + NUM + r"\(m\)\s+" + NUM + r"\(m\)")
ORTHO = re.compile(r"ORTHO HGT:\s*" + NUM + r"\(m\)\s+" + NUM + r"\(m\)\s*\[(\w+)\s*\(Computed using (\w+)\)\]")
NEAREST = re.compile(r"NEAREST NGS PUBLISHED CONTROL POINT\s+(\w+)\s+(.+?)\s+N\S+\s+W\S+\s+" + NUM)


def _dms(d, m, s) -> float:
    return float(d) + float(m) / 60 + float(s) / 3600


def read_text(path: Path) -> str:
    if path.suffix.lower() == ".pdf":
        from pypdf import PdfReader
        return "\n".join((p.extract_text() or "") for p in PdfReader(str(path)).pages)
    return path.read_text(errors="replace")


def parse_reports(text: str, source: str = "") -> pd.DataFrame:
    heads = [m.start() for m in HEADER.finditer(text)]
    rows = []
    for i, start in enumerate(heads):
        block = text[start: heads[i + 1] if i + 1 < len(heads) else len(text)]
        prev = text[heads[i - 1] if i else 0: start]
        mons = list(MONUMENT.finditer(prev))
        r = {"source_file": source,
             "solution": "OPUS-RS" if "OPUS-RS" in block[:80].upper() else "OPUS"}
        for k, rx in FIELDS.items():
            m = rx.search(block)
            r[k] = m.group(1).strip() if m else None
        lat, lon, elh, ortho = LAT.search(block), WLON.search(block), ELH.search(block), ORTHO.search(block)
        if not (lat and lon and elh):
            continue  # not a complete solution
        r["lat"] = round(_dms(*lat.groups()[:3]), 9)
        r["lon"] = round(-_dms(*lon.groups()[:3]), 9)
        r["sigma_lat_m"], r["sigma_lon_m"] = float(lat.group(4)), float(lon.group(4))
        r["ellipsoid_h_m"], r["sigma_eh_m"] = float(elh.group(1)), float(elh.group(2))
        if ortho:
            r["ortho_h_m"], r["sigma_ortho_m"] = float(ortho.group(1)), float(ortho.group(2))
            r["vertical_datum"], r["geoid_model"] = ortho.group(3), ortho.group(4)
        nc = NEAREST.search(block)
        if nc:
            r["nearest_ngs_pid"], r["nearest_ngs_name"] = nc.group(1), nc.group(2).strip()
            r["nearest_ngs_dist_m"] = float(nc.group(3))
        if mons:
            r["point_id"] = mons[-1].group(1).strip()
        else:
            r["point_id"] = Path(r["rinex_file"] or f"pt{i + 1}").stem
        rows.append(r)
    return pd.DataFrame(rows)


def to_gcp_table(df: pd.DataFrame) -> pd.DataFrame:
    """Map parsed reports onto data/gcp/gcp_template.csv columns (+ OPUS QA columns)."""
    if "ortho_h_m" not in df or df["ortho_h_m"].isna().any():
        missing = list(df.loc[df.get("ortho_h_m", pd.Series(index=df.index)).isna(), "point_id"])
        raise ValueError(f"No NAVD88 ORTHO HGT in report(s) for {missing}")
    gcp = pd.DataFrame({
        "point_id": df["point_id"],
        "x": df["lon"], "y": df["lat"], "crs": "EPSG:6318",  # NAD83(2011) lon/lat
        "height": df["ortho_h_m"], "height_units": "m",
        "vertical_datum": df["vertical_datum"], "geoid_model": df["geoid_model"],
        "h_acc_m": (df["sigma_lat_m"] ** 2 + df["sigma_lon_m"] ** 2) ** 0.5,
        "v_acc_m": df["sigma_ortho_m"],
        "source": df["solution"] + " " + df["rinex_file"].fillna(""),
        "survey_date": df["start_utc"].str.slice(0, 10),
        "description": df["source_file"],
    })
    qa = df[["ellipsoid_h_m", "sigma_eh_m", "obs_used_pct", "quality_ind", "normalized_rms",
             "overall_rms_m", "ref_frame", "ephemeris", "nearest_ngs_pid", "nearest_ngs_dist_m"]]
    return pd.concat([gcp, qa.reindex(columns=qa.columns)], axis=1).round(
        {"h_acc_m": 3, "v_acc_m": 3})


def opus_to_gcp(inputs: list[str | Path]) -> pd.DataFrame:
    frames = []
    for p in map(Path, inputs):
        files = sorted(f for f in p.iterdir() if f.suffix.lower() in (".pdf", ".txt", ".eml")) \
            if p.is_dir() else [p]
        for f in files:
            frames.append(parse_reports(read_text(f), f.name))
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    if df.empty:
        raise ValueError("No OPUS solution reports found")
    dup = df["point_id"].duplicated(keep=False)
    if dup.any():
        df.loc[dup, "point_id"] += "_" + df.loc[dup, "rinex_file"].fillna("")
    return to_gcp_table(df)
