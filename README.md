# gem15-3dep-eval

How closely does Google's **GEM-15 v1.1**, a free 15 m elevation model that
covers nearly the whole world, match high-quality local lidar? This is a
reproducible investigation of that question for Northwest Arkansas. It
compares GEM-15 with **USGS 3DEP** lidar DEMs using open-source tools only
(Python, GDAL/rasterio, PROJ), and needs no Earth Engine account and no ArcGIS
licence.

**All accuracy numbers are vertical**: the difference in ground height
(GEM-15 minus lidar, NAVD88) at the same place. Horizontal accuracy of
individual points isn't measured, because a smooth 15 m surface has no sharp
features to match point by point. The only horizontal result is an estimate of
how far the whole GEM-15 surface is shifted against the lidar
(co-registration, step 7 below).

The pilot covers about 120 km² of Fayetteville, Arkansas. Another area needs
only a new config file.

> **Status, v0.1.0.** Run on real data for Fayetteville in December 2026;
> the outputs are in `results/fayetteville_pilot/`. The test suite (`pytest`)
> checks the datum handling, alignment and statistics on synthetic data.

## What it produces

For each run (`work/<name>/`):

| File | What it is |
|---|---|
| `REPORT.md` | Plain-language summary, tables for open and vegetated ground, figures, caveats |
| `stats_checkpoints.csv` | Stratified random checkpoints: RMSE (with bootstrap 95% CI), bias, σ, NMAD, LE90 |
| `stats_full_raster.csv` | The same metrics over **every** valid 15 m cell, by land cover and slope class |
| `checkpoints.gpkg` / `.csv` | The checkpoints with all values and lon/lat (ready for ArcGIS Online / QGIS) |
| `stats_gcp.csv`, `gcp_qc_points.csv` | Ground-control QC of 3DEP (1 m and 15 m) and GEM-15, if you supply GCPs |
| `fig_*.png` | Error map over hillshade, error histograms (NVA vs VVA), RMSE by slope |
| `cog/*.tif` | Cloud-Optimized GeoTIFFs: GEM-15 (NAVD88), 3DEP 15 m, differences, slope, land cover |
| `run_metadata.json` | Provenance: STAC item IDs, 3DEP tiles and project dates, exact PROJ pipelines, software versions, config hash |

## Install (Zorin OS / Ubuntu)

```bash
sudo apt install python3-venv git
git clone https://github.com/culpepper-NWAGIS/gem15-3dep-eval.git   # or unzip the release
cd gem15-3dep-eval
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[test]"        # rasterio and pyproj wheels bundle GDAL and PROJ
pytest                          # ~5 s; runs the synthetic end-to-end test
```

Conda users: `conda env create -f environment.yml`.

**Geoid grids.** The datum conversion needs two PROJ grids: EGM2008 and GEOID18.
With `datum.proj_network: true` (the default), PROJ downloads them on demand.
To install them once for offline use instead:

```bash
pyproj sync --file us_nga_egm08_25
pyproj sync --file us_noaa_g2018u0     # GEOID18 (use us_noaa_g2012bu0 for GEOID12B)
```

## Run the pilot

```bash
demeval check config/fayetteville_pilot.yaml   # grids + every data endpoint, no downloads
demeval run   config/fayetteville_pilot.yaml
```

Each step caches its output. Re-running skips finished steps, and
`--redo threedep derive` (for example) recomputes only the named steps. Memory
stays roughly flat because everything is processed in 1024-cell blocks, so 8 GB
of RAM is plenty. For the pilot, disk use is dominated by the 1 m 3DEP tiles
(a few GB).

## Add your ground control

**From NGS OPUS reports.** OPUS and OPUS-RS solution reports are parsed
directly, whether they are e-mails saved as `.txt` or pasted into a PDF field
report. Points are named from a `Monument ID:` line when one precedes a
report, otherwise from the RINEX file name.

```bash
demeval opus2gcp "<your OPUS report>.pdf" \
    -o data/gcp/local_control.csv --config config/fayetteville_pilot.yaml
```

The output uses the NAD83(2011) lat/lon and the NAVD88 orthometric height
(GEOID18) from each report. It also keeps the OPUS quality fields (σ, percent
of observations used, normalized RMS, nearest NGS mark). `--config` warns you
if any point falls outside the pilot box. The pilot config already points at
this file; if the file is missing, ground-control QC is skipped with a
warning.

**From other surveys.** Copy `data/gcp/gcp_template.csv` and fill it in:

- Coordinates can be in any CRS, given per row (Arkansas North ftUS is `EPSG:3433`).
- Heights must be **NAVD88**, in `m`, `usft`, or `ft`.

GCP files are git-ignored, so your survey data is never published by accident.

The GCPs serve as a second tier: they check that 3DEP itself is right
(expect a few cm), and they give GEM-15 errors at true surveyed checkpoints.
With only a handful of points, the report treats them as a quality check, not
as an accuracy sample on their own.

## The method in brief

Full detail is in [`docs/METHODS.md`](docs/METHODS.md).

1. **Common grid.** Everything is computed on NAD83(2011) / UTM 15N (EPSG:6344), 15 m, snapped to 15 m multiples.
2. **3DEP reference.** Both 3DEP bare-earth products are searched: the Original Product Resolution (OPR) DEM, which is how new projects such as AR_Western_B24 (flown 2024–25, 0.5 m) appear first, and the 1 m DEM. Each is reduced by **area mean** into each 15 m cell, which mirrors how GEM-15 builds its cells. Where projects overlap, the newest publication wins, and the winning project is recorded for every cell (`ref_3dep_project_id.tif`).
3. **GEM-15.** Read straight from Google's public STAC/COGs, moved from WGS 84 to NAD83(2011) (about 1.2 m horizontal at Fayetteville), resampled bilinearly, and converted EGM2008 → NAVD88. The datum chain is written out explicitly because PROJ's default route uses GEOID03 and a near-zero WGS 84 → NAD83 shift. The run stops if a required grid is missing instead of silently using a zero shift.
4. **Strata.** ESA WorldCover 2021 classes map to **open ground** (grass, crop, built, bare; `NVA` in the files) or **vegetated** (tree, shrub, wetland; `VVA` in the files); water is excluded. The mapping is in the config. Slope classes come from the 3DEP surface.
5. **Statistics.** RMSE, bias, σ, NMAD and LE90, reported separately for open and vegetated ground; these match the metrics in the GEM-15 paper. Statistics are computed twice: (a) over every cell, and (b) on stratified random checkpoints (equal n per stratum, ≥ 30, homogeneous 3×3 cover, minimum spacing).

6. **Change flags.** Checkpoints whose error is more than 3 × NMAD from their stratum's median are flagged as possible terrain change. They are listed in `checkpoints_review.csv` and `checkpoints_flagged.gpkg`, and the checkpoint statistics are reported with and without them. Mark each flag `exclude` or `keep` after checking it on imagery, either in `checkpoints_review.csv` or in a review workbook (any `*review*.xlsx` with a `Review` sheet) saved in the run folder; the next run uses whichever was saved most recently.
7. **Co-registration.** A horizontal offset between GEM-15 and 3DEP is estimated from how the errors vary with slope and aspect (after Nuth & Kääb, 2011), with its uncertainty. Statistics are shown before and after removing it (`coregistration.json`).

**How to word the results.** 3DEP is a lidar *reference surface*, not independent
surveyed checkpoints, so describe the results as how closely GEM-15 agrees with
lidar, not as a certified accuracy. The GCP tier is what makes the reference
itself defensible.

## Sharing the results

```bash
demeval publish config/fayetteville_pilot.yaml
```

This copies the shareable outputs into `results/fayetteville_pilot/`, which
*is* tracked by Git: the report, figures, statistics tables, checkpoints, the
review decisions and the run metadata. Per-point control results
(`gcp_qc_points.csv`) are never copied; only the summary statistics in
`stats_gcp.csv` are. Add `--with-rasters` to include the Cloud-Optimized
GeoTIFFs; they are large, so keep them out of Git.

## Web pages for the results

```bash
demeval overture config/fayetteville_pilot.yaml   # once: small Overture basemap for the study area
demeval site config/fayetteville_pilot.yaml       # writes docs/fayetteville_pilot/
```

`site` writes two pages, with every number filled in from the run:

- `docs/fayetteville_pilot/index.html`: an interactive MapLibre map (Overture
  basemap, study-area outline, GEM-15 − lidar difference overlay, checkpoints
  with the ground-change sites marked) above the written summary and figures.
- `docs/fayetteville_pilot/report.html`: the same summary and figures, with no
  map, for pages that bring their own map.

Survey control points are never shown or written. `overture` copies just the
study-area tiles out of the current Overture release (about a few MB per
theme), so the map doesn't depend on Overture's inspection-only tile service.

To host them, turn on **GitHub Pages** (repository Settings → Pages → Deploy
from a branch → `main`, folder `/docs`). The pages are then at
`https://<user>.github.io/gem15-3dep-eval/fayetteville_pilot/` and
`…/fayetteville_pilot/report.html`, ready to embed by URL.

## Data and attribution

| Data | Source | Terms |
|---|---|---|
| GEM-15 v1.1 | Google Research, `gs://climate-and-sustainability/gem-15_v1.1.0` | CC-BY 4.0; credit it as "This dataset is produced by Google". Experimental. |
| 3DEP 1 m DEM | USGS The National Map (TNM Access API) | Public domain |
| ESA WorldCover 2021 v200 | ESA, public COGs on AWS | CC-BY 4.0; © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium |
| County boundaries | US Census TIGER/Line 2023 | Public domain |
| Basemap (web page) | Overture Maps Foundation, extracted per release | ODbL and others; credit "© OpenStreetMap contributors, Overture Maps Foundation" |

**If GEM-15 requires a Google login.** `demeval check` reports HTTP 401/403 for
the STAC catalog in that case. Set `gem15.access: vsigs` in the config, give
GDAL credentials (for example, `GOOGLE_APPLICATION_CREDENTIALS`), and export
`GEM15_BEARER_TOKEN=$(gcloud auth print-access-token)` so the STAC index can
be read.

## Citation

See `CITATION.cff`. Code is MIT-licensed. Please also cite the GEM-15
preprint: Batchu et al. (2026), doi:10.31223/X55N75.
