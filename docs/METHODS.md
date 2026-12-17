# Methods

This document describes what the code does and why, in enough detail to be
cited and repeated. The numbers given for Fayetteville come from PROJ 9.8.

## 1. Data

**GEM-15 v1.1** (Google Research). 15 m near-global surface (`dsm`) and
bare-earth terrain (`dtm`) models built from sub-meter optical stereo imagery
acquired through 2024. In v1.1 the DTM is predicted by a multi-sensor ML model
(Sentinel-1 and NISAR SAR, GEDI lidar, RGB imagery) and destriped along ALOS
orbit tracks. Heights are orthometric on the **EGM2008 geoid (EPSG:3855)**.
Tiles are delivered in local WGS 84 / UTM zones as one 6-band COG per tile,
indexed by a static STAC catalog. This study evaluates `dtm` primarily; `dsm`
is reported for information.

**USGS 3DEP DEMs**. The code searches both the Original Product Resolution (OPR)
DEM and the 1 m DEM. For Northwest Arkansas the newest source is the
AR_Western_B24 OPR DEM: QL1 lidar flown 16 March 2024 to 24 March 2025,
0.5 m pixels, NAD83(2011) / UTM 15N, NAVD88 metres, published from April 2026
in work units. Older areas fall back to the 1 m DEM (for example
AR_R6_WashingtonCO_2015). Either way, each DEM is a bare-earth surface from airborne lidar, usually
NAD83(2011) / UTM with NAVD88 heights on a hybrid geoid. Recent projects use
GEOID18; older ones may use GEOID12B, so check each project's metadata and set
`datum.reference_geoid` to match. Quality Level 2 lidar has a non-vegetated
vertical accuracy of 10 cm RMSE or better, roughly an order of magnitude finer
than the errors expected from a 15 m satellite product.

**ESA WorldCover 2021 v200** (10 m). Used only to assign cells to
non-vegetated or vegetated strata.

## 2. Common grid

All layers are placed on one grid: NAD83(2011) / UTM 15N (EPSG:6344) with 15 m
cells. The grid origin is snapped to multiples of 15 m, and it covers the AOI
(a bounding box, or a polygon such as buffered counties). Work proceeds in
1024 × 1024-cell blocks, so memory does not grow with the AOI.

## 3. Reference surface: 3DEP 1 m → 15 m

Each 15 m cell gets the **area mean** of the 1 m DEM pixels inside it. GEM-15
builds its cells the same way, as the mean of finer native cells, so both
surfaces represent the same quantity.

- When a tile shares the grid's projection and sits on whole metres (the
  normal case), aggregation is an exact 15 × 15 block mean. Otherwise the code
  uses GDAL average resampling.
- Tiles from the same lidar project are pooled, so cells that straddle tile
  seams are complete.
- A cell is kept only if at least 90% of its area has valid lidar
  (`threedep.min_valid_fraction`).
- Where projects overlap, the newest publication wins cell by cell.
  `ref_3dep_project_id.tif` records which project supplied each cell.

## 4. GEM-15: datum and resampling

GEM-15 and 3DEP differ in both the horizontal frame and the vertical datum:

| Step | Operation | Magnitude at Fayetteville |
|---|---|---|
| EGM2008 height → WGS 84 ellipsoid | + N(EGM2008), grid `us_nga_egm08_25` | geoid undulation |
| WGS 84 (G1762) → NAD83(2011) | 14-parameter Helmert via ITRF2008, epoch 2023.5 | **≈ 1.2 m horizontal, ≈ 1.15 m vertical** |
| NAD83(2011) ellipsoid → NAVD88 | − N(GEOID18), grid `us_noaa_g2018u0` | hybrid geoid |

Asked to convert `EPSG:32615+3855` to `EPSG:26915+5703`, PROJ's default
picks a route through GEOID03 and a WGS 84 → NAD83 step accurate only to
about 2 m. If a grid is missing it falls back to a zero-shift "ballpark"
transformation without raising an error. This code therefore builds each step
explicitly, refuses ballpark operations, and stops with instructions if a grid
is unavailable. The exact PROJ pipelines used are saved in `run_metadata.json`.

How the corrections are applied:

- **Vertical.** Every step is additive in height, so the code computes the
  offset H(NAVD88) − H(EGM2008) on a coarse lattice (every 32 cells, about
  480 m) and interpolates it bilinearly. The offset varies smoothly at that
  scale.
- **Horizontal.** For each block the WGS 84 → NAD83(2011) shift is computed
  at the block centre. GEM-15 is then resampled onto the grid's WGS 84 twin
  projection with that offset, so each output cell takes the GEM-15 value at
  the correct ground location.
- **Resampling.** Bilinear, matching Google's own STAC example.

## 5. Strata

| Stratum | WorldCover classes (default) |
|---|---|
| NVA (non-vegetated) | 30 grassland, 40 cropland, 50 built-up, 60 bare/sparse |
| VVA (vegetated) | 10 tree cover, 20 shrubland, 90 herbaceous wetland |
| excluded | 80 water, 70 snow/ice, 95 mangrove, 100 moss/lichen |

Land cover is resampled to 15 m by majority (mode). **Slope** is computed from
the 3DEP 15 m surface and binned into 0–5°, 5–10°, 10–20° and > 20° classes.

## 6. Statistics

Error is defined as e = GEM-15 − 3DEP (positive means GEM-15 is higher).

- **Main measure.** RMSE, reported separately for open (non-vegetated, `NVA`
  in the files) and vegetated (`VVA`) ground.
- **Additional metrics.** Mean error (bias), standard deviation, NMAD =
  1.4826 · median(|e − median(e)|), LE90 (90th percentile of |e|), and the
  5th and 95th percentiles. These describe the shape of the distribution and
  match the metrics in the GEM-15 paper.
- **Full-raster statistics.** Computed for every valid cell by streaming
  1 cm histograms. Totals and RMSE are exact; quantiles are accurate to 1 cm.
- **Checkpoint statistics.** A stratified random sample with an equal number
  of points on open and vegetated ground (at least 30 each). Points are taken
  only from cells whose 3 × 3 neighbourhood is one land cover, and they are
  thinned to a minimum spacing. Each RMSE gets a bootstrap 95% confidence
  interval. The sample is reproducible from the seed in the config.
- **Ground control tier (optional).** Surveyed NAVD88 points are compared
  with 3DEP at 1 m (bilinear), 3DEP at 15 m, and GEM-15. This validates the
  reference surface independently.

## 6a. Change flags

Heights can differ because the ground changed between GEM-15's imagery
(2022–2024) and the lidar flight, not because GEM-15 is wrong. A checkpoint is
flagged when |e − median| > k · NMAD within its stratum (k = 3 by default).
Flags are candidates only. Each one is listed, worst first, in
`checkpoints_review.csv`, where it can be confirmed (`exclude`) or rejected
(`keep`) after a look at imagery. Flags that have not been reviewed are
excluded and labelled as unreviewed. Checkpoint statistics are always
reported both with and without the excluded points, so nothing is dropped
silently.

## 6b. Co-registration

A horizontal offset s between the two surfaces produces height differences
that depend on terrain slope and aspect: dh ≈ ∇z · s + c (Nuth & Kääb, 2011).
The code solves for s and c by least squares on the 3DEP gradient components.
It uses non-vegetated cells on 2–45° slopes (up to 300,000), trims gross
outliers at 3 × NMAD on each pass, and iterates with GEM-15 resampled at the
current shift until the update is below 0.01 cell.

- **What is reported:** the displacement of GEM-15 relative to 3DEP (east and
  north, in metres), its standard error, and NVA/VVA statistics before and
  after removing the shift.
- **When it counts as meaningful:** only when it exceeds three standard errors
  and 10% of a cell (1.5 m).
- **When it is not estimated:** if the slopes in the area face too few
  directions to separate a shift from a vertical bias, the code says so
  instead of returning a number.

## 7. Wording of results

The checkpoints are cells of a lidar reference surface, not independent
survey points. Results should therefore be described as how closely GEM-15
agrees with 3DEP lidar, not as a certified accuracy. `REPORT.md` writes its
summary in that form.

## 8. Known limitations

- **Time gap.** Data dates differ (3DEP project years versus GEM-15 imagery
  through 2024). New construction, quarries and ponds show up as error. Mask
  them, or report them as change.
- **Coarse land cover.** WorldCover at 10 m is coarse for narrow features
  such as road corridors and riparian strips. The homogeneity filter limits
  this for checkpoints but not for full-raster statistics.
- **Single epoch.** The WGS 84 → NAD83(2011) shift is evaluated at one epoch
  (`gem15.epoch`). At Fayetteville the horizontal part drifts about 1 cm per
  year, and the vertical part changes by about 1 cm between 2010 and 2023.5,
  which is negligible at 15 m.

## References

- Batchu, V. V., et al. (2026). GEM-15: Global surface and terrain elevation models (15 meters) from sub-meter optical stereo imagery. EarthArXiv. doi:10.31223/X55N75
- Elkhrachy, I. (2026). EarthArXiv. doi:10.31223/X5DV5N
- Höhle, J., & Höhle, M. (2009). Accuracy assessment of digital elevation models by means of robust statistical methods. ISPRS J. Photogramm. Remote Sens., 64(4), 398–406.
- Nuth, C., & Kääb, A. (2011). Co-registration and bias corrections of satellite elevation data sets for quantifying glacier thickness change. The Cryosphere, 5, 271–290. doi:10.5194/tc-5-271-2011
- Zanaga, D., et al. (2022). ESA WorldCover 10 m 2021 v200. doi:10.5281/zenodo.7254221
