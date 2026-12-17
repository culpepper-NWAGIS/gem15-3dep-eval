# How does GEM-15 compare with lidar? — fayetteville_pilot

_Generated 2026-12-17T14:32 by demeval 0.1.0_

## Area and data

- AOI: bbox (119.9 km², buffer 0 m)
- Grid: EPSG:6344, 15.0 m, 730 × 749 cells
- GEM-15 items: gem-15_wm95s36
- Lidar reference (share of valid 15 m cells): AR_Western_B24 [OPR] 100.0%; AR_R6_WashingtonCO_2015 [1m] 0.0%. Where projects overlap, the newest is used; older ones only fill gaps.
- Datum: EGM2008 → NAVD88 (GEOID18), WGS 84 (G1762) → NAD83(2011) at epoch 2023.5

## Summary

This investigation compares the GEM-15 v1.1 `dtm` (Google's near-global 15 m elevation model) with a USGS 3DEP lidar bare-earth surface, to see how closely a freely available worldwide dataset matches high-quality local lidar. Over every valid 15 m cell, GEM-15 differs from the lidar by 0.72 m RMSE on open ground and 1.01 m under vegetation; the typical difference (NMAD) is 0.44 m and 0.76 m, with GEM-15 sitting 0.24 m below the lidar on open ground. At 150 + 150 randomly placed checkpoints the RMSE is 94 cm (n = 150) on open ground and 104 cm (n = 150) under vegetation. Setting aside 6 checkpoint(s) where the ground itself changed between the two acquisitions (reviewed: 6 excluded, 11 kept), the checkpoint RMSE is 60 cm (n = 144) on open ground and 104 cm (n = 150) under vegetation.

_`dsm` is a surface model (canopy, buildings). Against a bare-earth reference its "error" under trees is mostly vegetation height, so it is reported for information only._

## Stratified random checkpoints

| band | cover | n | mean_m | std_m | rmse_m | median_m | nmad_m | le90_m | p05_m | p95_m | rmse_ci95_lo_m | rmse_ci95_hi_m |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dtm | All | 300 | -0.182 | 0.974 | 0.989 | -0.216 | 0.549 | 1.516 | -1.518 | 1.454 | 0.833 | 1.15 |
| dtm | Open ground | 150 | -0.282 | 0.899 | 0.939 | -0.241 | 0.43 | 0.974 | -1.231 | 0.691 | 0.685 | 1.202 |
| dtm | Vegetated | 150 | -0.081 | 1.037 | 1.036 | -0.171 | 0.781 | 1.614 | -1.604 | 1.616 | 0.87 | 1.232 |
| dsm | All | 300 | 3.345 | 4.699 | 5.761 | 1.132 | 2.234 | 11.341 | -0.647 | 12.843 | 5.049 | 6.438 |
| dsm | Open ground | 150 | 0.645 | 2.032 | 2.125 | 0.097 | 0.584 | 2.948 | -0.772 | 4.983 | 1.402 | 2.781 |
| dsm | Vegetated | 150 | 6.045 | 5.049 | 7.865 | 4.441 | 4.742 | 12.699 | 0.449 | 15.124 | 7.035 | 8.765 |

## Change flags (checkpoints)

Open ground = non-vegetated land cover (grass, crops, built-up, bare); Vegetated = trees, shrubs, wetland.

17 checkpoint(s) have errors more than 3 × NMAD from the median of their stratum and are flagged as possible terrain change. Basis: reviewed: 6 excluded, 11 kept. Review them in `checkpoints_review.csv` (open `checkpoints_flagged.gpkg` over imagery in QGIS) and set `decision` to `exclude` or `keep`; the next run uses those decisions.

| band | cover | set | n | n_excluded | mean_m | rmse_m | nmad_m | rmse_ci95_lo_m | rmse_ci95_hi_m |
|---|---|---|---|---|---|---|---|---|---|
| dtm | All | all checkpoints | 300 | 0 | -0.182 | 0.989 | 0.549 | 0.833 | 1.15 |
| dtm | All | excluding flagged | 294 | 6 | -0.16 | 0.85 | 0.542 | 0.738 | 0.974 |
| dtm | Open ground | all checkpoints | 150 | 0 | -0.282 | 0.939 | 0.43 | 0.685 | 1.202 |
| dtm | Open ground | excluding flagged | 144 | 6 | -0.242 | 0.598 | 0.42 | 0.501 | 0.698 |
| dtm | Vegetated | all checkpoints | 150 | 0 | -0.081 | 1.036 | 0.781 | 0.87 | 1.232 |
| dtm | Vegetated | excluding flagged | 150 | 0 | -0.081 | 1.036 | 0.781 | 0.87 | 1.232 |

## Horizontal alignment (co-registration)

Estimated from 108,884 non-vegetated cells on 2–45° slopes (gradient least squares after Nuth & Kääb, 2011; 3 iterations). GEM-15 `dtm` sits **0.69 m east and 1.07 m south** of the 3DEP surface (total 1.27 m, ± 0.03 m E, ± 0.03 m N; direction 147°), with a vertical bias of -0.24 m. The offset is statistically detectable but small: under 10% of a 15 m cell (1.5 m), and removing it barely changes the error statistics (below). The growth of error with slope is therefore mainly the effect of 15 m resolution on steep terrain, not misalignment.

| cover | set | n | mean_m | rmse_m | nmad_m | le90_m |
|---|---|---|---|---|---|---|
| Open ground | as delivered | 261990 | -0.242 | 0.719 | 0.442 | 1.043 |
| Open ground | after shift | 261684 | -0.242 | 0.717 | 0.439 | 1.039 |
| Vegetated | as delivered | 269008 | -0.117 | 1.014 | 0.762 | 1.613 |
| Vegetated | after shift | 268358 | -0.104 | 1.019 | 0.764 | 1.619 |

## Every valid 15 m cell (all slopes)

| band | cover | n | mean_m | std_m | rmse_m | median_m | nmad_m | le90_m | p05_m | p95_m |
|---|---|---|---|---|---|---|---|---|---|---|
| dsm | All | 530998 | 3.076 | 4.436 | 5.398 | 1.13 | 1.979 | 10.185 | -0.582 | 13.041 |
| dsm | Open ground | 261990 | 0.671 | 1.98 | 2.091 | 0.137 | 0.678 | 2.415 | -0.815 | 4.18 |
| dsm | Vegetated | 269008 | 5.418 | 4.89 | 7.298 | 3.799 | 4.335 | 12.875 | 0.115 | 14.992 |
| dtm | All | 530998 | -0.178 | 0.862 | 0.881 | -0.189 | 0.572 | 1.355 | -1.471 | 1.171 |
| dtm | Open ground | 261990 | -0.242 | 0.677 | 0.719 | -0.218 | 0.441 | 1.045 | -1.232 | 0.668 |
| dtm | Vegetated | 269008 | -0.117 | 1.007 | 1.014 | -0.138 | 0.76 | 1.615 | -1.675 | 1.528 |

## By slope class

| band | cover | slope | n | mean_m | rmse_m | nmad_m |
|---|---|---|---|---|---|---|
| dsm | Open ground | 0-5 deg | 232413 | 0.598 | 1.919 | 0.631 |
| dsm | Open ground | 5-10 deg | 25554 | 1.17 | 2.988 | 1.145 |
| dsm | Open ground | 10-20 deg | 3849 | 1.738 | 3.876 | 1.74 |
| dsm | Open ground | 20-90 deg | 174 | 2.376 | 4.452 | 1.95 |
| dsm | Vegetated | 0-5 deg | 143770 | 3.832 | 5.527 | 2.66 |
| dsm | Vegetated | 5-10 deg | 79294 | 6.191 | 7.86 | 5.122 |
| dsm | Vegetated | 10-20 deg | 42631 | 8.89 | 10.329 | 6.293 |
| dsm | Vegetated | 20-90 deg | 3313 | 11.044 | 12.17 | 5.135 |
| dtm | Open ground | 0-5 deg | 232413 | -0.239 | 0.651 | 0.414 |
| dtm | Open ground | 5-10 deg | 25554 | -0.253 | 1.022 | 0.758 |
| dtm | Open ground | 10-20 deg | 3849 | -0.32 | 1.514 | 1.12 |
| dtm | Open ground | 20-90 deg | 174 | -0.139 | 2.773 | 1.401 |
| dtm | Vegetated | 0-5 deg | 143770 | -0.106 | 0.747 | 0.583 |
| dtm | Vegetated | 5-10 deg | 79294 | -0.124 | 1.117 | 0.961 |
| dtm | Vegetated | 10-20 deg | 42631 | -0.144 | 1.412 | 1.266 |
| dtm | Vegetated | 20-90 deg | 3313 | -0.035 | 1.934 | 1.793 |

## Ground control QC (surveyed points, NAVD88)

| surface | n | mean_m | std_m | rmse_m | nmad_m | min_m | max_m |
|---|---|---|---|---|---|---|---|
| 3dep_1m | 7 | 0.032 | 0.074 | 0.076 | 0.078 | -0.054 | 0.138 |
| 3dep_15m | 7 | -0.042 | 0.299 | 0.28 | 0.114 | -0.612 | 0.349 |
| gem15_dtm | 7 | 0.013 | 0.663 | 0.614 | 0.498 | -0.771 | 1.216 |
| gem15_dsm | 7 | 0.184 | 0.669 | 0.646 | 0.494 | -0.415 | 1.469 |

_7 surveyed points: a quality check on the lidar reference and a spot check of GEM-15, too few to stand alone as an accuracy sample. Compare `3dep_1m` to the survey first: if it agrees within a few cm, the lidar reference is confirmed at these sites._

## Figures

![histograms](fig_error_histograms.png)

![slope](fig_rmse_by_slope.png)

![map_dtm](fig_map_dtm.png)

![map_dsm](fig_map_dsm.png)

## Caveats

- 3DEP is a reference surface, not independent surveyed checkpoints; its own error (typically ≤ 10 cm on open ground for QL1/QL2 lidar) is small next to a 15 m satellite product but not zero.
- GEM-15 is labelled experimental by Google; results apply to version 1.1 only.
- Imagery dates differ (GEM-15 stereo through 2024; 3DEP per project). Real change (construction, quarries, ponds) shows up as error.
- Land cover is ESA WorldCover 2021 at 10 m, reduced to 15 m by majority.
