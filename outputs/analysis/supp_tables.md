## Supplementary Table 4 | Repeats and the comparison of focus scores on the benchmark region

| Run | Version (focus score) | Started | Scan (s) | To stitched files (s) | Trusted | Verified (escalated) | First or learned | Error, median / 90th pct. (µm) | In depth of field | Ground truth |
|---|---|---|---|---|---|---|---|---|---|---|
| rep1 | 61b3fb2 (median block) | 18:27 | 86 | 89 | 36 | 71 (8) | 1 | 4.0 / 18.1 | 74% of 108 | 18:33 |
| rep2 | 61b3fb2 (median block) | 18:30 | 71 | 74 | 24 | 83 (4) | 1 | 5.7 / 22.7 | 68% of 108 | 18:33 |
| rep3 | 61b3fb2 (median block) | 18:31 | 71 | 73 | 28 | 79 (6) | 1 | 5.0 / 20.9 | 73% of 108 | 18:33 |
| ab_rel1 | 61b3fb2 (median block) | 22:22 | 64 | 67 | 55 | 51 (10) | 2 | 5.9 / 22.3 | 66% of 108 | 22:31 |
| ab_dev1 | ef89dae (pooled) | 22:24 | 55 | 58 | 60 | 47 (0) | 1 | 2.6 / 10.1 | 89% of 108 | 22:31 |
| ab_rel2 | 61b3fb2 (median block) | 22:25 | 61 | 65 | 52 | 55 (5) | 1 | 5.3 / 16.7 | 72% of 108 | 22:31 |
| ab_dev2 | ef89dae (pooled) | 22:27 | 55 | 65 | 60 | 47 (0) | 1 | 2.6 / 10.2 | 89% of 108 | 22:31 |
| ab_rel3 | 61b3fb2 (median block) | 22:28 | 64 | 81 | 48 | 59 (8) | 1 | 5.0 / 16.2 | 70% of 108 | 22:31 |
| ab_dev3 | ef89dae (pooled) | 22:30 | 55 | 73 | 60 | 47 (0) | 1 | 2.9 / 10.5 | 88% of 108 | 22:31 |
| cal1 | ef89dae (pooled), recalibrated | 22:47 | 57 | 60 | 57 | 45 (1) | 6 | 3.2 / 9.2 | 90% of 108 | 22:31 |

Ground truth: 108-field z-stacks at 385 nm (5 ms), ±40 µm in 2-µm steps around the median of the runs being scored, taken at 18:33 (for rep1–3) and 22:31 (for the A/B runs and cal1), scored by the Brenner measure; specimen drift across each, +0.1 and +0.5 µm (12 fields stacked again). Depth of field ±10 µm. rep1 started 185 µm from focus, and the laser seeded it. cal1, the example scan, ran after the calibration was corrected (Supplementary Table 5), on a grid within 1.5 µm of the A/B grid.

## Supplementary Table 5 | Seam placement against seam-straddling ground truth, and the calibration

| Scan | Calibration in force (field-of-view scale / Y ratio / angle) | Placement | Seams | Error, median / 90th pct. / maximum (µm) | Shared part (dy, dx), X seams / Y seams (µm) |
|---|---|---|---|---|---|
| rep3 | 0.979773 / 0.999679 / −0.06° (stored at installation, 28 Sep) | stage alone | 181 | 1.50 / 1.96 / 2.67 | (+1.08, −1.07) / (+0.67, +1.18) |
| rep3 | 0.979773 / 0.999679 / −0.06° (stored at installation, 28 Sep) | file stitched during the scan | 85 | 1.76 / 2.36 / 2.84 | (+1.10, −1.14) / (+0.66, +1.55) |
| rep3 | 0.979773 / 0.999679 / −0.06° (stored at installation, 28 Sep) | Fiji Grid/Collection | 181 | 0.28 / 0.57 / 1.42 | (+0.14, +0.14) / (+0.05, +0.07) |
| cal1 | 0.979370 / 0.999789 / −0.084° (from every seam) | stage alone | 181 | 0.58 / 1.35 / 2.19 | (−0.14, +0.12) / (+0.03, +0.19) |
| cal1 | 0.979370 / 0.999789 / −0.084° (from every seam) | file stitched during the scan | 93 | 0.60 / 1.44 / 2.06 | (−0.16, +0.25) / (−0.07, +0.31) |

Ground truth: one 385-nm frame centred on each of the scan's 192 seams (Methods); a seam is scored where both of its sides have texture. Calibration measured from every seam of nine scans of the region (18:27–22:30): field-of-view scale 0.979370 (s.d. 0.000026), Y ratio 0.999789 (s.d. 0.000025), camera angle −0.0835° (s.d. 0.0007°; from X seams −0.079°, from Y seams −0.088°). Measured again on cal1, it agreed with the calibration in force within 0.004% and 0.000°.

## Supplementary Table 6 | Time against area, and the image modes

| Run | Image mode | Fields | Area (mm²) | Scan (s) | To stitched files (s) | Scan per field (s) | Trusted fields |
|---|---|---|---|---|---|---|---|
| size1_a | Fast | 1 | 9 | 1.3 | 3 | 1.26 | 0 |
| size1_b | Fast | 1 | 9 | 1.3 | 3 | 1.27 | 0 |
| size4_a | Fast | 4 | 33 | 3.1 | 5 | 0.77 | 0 |
| size4_b | Fast | 4 | 33 | 3.5 | 6 | 0.88 | 0 |
| size12_a | Fast | 12 | 97 | 10.2 | 13 | 0.85 | 0 |
| size12_b | Fast | 12 | 97 | 10.2 | 13 | 0.85 | 0 |
| size40_a | Fast | 40 | 320 | 24.4 | 28 | 0.61 | 16 |
| size40_b | Fast | 40 | 320 | 27.3 | 30 | 0.68 | 12 |
| rep1 | Fast | 108 | 791 | 86.3 | 89 | 0.80 | 36 |
| rep2 | Fast | 108 | 791 | 71.1 | 74 | 0.66 | 24 |
| rep3 | Fast | 108 | 791 | 70.9 | 73 | 0.66 | 28 |
| mode_full | Full detail | 108 | 791 | 168.3 | 178 | 1.56 | 27 |
| mode_sensitive | Sensitive | 108 | 791 | 117.6 | 125 | 1.09 | 48 |

Release 61b3fb2 (median-block focus score), default settings; nested regions centred in the benchmark region; rep1–3 are the 108-field Fast runs. Fast: 2 × 2 binning, a quarter of the full exposures; Full detail: no binning, full exposures; Sensitive: 2 × 2 binning, full exposures (16, 40 and 80 ms). A least-squares line through the Fast runs gives 2.8 s + 0.70 s per field from Start to stitched files (r.m.s. residual 4.0 s).
