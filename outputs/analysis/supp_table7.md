## Supplementary Table 7 | Focus strategies replayed on the saved z-stacks of the example slide

| Strategy | Focus time per field, modelled (s) | In depth of field [95% CI] | Median error [95% CI] (µm) | 90th pct. (µm) | Fields: learned / verified / trusted |
|---|---|---|---|---|---|
| FathomScan (twin, default) | 0.121 | 87.0% [80.6, 93.5] | 1.8 [1.4, 2.8] | 10.9 | 1 / 47 / 60 |
| verify every field (twin) | 0.268 | 100.0% [100.0, 100.0] | 0.9 [0.7, 1.0] | 2.1 | 1 / 107 / 0 |
| full sweep every field | 0.277 | 85.2% [77.8, 91.7] | 1.9 [1.7, 2.1] | 13.4 | 0 / 108 (full sweeps) / 0 |
| one height (central field) | 0.005 | 29.6% [21.3, 38.0] | 17.0 [13.4, 22.1] | 37.0 | – (interpolated) |
| focus map 2x2 | 0.019 | 68.5% [59.3, 76.9] | 8.1 [6.6, 9.3] | 15.1 | – (interpolated) |
| focus map 3x3 | 0.044 | 75.0% [66.7, 83.3] | 5.9 [4.2, 7.3] | 12.8 | – (interpolated) |
| focus map 4x4 | 0.078 | 86.1% [79.6, 91.7] | 3.8 [2.9, 4.6] | 10.9 | – (interpolated) |
| focus map 5x5 | 0.122 | 84.3% [77.8, 90.7] | 4.3 [3.4, 5.5] | 11.5 | – (interpolated) |
| focus map 6x6 | 0.175 | 86.1% [79.6, 92.6] | 3.5 [2.3, 4.2] | 11.0 | – (interpolated) |
| trust, tol 1 um, audit every 1 | 0.226 | 98.1% [95.4, 100.0] | 1.0 [0.8, 1.1] | 4.1 | 1 / 90 / 17 |
| trust, tol 1 um, audit every 2 | 0.247 | 99.1% [97.2, 100.0] | 0.7 [0.6, 0.9] | 2.7 | 1 / 99 / 8 |
| trust, tol 1 um, audit every 4 | 0.177 | 92.6% [87.0, 97.2] | 1.1 [0.9, 1.5] | 8.2 | 1 / 71 / 36 |
| trust, tol 2 um, audit every 1 | 0.195 | 97.2% [93.5, 100.0] | 1.0 [0.7, 1.3] | 5.6 | 1 / 77 / 30 |
| trust, tol 2 um, audit every 2 | 0.193 | 95.4% [90.7, 99.1] | 1.1 [1.0, 1.5] | 6.6 | 1 / 77 / 30 |
| trust, tol 2 um, audit every 4 | 0.170 | 95.4% [91.7, 99.1] | 1.3 [0.9, 1.8] | 6.4 | 1 / 66 / 41 |
| trust, tol 3 um, audit every 1 | 0.194 | 99.1% [97.2, 100.0] | 1.1 [0.9, 1.4] | 5.8 | 1 / 76 / 31 |
| trust, tol 3 um, audit every 2 | 0.147 | 95.4% [90.7, 99.1] | 1.6 [1.2, 2.2] | 6.9 | 1 / 57 / 50 |
| trust, tol 3 um, audit every 4 | 0.109 | 88.9% [83.3, 94.4] | 1.9 [1.3, 2.9] | 10.6 | 1 / 42 / 65 |
| trust, tol 4 um, audit every 1 | 0.191 | 99.1% [97.2, 100.0] | 1.1 [0.8, 1.3] | 5.8 | 1 / 75 / 32 |
| trust, tol 4 um, audit every 2 | 0.152 | 96.3% [92.6, 99.1] | 1.6 [1.2, 2.0] | 6.7 | 1 / 59 / 48 |
| trust, tol 6 um, audit every 1 | 0.174 | 95.4% [90.7, 99.1] | 1.2 [0.9, 1.7] | 5.8 | 1 / 68 / 39 |
| trust, tol 6 um, audit every 2 | 0.124 | 92.6% [87.0, 97.2] | 1.8 [1.3, 2.6] | 8.8 | 1 / 48 / 59 |
| trust, tol 6 um, audit every 4 | 0.124 | 85.2% [77.8, 90.7] | 1.7 [1.2, 3.0] | 13.1 | 1 / 47 / 60 |

Replay of FathomScan's own focus code (release a60b176) on saved 15-ms z-stacks of all 108 fields (±51 µm, 3-µm steps), in the scan's order; ground truth, the consensus of four focus measures; depth of field ±10 µm; CIs by bootstrap over fields (2,000 resamples). Times modelled as 73 ms per sweep frame plus 30 ms per sweep and 0.13 s of travel per focus-map point; on the instrument the default strategy measured 0.18 s per field against a modelled 0.12 s. 'Trust, tol t µm, audit every n': trust tolerance t and n trusted fields between audits (default 4 µm, 4). Full sweeps are limited to the saved ±51 µm, which understates the full-sweep strategy. Instrument values for comparison: laser lock plus offset 25% at 3.05 s per field; default strategy 88.6% [83.0, 93.5] (three runs).
