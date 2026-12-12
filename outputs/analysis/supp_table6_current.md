## Supplementary Table 6 | Time against area, released code

| Run | Fields | Area (mm²) | Scan (s) | To stitched files (s) | After the last field (s) | Scan per field (s) | Trusted fields | Laser locks | In depth of field |
|---|---|---|---|---|---|---|---|---|---|
| ws_cur1 | 168 | 1272 | 116 | 120 | 4 | 0.69 | 62 | 5 | 91.7% (87.3–95.5), n = 157 |
| ws_cur2 | 168 | 1272 | 127 | 146 | 19 | 0.76 | 55 | 6 | 89.8% (84.7–94.3), n = 157 |
| cur_size1_a | 1 | 9 | 2 | 4 | 2 | 2.00 | 0 | 0 | – |
| cur_size4_a | 4 | 33 | 3 | 6 | 3 | 0.75 | 0 | 0 | – |
| cur_size12_a | 12 | 97 | 8 | 11 | 3 | 0.67 | 1 | 0 | – |
| cur_size40_a | 40 | 320 | 24 | 27 | 3 | 0.60 | 10 | 0 | – |
| cur_size108_a | 108 | 791 | 61 | 75 | 14 | 0.56 | 37 | 0 | – |
| cur_size1_b | 1 | 9 | 2 | 4 | 2 | 2.00 | 0 | 0 | – |
| cur_size4_b | 4 | 33 | 3 | 6 | 3 | 0.75 | 0 | 0 | – |
| cur_size12_b | 12 | 97 | 8 | 13 | 5 | 0.67 | 1 | 0 | – |
| cur_size40_b | 40 | 320 | 26 | 35 | 9 | 0.65 | 5 | 0 | – |
| cur_size108_b | 108 | 791 | 61 | 78 | 17 | 0.56 | 38 | 0 | – |

FathomScan 85838e1 at its default settings (Fast: 2 × 2 binning; 4, 10 and 20 ms at 385, 473 and 568 nm; audit after every trusted field; laser autofocus for the first fields and recovery), 2 October 2026, focus put on the tissue before each scan. ws_cur1/2: the whole slide; cur_size: regions centred on the slide. Least squares over the 12 scans: 1.9 s + 0.753 s per field from Start to stitched files (r.m.s. residual 6.6 s). In depth of field: fields within ±10 µm of the Brenner best plane of the z-stack ground truth taken after the series (truth_ws_cur_385; whole-slide grid only; 95% bootstrap CI). Earlier versions: Supplementary Table 6 of draft 1 (release 61b3fb2).
