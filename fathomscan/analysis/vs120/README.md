# VS120 comparison (E1), scored 8 Dec 2026

Data on gpu10, `G:\12.3.2026` (one fully automatic 10x scan per slide; slide labels 2-5 = FathomScan's B1-B4) and
`G:\12.3.2026\Z Stacks` (+ `Missing Images`): 25-plane z-stacks, +-12 um in 1 um, 3 channels, 3/10/20 ms.
Work files on gpu10 in `C:\Users\gpurunner\vs120_work`. The scripts here ran on gpu10 (Fiji's Java + Bio-Formats via
Jython for reading; numpy venv `C:\Users\gpurunner\vs120-venv`); the figure script runs on the paper venv.

Order: `vsimeta.py` (metadata) -> `vsiexport.py jobs_half.txt` (half-resolution pyramid level, 1.29 um/px) ->
`vs120_locate.py` (stack within scan) -> `vs120_focus.py` (blocks, local shifts) -> `vs120_sharp.py` (sharpness
reached) -> `vs120_seamgrid.py` / `vs120_ygrid_tissue.py` (tile layout) -> `vs120_seams.py` -> `vs120_fig.py`.

## Data notes
- The "Slide 2 Image 1" stack reads only as `Image_Overview.vsi` beside `_Image_Overview_` (copy on gpu10 in
  `C:\Users\gpurunner\vs120_s2check`).
- Slide 4 was stacked twice on the same section (stacks S4_a, 4 Dec, and S4_c, 7 Dec), so it has two distinct
  sections. S4_a is out of focus over its whole range and is left out.
- Several first-attempt stacks in `Z Stacks` are empty (0-byte .ets); the reruns are in `Missing Images`.

## Results
**Time** (VS-ASW's recorded scanning time: label + overview + 10x scan with its focus map), slides 1-4:
28.3, 26.6, 28.9, 20.4 min = 104 min. FathomScan (start to stitched files, 1 Dec): 8.6, 7.9, 9.5, 5.8 min = 31.7 min.
3.3-fold. Wall clock on the VS120, first overview to last file: 121 min (3.8-fold), including an 11-min gap between
the overviews and the first scan.

**Focus** (sharpness reached = scan's Brenner over the best plane of its own z-stack, per 0.49-mm tissue block):
VS120 median 68.2% (95% CI 66.6-69.5), >=95% in 7.6% of 844 blocks; FathomScan (tenx_vs120_stacks.json) median 99.8%, >=95% in
98% of 516 fields. Robust to cut-offs (medians 63-69%, >=95% in 2-8%). In 28.0% of VS120 blocks the stack's sharpest
plane was at a stack end (the +-12 um stacks do not bracket focus), so the VS120's figure is an upper bound. Where the
stack brackets focus (608 blocks), 30.9% of blocks were within the VS120's depth of field (+-2.24 um; median defocus 5 um), against
83% for FathomScan (+-1.9 um).

**Seam brightness** (delivered image, mean log ratio of 4-px strips either side of each seam on tissue; control =
lines midway between seams): median |step| 3.3 / 3.4 / 4.5% at 385 / 473 / 568 nm (about 6,900 seam segments per
channel) against 1.8 / 0.9 / 1.5% at control lines. Slide 3's horizontal seams were not located and are left out.
Not the same measure as Fig. 5i (overlaps); to compare, run the same delivered-image measure on FathomScan's stitched
images of B1-B4.

**Seam placement** (each side of a seam located in the in-focus plane of a z-stack, an independent acquisition after
a reload; only the three stacks whose control lines read <= 1.2 um, S2_b, S5_b and S5_c): median 1.52 um (IQR
0.97-2.46, n = 237) against a method floor of 0.89 um (n = 253) at control lines. FathomScan 0.21 um (Fig. 5h, seam
reference frames, a different reference).

**Like-for-like focus (Extended Data Fig. 10e; `vs120_truth.py`, `../../fig_vs120_focus.py`)**: the VS120's autofocus
(the centre of each z-stack, run for the stack, separately from the scan) against FathomScan's scan, same truth rules
(four-measure consensus, Brenner contrast >= 1.5, 3 within 6 um), errors beyond 12 um counted at the ends for both.
Median |error| 0.92 um (FathomScan, 516 fields) against 11.0 um (VS120, 283 blocks, 131 beyond 12); 95% CIs by
hierarchical bootstrap, slides then fields/blocks: 0.72-1.04 and 9.0 to beyond 12. Mann-Whitney P = 3.8e-114.
