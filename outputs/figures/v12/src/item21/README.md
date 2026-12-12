# 21. Predicted uncertainty against actual error (new Fig. 2c)

Done 4 Dec 2026 on gpu11 (RTX 5090) by the manuscript text session, at Ryoma's request. Read-only: nothing was
trained and nothing in DEPTH changed.

**One line:** the predicted scale *b* tracks the actual error. Spearman's ρ per cell is 0.63 on the Allen test split
and 0.38 on the damage benchmark; the median actual error in the lowest / middle / highest of 20 bins of *b* is
75 / 123 / 311 µm (Allen test) and 142 / 170 / 471 µm (damage benchmark). Per section on DeepSlice's ground truth,
mean *b* against the placement error has ρ = 0.56, and 9 of the 16 worst sections (56%) are among the 16 with the
highest mean *b*.

## What was run

- **Model:** the released coordinate network's float weights, `runs/curve_d3t_rim/swa.pt` (the weight average DEPTH
  ships), in torch in the training environment (`envs\secreg`: Python 3.11, torch 2.11.0+cu128).
  **Not the shipped int8 ONNX file.** *b* is `exp(clip(log_b, 1, 9))` in µm, as the loss and the fit use it.
- **Code:** repo commit `206b628` (the commit behind `curve_d3t_rim`, as in item 20), extracted to
  `E:\section_registration_model\work\abl12\code`. The two scripts are in `code/` here:
  `item21_uncertainty.py` (the runs) and `item21_summary.py` (the tables).
- **Error per cell:** the Euclidean distance between the predicted and the true CCF coordinate of a 100-µm cell, µm.

## Per cell

| | Allen test split | Damage benchmark |
|---|---|---|
| Images | 1,932 in the split; **1,635 used** | 315 images × 7 types = 2,205 |
| Cells | 6,816,248; file holds 2,000,000 (uniform subsample, seed 0) | 7,819,263; file holds 2,000,000 |
| Spearman ρ, cells | 0.63 | 0.38 |
| Spearman ρ, per-image medians | 0.77 | 0.52 |
| Median of error / *b* | 1.00 | 0.96 |
| Share of cells with error < *b* | 49.8% | 52.8% |

Binned medians (20 bins of *b* with equal counts; all 20 in `binned.csv`, with quartiles):

| Bin | Allen: *b* | Allen: error (25th–75th) | Damage: *b* | Damage: error (25th–75th) |
|---|---|---|---|---|
| 1 | 71 | 75 (53–102) | 102 | 142 (92–211) |
| 5 | 88 | 88 (62–119) | 150 | 156 (108–218) |
| 10 | 120 | 123 (86–166) | 189 | 170 (120–237) |
| 15 | 192 | 183 (126–264) | 235 | 205 (144–287) |
| 20 | 271 | 311 (202–510) | 472 | 471 (299–837) |

- **Allen test split:** canvas shards `allen_canvas_v1/allen_test_*.npz`, labels in the face-up convention, one
  forward pass per image with no test-time augmentation, as the trainer's own evaluation.
  - The trainer's label cleaning (`--clean-allen 0.25`) is applied, as the loss sees it: background cells lose their
    label and 297 sections with more than 25% of labelled cells outside the brain are left out of the cell file.
    `images_allen_test.csv` lists all 1,932 with `kept_by_label_cleaning`.
- **Damage benchmark:** the benchmark's own images (`tools/eval_damage_gt.damage`, same seeds), placed by the
  research pipeline (label-free pixel size, upright turn). Each canvas cell whose centre falls on a scored pixel
  (inside the brain by the experts' mean) is compared with that pixel's true point; mirrored pieces are compared face
  up, as the benchmark scores them.
  - **The truth here is the experts' mean anchoring, not an exact label.** The experts differ from their mean by
    about 80 µm, so part of the error at low *b* is the reference's, which is why the lowest bins sit above *b*.
  - ρ by damage type is 0.33–0.41 (`summary.json`); median *b* and median error rise together for the wedge type
    (226 and 225 µm against 189 and 183 µm intact).

## Per section (DeepSlice's ground truth, 7 brains, 315 sections)

`per_section_b.csv`: mean and median *b* over each section's tissue cells, beside `err_depth_0_3_0` from
`02_fig4d_errors/per_section_errors.csv` (keys `series_id`, `section_id`; all 315 matched).

| | mean *b* | median *b* |
|---|---|---|
| Spearman ρ against the placement error (item 02) | 0.56 | 0.55 |
| Worst 10% by error (16 sections) that are in the top 10% by *b* | 9 of 16 (56%) | 9 of 16 (56%) |
| Median error, the 16 sections with the highest *b* | 379 µm | 370 µm |
| Median error, the other sections | 151 µm | 152 µm |

- *b* is from the research pipeline's single-section placement of each image (float weights), while the error column
  is item 02's (the shipped package with the series step). The file also holds the research pipeline's own error for
  the same placement (`err_research_pipeline_single_section`); against it ρ is 0.53.

## Files

- `cells_allen_test.npz`, `cells_damage.npz`: `b`, `err` (float32), `image_id` (row of the matching `images_*.csv`),
  `n_cells_before_subsampling`; the damage file also `damage_type` (index into `damage_type_names`).
- `images_allen_test.csv`, `images_damage.csv`: one row per image (the request's `images.csv`, one per set).
- `binned.csv`: one block per set (`allen_test`, `damage`, and `damage:<type>` for each of the seven types).
- `per_section_b.csv` (joined) and `per_section_b_raw.csv` (before the join).
- `summary.json`: every number above.

## Uncertain or different from the request

- Float weights in torch, not the shipped int8 network (above). The per-section join mixes the two.
- The Allen cell file leaves out the 297 sections the trainer's cleaning rejects. Say if the figure should use all
  1,932; the per-image table has them.
- Cells are subsampled to 2 M per set, as the request allows.
- For the manuscript: these results support "the uncertainty tracks the error". On the damage benchmark the
  correlation per cell is moderate (0.38), so "shows where a placement should not be trusted" is better supported by
  the per-section result (the highest-*b* sections err 2.5 times more) than by single cells.
