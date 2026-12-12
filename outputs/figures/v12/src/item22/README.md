# 22. Ablations: no generated damage, and a single-plane head (new Fig. 3b)

Done 4 Dec 2026 on gpu11 (RTX 5090) by the manuscript text session, at Ryoma's request. Two new trainings; nothing in
the released model, its scoring or the repo changed, and nothing is committed.

**One line:** both choices matter. Without the generated damage the network errs 4.5–11 times more on every damage
type but tears and holes (958–2,269 µm against 187–214 µm), while intact sections lose about 30 µm. A head that
regresses one placement per image fails on sections in separate pieces (3,764–4,255 µm against 192–204 µm) and
copes with a lone hemisphere or a wedge.

## Median error (µm), all three scored the same way

| | Released (`curve_d3t_rim`) | `abl_nodamage` | `abl_oneplane` |
|---|---|---|---|
| **DeepSlice's ground truth** (315 sections): median / mean / 90th percentile | 172 / 233 / 337 | 204 / 260 / 366 | 218 / 350 / 369 |
| **Damage benchmark** (314 images per type), intact | 170 | 203 | 213 |
| hemispheres apart | 192 | 958 | 4,255 |
| four pieces | 194 | 1,148 | 4,078 |
| one hemisphere | 187 | 1,133 | 232 |
| wedge | 214 | 969 | 293 |
| tears and holes | 166 | 251 | 203 |
| combined | 204 | 2,269 | 3,764 |

Benchmark columns are per piece (each pixel through the fit of the piece it lies in). The one-placement-per-image
columns are in the files. Every difference from the released network is significant (paired Wilcoxon signed-rank,
p < 10⁻¹¹ for all 16 comparisons; `paired_comparisons.csv` has n, the ratio of medians, the paired median difference
and the share of images where the ablation is worse).

**The released column here is not the paper's.** The paper quotes the shipped int8 package in FathomScan's
environment (155.5 µm on the ground truth; 167 / 184 / 192 µm on the benchmark). An ablation checkpoint cannot be run
that way without exporting it as a package, so all three were scored with the research pipeline in torch: the float
weight average, one image at a time, label-free pixel size, upright turn, no series step
(`tools/eval_deepslice_gt.place` at repo commit `206b628`; `code/abl_score.py`). The comparison across the three
columns is like for like. Do not mix these columns with the package's numbers.

- In particular the released network's **one placement per image** on split sections is 1,137–1,219 µm here, against
  405–488 µm from the package (the package fits the single plane differently). Use the package's numbers for that
  claim, as the paper does.
- By brain (ground truth medians): the no-damage run is worse on all 7 brains but one (GLT1a, 164 against 160); the
  single-plane run is worse on 4 of 7 and much worse on one (bAmyloid, 299 against 152).

## The two runs

Both use the released recipe exactly (`curve_d3t_rim`'s `args.json`: ConvNeXt-T from the DINOv3 weights, 60,000
steps, batch 24, learning rate 3 × 10⁻⁴, 1,000 warm-up steps, cosine decay, seed 0, 25% Allen sections per batch,
the same Allen shards and cleaning) and the released averaging rule (steps 20k, 30k, 40k, 50k, 60k, fixed
beforehand). No checkpoint was chosen on any set. Code: repo commit `206b628` (the commit behind `curve_d3t_rim`),
extracted to `E:\section_registration_model\work\abl12\code`, with the switches of `code/abl_patch.py` added.

**`abl_nodamage`** (2.8 GPU-hours, sharing the GPU):
- **Synthetic sections:** a new cache `data\synth_v2_nodamage`, same preset (v2), seeds and counts (42,000 train,
  1,000 val) as `synth_v2`, with these switched off: split at the midline, bulbs apart, bulbs off the cortex (so no
  piece is moved, turned, mirrored or dropped), the fragment cut, holes, tears, edge loss, and tissue lost round the
  ventricles.
- **Real sections:** `--real-aug` with no split (so no moved, turned, mirrored or dropped pieces), holes, tears or
  edge loss.
- **Kept, because they are not damage:** the whole section's rotation and face-down mounting, shrinkage and warps,
  brain and stain variation, open ventricles, folds (a brightness band), debris, bubbles, and on real sections the
  rotation, warp, debris and rim artefacts; and the trainer's own augmentation (quarter turns, mirror, scale, shift,
  intensity). Say if any of these should count as damage.
- Validation during training was on `synth_v2`'s own (damaged) validation shards, so its curve compares with the
  release.

**`abl_oneplane`** (3.2 GPU-hours, sharing the GPU):
- The same encoder, decoder and data. The coordinates are not predicted per cell: from the pooled top features a
  small head (768 → 256 → 10) regresses the atlas point of the canvas centre and the two in-plane vectors (9 numbers)
  and one error scale *b* for the image. A cell's coordinate is the plane at that cell, and the loss is the released
  loss on those coordinates over the tissue cells (29.2 M parameters against 29.0 M).
- The dense tissue output is kept, so masks and scoring are the same.
- At test time the placement is the head's plane after the pipeline's usual shear-free and face-up conventions; the
  per-piece and per-image scores are therefore the same number.

**Not run:** the optional third run (`abl_nounc`, the dense head without *b*).

## Training curves (`validation_curves.csv`; plane error, median over sections, µm)

| Step | Released: synthetic val / Allen val | No damage | Single plane |
|---|---|---|---|
| 20,000 | 145 / 221 | 684 / 197 | 487 / 233 |
| 40,000 | 98 / 182 | 594 / 179 | 364 / 207 |
| 60,000 | 89 / 174 | 624 / 178 | 316 / 183 |

On intact Allen validation sections all three end within 10 µm of each other; the difference is on the damaged
synthetic validation set. The request asked for validation loss; the trainer logs these errors at each evaluation,
not a validation loss. The training loss every 100 steps is in each run's `log.jsonl`.

## Files

- `per_section_errors_ablations.csv`: DeepSlice's ground truth, one row per section (`series_id`, `section_id`,
  `err_released`, `err_abl_nodamage`, `err_abl_oneplane`, and each run's pixel size), keys as in
  `02_fig4d_errors/per_section_errors.csv`. `gt_summary_ablations.csv`: median, mean, 90th percentile per brain and
  overall.
- `damage_per_image_ablations.csv`: one row per image and type, `err_<run>_pieces` and `err_<run>_whole`, pieces
  found. `damage_summary_by_type_ablations.csv`. One image has no scored pixels (n = 314, as in item 03).
- `paired_comparisons.csv`, `validation_curves.csv`.
- `runs/<run>/`: `args.json`, `log.jsonl`, console log. Checkpoints and the averages are on gpu11
  (`E:\section_registration_model\runs\abl_nodamage`, `abl_oneplane`; `swa.pt` in each).
- `code/`: `abl_patch.py` (the switches, applied to the `206b628` archive), the two launchers,
  `finish_ablations.ps1` (averaging and scoring), `abl_score.py`.

## Uncertain

- One seed per run, as for the released model.
- The two trainings shared the GPU with each other and with items 21 and 23, so the GPU-hours are upper bounds.
- `synth_v2_nodamage` (about 16 GB) is still on gpu11's E: drive, which has about 45 GB free; delete it when no
  longer needed.
