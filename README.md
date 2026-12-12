# FathomScan-DEPTH-paper

Analysis code for the paper on [FathomScan](https://github.com/ryhattori/FathomScan) and
[DEPTH](https://github.com/ryhattori/DEPTH).

It holds the analyses behind the manuscript's figures and numbers: those of DEPTH (`depth/`), those of FathomScan
(`fathomscan/`), the figure code (`figures/`) and the numerical outputs that the figures and Supplementary Table 1
read (`outputs/`). `MAP.md` gives, for every figure panel and number, the script that made it, the outputs it reads and
the command to run it.

Related repositories:

- [FathomScan](https://github.com/ryhattori/FathomScan), the acquisition software.
- [DEPTH](https://github.com/ryhattori/DEPTH), the registration software and its networks.
- [DEPTH-training](https://github.com/ryhattori/DEPTH-training), the code and configurations that trained the shipped
  networks.

## Layout

| Folder | Holds |
|---|---|
| `depth/analysis` | The scripts that made the numbers and example images for DEPTH in the paper |
| `depth/later_runs` | The ablations, the uncertainty analysis, and the test set and grouping on later FathomScan versions |
| `depth/tools` | The evaluation and data tools that the analysis scripts call, including the damage benchmark's generator |
| `depth/secreg` | The parts of the research library (geometry, synthetic generators, networks) that the scripts import |
| `depth/package` | The research version of DEPTH's placement code that the ablation scoring calls, without weights |

| `fathomscan/` | The FathomScan analyses: focus (ground truths, focus maps, the replay of focus strategies), stitching (FathomScan's seams and the runs of Fiji, BigStitcher, ASHLAR and MIST), illumination correction (FathomScan's references, BaSiC and CIDRE), speed (Micro-Manager and Zaber Launcher), the Olympus VS120 comparison (`analysis/vs120`), the pipeline timings, the expert benchmark of Fig. 4, and the scripts that made the figures' picture assets |
| `figures/` | The figure code: `figs_v12.py` draws every main and Extended Data figure, with `figlib.py` and the modules it imports |
| `outputs/` | The numerical outputs behind the figures and Supplementary Table 1 (JSON, CSV, JSONL and numeric NPZ/NPY; no images) |
| `MAP.md` | Figure by figure and panel by panel: data, script and command; the paths each script expects |

The scripts in `depth/analysis` add `depth/` to their import path. `fathomscan/`, `figures/` and `outputs/` each
mirror one working folder, so copying the three into one folder puts every file where the code looks for it
(`MAP.md`, Layout). The four expert annotators of the Fig. 4 benchmark appear as ExpertA–ExpertD.

## What each group of scripts does

**The expert-aligned test set** (the ground truth released with DeepSlice; 315 sections of 7 brains)

| Script | Does |
|---|---|
| `common.py` | Shared loading and scoring, such that every method is scored the same way |
| `gt_deepslice.py` | DeepSlice 1.2.8 on the test set |
| `gt_depth.py` | DEPTH on the test set, its pixel size estimated |
| `fs_pipeline.py`, `gt_full.py` | DEPTH as it runs after a FathomScan scan (piece, series and outline fits), headless, on the test set |
| `gt_table.py` | The per-section error table for every method |
| `gt_pairwise.py` | Each method's distance to each expert alone and to every other method |
| `good_examples.py`, `pipeline_overlays.py` | Representative sections chosen by a fixed rule, and their placements drawn as maps (`worst_sections.py` holds the drawing helpers they share) |

**The damage benchmark**

| Script | Does |
|---|---|
| `../tools/eval_damage_gt.py` | Cuts and damages every test image in seven ways with exact labels |
| `damage_runs.py` | DEPTH on the benchmark, scored per piece and with one placement per image |
| `../tools/eval_damage_deepslice.py` | DeepSlice 1.2.8 on the benchmark |
| `damage_table.py` | Every method side by side, and the summary by damage type |
| `damage_examples.py` | One section cut into each damage type |

**Training data and the section network**

| Script | Does |
|---|---|
| `make_tiles.py` | Training examples as the network sees them, real and synthetic |
| `methods_numbers.py` | The counts of training data given in the Methods |
| `val_curve.py` | Validation error against training step |
| `piece_outputs.py` | Per-piece outputs against truth on held-out synthetic sections |
| `schematic_assets.py`, `schematic_svg.py` | The image assets and SVG of the schematics |

**The slide network and the series**

| Script | Does |
|---|---|
| `item11_grouping.py`, `item11_schematic.py` | Grouping a slide's pieces into sections (the slide inputs from `../tools/paper_slide_dump.py`), and the slide network's maps on one slide |
| `item17_stray_joins.py`, `item17_verdicts.py`, `item18_tables.py` | The grouping as the pipeline leaves it, after the stray joins |

**Later runs** (`depth/later_runs`)

| Script | Does |
|---|---|
| `abl_patch.py`, `launch_nodamage.ps1`, `launch_oneplane.ps1`, `finish_ablations.ps1`, `abl_score.py` | The two ablations: training without generated damage, and with a head that regresses one placement per image. `abl_patch.py` adds the two switches to the section network's training code (`code/section_network` in DEPTH-training) |
| `item21_uncertainty.py`, `item21_summary.py` | Predicted uncertainty against actual error |
| `run24.py`, `launch24.ps1` | The grouping (`item17_*.py`) rerun on a later FathomScan version |
| `launch15.ps1`, `item27_tables.py` | The test set through `gt_full.py` on the final FathomScan and DEPTH, with the paired tests |

Script names such as `item11_…` follow the numbering of the data bundles that the scripts wrote. The launch scripts
(`.ps1`) are kept as records of the commands that were run.

## What the scripts need

- **Software:** Python 3.11 with PyTorch, timm, NumPy, SciPy, tifffile and Pillow, as in DEPTH-training. Scripts that
  run DEPTH or FathomScan need those packages installed. `gt_deepslice.py` runs in DeepSlice's own environment
  (DeepSlice 1.2.8).
- **Data:** the atlas and Allen sections are downloaded and prepared by DEPTH-training's `code/allen_prep`. The
  expert-aligned test set is the one released with DeepSlice. The slides of mouse brain sections and their hand-made
  groupings are not in this repository.
- **Training code:** the ablations patch and run DEPTH-training's `code/section_network` (`abl_patch.py`, then the
  launch scripts in its folder).
- **Paths:** scripts take their folders as arguments. A few read a run root from the environment variable
  `DEPTH_ROOT` and the slide folder from `DEPTH_SLIDES`. Paths written `<root>` in records stand for that run root.

No raw image, checkpoint or network weight is included. The example images are on Zenodo (see the paper's Data
availability).

## FathomScan analyses and figures: what they need

- **Software:** FathomScan and DEPTH as named in `MAP.md` (the figures' placements are from DEPTH at commit 5596722),
  in a Python 3.10 environment with NumPy 1.26, SciPy 1.13, PySide6, Pillow and tifffile. Render the figures with
  `QT_QPA_PLATFORM=windows`.
- **Paths:** many scripts name the absolute folders of the acquisition PC (the paper folder, the raw-scan drive and
  work folders). `MAP.md` lists every such path by script.
- **Raw images:** the scans, z-stacks and seam frames are too large to deposit and are available on request; scripts
  that read them cannot be rerun from this repository alone, but their outputs are in `outputs/`.
- **Outputs without a kept script:** `tenx_wholeslide_20261201.json` (taken from the app's log of four 10× scans),
  `tenx_step_ab.json` (its harness was lost), `timing_steps.json` (gathered from six timing replays),
  `s1_piece_cells.npy`, and three results that match their scripts but whose exact commands were not kept
  (`MAP.md`, "Untraced").

## License

GPL-3.0. See `LICENSE`.
